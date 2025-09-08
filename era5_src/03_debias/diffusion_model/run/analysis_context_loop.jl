using BSON
using Flux
using CUDA
using cuDNN
using Images
using ProgressMeter
using Plots
using Random
using Statistics
using TOML
using CliMAgen

# run from qg
include("utils_analysis.jl") # for data loading
include("dataloader.jl") # for data loading
include("setup_sampler.jl") 

function run_analysis(params, f_path, savedir; FT=Float32)
    rngseed = params.experiment.rngseed
    nogpu = params.experiment.nogpu
    
    batchsize = params.data.batchsize
    fraction = params.data.fraction

    inchannels = params.model.noised_channels
    noised_channels = inchannels
    context_channels = params.model.context_channels
    nsamples = params.sampling.nsamples
    println("params.sampling.nsamples is ", nsamples)
    flush(stdout)          # <-- forces the buffer to be written NOW
    nimages = params.sampling.nimages
    nsteps = params.sampling.nsteps
    sampler = params.sampling.sampler
    rngseed > 0 && Random.seed!(rngseed)

    # set up device
    if !nogpu && CUDA.has_cuda()
        device = Flux.gpu
        @info "Sampling on GPU"
    else
        device = Flux.cpu
        @info "Sampling on CPU"
    end

    # MW: commented out the next 3 lines. Need to create samples for all contexts
    # train_dataloader, test_dataloader = get_data(f_path, "snapshots", nsamples)
    # x_dataloader = test_dataloader
    # train = cat([x for x in x_dataloader]..., dims=4)
    fid = h5open(f_path, "r")
    features = read(fid, "snapshots")
    train = features

    xtrain = train[:,:,1:noised_channels,:]
    old_ctrain = train[:,:,(noised_channels+1):(noised_channels+context_channels),:]
    println("size of old_ctrain is",size(old_ctrain))
    flush(stdout)          # <-- forces the buffer to be written NOW
    ctrain = copy(old_ctrain)
    nsamples = minimum([size(xtrain)[end], nsamples])
    inds = 1:1
    # MW: The following lines set ctrain as constant context. 
    if length(inds) == 1
        ctrain .= ctrain[:,:, :, inds] # draw from context 1:1
    end
    println("nsamples is ", nsamples)
    flush(stdout)          # <-- forces the buffer to be written NOW
    
    checkpoint_path = joinpath(savedir, "checkpoint.bson")
    BSON.@load checkpoint_path model model_smooth opt opt_smooth
    model = device(model_smooth)
    
    # sample from the trained model
    resolution = size(xtrain)[1:2]
    # initialize samples to have the same data type and size (first three dimensions) as xtrain
    dims = size(xtrain)
    eltype_xtrain = eltype(xtrain)
    samples = Array{eltype_xtrain}(undef, dims[1], dims[2], dims[3], nsamples)
    samples2 = Array{eltype_xtrain}(undef, dims[1], dims[2], dims[3], nsamples)
    for i = 1:batchsize:nsamples
        idx_start = i
        idx_end = min(i + batchsize - 1,nsamples)
        println([idx_start,idx_end])
        flush(stdout)          # <-- forces the buffer to be written NOW
        tmp_size = idx_end - idx_start + 1;
        # samples_tmp = Array{eltype_xtrain}(undef, dims[1], dims[2], dims[3], tmp_size)
        # samples2_tmp = Array{eltype_xtrain}(undef, dims[1], dims[2], dims[3], tmp_size)
        time_steps, Δt, init_x = setup_sampler(
            model,
            device,
            resolution,
            inchannels;
            num_images=tmp_size, #batchsize,
            num_steps=nsteps,
        )
        if sampler == "euler"
            #samples_tmp = Euler_Maruyama_sampler(model, init_x, time_steps, Δt; c=ctrain[:,:,:,idx_start:idx_end],rng=MersenneTwister(i))
            #samples_tmp = cpu(samples_tmp) 
            samples2_tmp = Euler_Maruyama_sampler(model, init_x, time_steps, Δt; c=old_ctrain[:, :, :, idx_start:idx_end],rng=MersenneTwister(i))
            samples2_tmp = cpu(samples2_tmp)
        elseif sampler == "pc"
            #samples_tmp = predictor_corrector_sampler(model, init_x, time_steps, Δt; c=ctrain[:, :, :, idx_start:idx_end],rng=MersenneTwister(i))
            #samples_tmp = cpu(samples_tmp) 
            samples2_tmp = predictor_corrector_sampler(model, init_x, time_steps, Δt; c=old_ctrain[:, :, :, idx_start:idx_end],rng=MersenneTwister(i))
            samples2_tmp = cpu(samples2_tmp)
        end
        
        #samples[:,:,:,idx_start:idx_end]  = samples_tmp #[:,:,:,1:tmp_size]
        samples2[:,:,:,idx_start:idx_end] = samples2_tmp #[:,:,:,1:tmp_size]
    end
    hfile = h5open(f_path[1:end-5] * "_analysis.hdf5", "w")
    #hfile["samples"] = samples
    hfile["samples with various conditionals"] = samples2
    #hfile["data"] = xtrain
    #hfile["context"] = ctrain
    hfile["context indices"] = collect(inds)
    # hfile["samples with various conditionals"] = samples2
    # hfile["contexts"] = old_ctrain

    #spatial_mean_plot(xtrain, samples, savedir, "spatial_mean_distribution.png")
    #qq_plot(xtrain[:, :, :, 1:nsamples], samples, savedir, "qq_plot.png")
    #spectrum_plot(xtrain[:, :, :, 1:nsamples], samples, savedir, "mean_spectra.png")

    # create plots with nimages images of sampled data and training data
    for ch in 1:inchannels
        heatmap_grid(samples2[:, :, [ch], 1:nimages], 1, savedir, "$(sampler)_images_$(ch).png")
        heatmap_grid(xtrain[:, :, [ch], 1:nimages], 1, savedir, "train_images_$(ch).png")
    end

    # plot cumulants
    ncum = 10
    cum_x = zeros(ncum)
    cum_samples = zeros(ncum)
    for i in 1:ncum
        cum_x[i] = cumulant(xtrain[:],i)
        cum_samples[i] = cumulant(samples2[:],i)
    end
    scatter(cum_x,label="Data",xlabel="Cumulants")
    scatter!(cum_samples, label="Gen")
    savefig(joinpath(savedir,"cumulants.png"))

    # plot cumulants for each channel
    ncum = 10
    for ch in 1:inchannels
        cum_x = zeros(ncum)
        cum_samples = zeros(ncum)
        for i in 1:ncum
            cum_x[i] = cumulant(vec(xtrain[:, :, [ch], :]),i)
            cum_samples[i] = cumulant(samples2[:, :, [ch], :],i)
        end
        scatter(cum_x,label="Data",xlabel="Cumulants")
        scatter!(cum_samples, label="Gen")
        savefig(joinpath(savedir,"cumulants_$(ch).png"))
    end
    

    # plot global PDFs for each channel
    for ch in 1:inchannels
        stephist(vec(xtrain[:, :, [ch], :]),normalize=:pdf,label="Data")
        stephist!(vec(samples2[:, :, [ch], :]),normalize=:pdf, label="Gen")
        savefig(joinpath(savedir,"pdfs_$(ch).png"))
    end

    loss_plot(savedir, "losses.png"; xlog = false, ylog = true)

    hfile["data cumulants"] = cum_x
    hfile["generative cumulants"] = cum_samples
    close(hfile)




end

function main(;model_toml="Model.toml", experiment_toml="Experiment.toml")
    FT = Float32
    toml_dict = TOML.parsefile(model_toml)
    α = FT(toml_dict["param_group"]["alpha"])
    β = FT(toml_dict["param_group"]["beta"])
    γ = FT(toml_dict["param_group"]["gamma"])
    σ = FT(toml_dict["param_group"]["sigma"])
    f_path = "data/data_$(α)_$(β)_$(γ)_$(σ)_context.hdf5"
    println(f_path)     
    flush(stdout)          # <-- forces the buffer to be written NOW

    # read experiment parameters from file
    params = TOML.parsefile(experiment_toml)
    params = CliMAgen.dict2nt(params)

    savedir = "$(params.experiment.savedir)_$(α)_$(β)_$(γ)_$(σ)"
    # set up directory for saving checkpoints
    !ispath(savedir) && mkpath(savedir)
    run_analysis(params, f_path, savedir; FT=FT)
end

if abspath(PROGRAM_FILE) == @__FILE__
    main(; model_toml = ARGS[1], experiment_toml=ARGS[2])
end

