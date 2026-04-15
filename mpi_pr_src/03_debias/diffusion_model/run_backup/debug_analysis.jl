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

model_toml="Model.toml";
experiment_toml="Experiment.toml";

FT = Float32;
toml_dict = TOML.parsefile(model_toml);
α = FT(toml_dict["param_group"]["alpha"]);
β = FT(toml_dict["param_group"]["beta"]);
γ = FT(toml_dict["param_group"]["gamma"]);
σ = FT(toml_dict["param_group"]["sigma"]);
f_path = "data/data_$(α)_$(β)_$(γ)_$(σ)_context.hdf5";

# read experiment parameters from file
params = TOML.parsefile(experiment_toml);
params = CliMAgen.dict2nt(params);

savedir = "$(params.experiment.savedir)_$(α)_$(β)_$(γ)_$(σ)";
# set up directory for saving checkpoints
!ispath(savedir) && mkpath(savedir);


# start run_analysis
rngseed = params.experiment.rngseed;
nogpu = params.experiment.nogpu;

batchsize = params.data.batchsize;
fraction = params.data.fraction;

inchannels = params.model.noised_channels;
noised_channels = inchannels;
context_channels = params.model.context_channels;
nsamples = params.sampling.nsamples;
println("params.sampling.nsamples is ", nsamples);
nimages = params.sampling.nimages;
nsteps = params.sampling.nsteps;
sampler = params.sampling.sampler;
rngseed > 0 && Random.seed!(rngseed);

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
fid = h5open(f_path, "r");
features = read(fid, "snapshots");
train = features[:,:,:,1:nsamples];

xtrain = train[:,:,1:noised_channels,:];
old_ctrain = train[:,:,(noised_channels+1):(noised_channels+context_channels),:];
println("size of old_ctrain is",size(old_ctrain));
ctrain = copy(old_ctrain);
nsamples = minimum([size(xtrain)[end], nsamples]);
inds = 2:2;
# MW: The following lines set ctrain as constant context. 
if length(inds) == 1
    ctrain .= ctrain[:,:, :, inds] # draw from context 1:1
end
println("nsamples is ", nsamples);

checkpoint_path = joinpath(savedir, "checkpoint.bson");
BSON.@load checkpoint_path model model_smooth opt opt_smooth;
model = device(model_smooth);

# sample from the trained model
resolution = size(xtrain)[1:2];
# initialize samples to have the same data type and size (first three dimensions) as xtrain
dims = size(xtrain);
eltype_xtrain = eltype(xtrain);
samples = Array{eltype_xtrain}(undef, dims[1], dims[2], dims[3], nsamples);
samples2 = Array{eltype_xtrain}(undef, dims[1], dims[2], dims[3], nsamples);

i = 1;
idx_start = i
idx_end = min(i + batchsize - 1,nsamples)
println([idx_start,idx_end])
tmp_size = idx_end - idx_start + 1;
time_steps, Δt, init_x = setup_sampler(
    model,
    device,
    resolution,
    inchannels;
    num_images=tmp_size, #batchsize,
    num_steps=nsteps,
);

#samples2_tmp = Euler_Maruyama_sampler(model, init_x, time_steps, Δt; c=old_ctrain[:, :, :, 2573:2580],rng=MersenneTwister(1));
