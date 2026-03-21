using BSON
using CUDA
using Flux
using Images
using ProgressMeter
using Plots
using Random
using Statistics
using TOML
using HDF5
using ProgressBars
using CliMAgen
using JLD2
using FFTW
using MLDatasets, MLUtils, Images, DataLoaders, Statistics
using CliMAgen: expand_dims, MeanSpatialScaling, StandardScaling, apply_preprocessing


struct Dataset <: MLDatasets.UnsupervisedDataset
    split::Symbol
    features::Array{}
end

function Dataset(split::Symbol, f_path, f_variable; f = 1.0, Tx = Float32)
    # check
    @assert split ∈ [:train, :test]
    features_path = f_path
    # loading
    fid = h5open(features_path, "r")
    features = read(fid, f_variable)
    close(fid)
    
    n_observations = size(features)[end]
    n_data = Int(round(n_observations*f))
    features = features[:,:,:,1:1:n_data]
    
    # splitting
    if split == :train
        features, _ = MLUtils.splitobs(features, at=0.5) # normally at 0.8
    elseif split == :test
        _, features = MLUtils.splitobs(features, at=0.5) # normally at 0.8
    end
    return Dataset(split, Tx.(features))
end

function load_and_split(f_path, f_variable; f = 1.0, split_ratio = 0.8,
    Tx = Float32, rng = Random.GLOBAL_RNG)

    # --- 1. read ------------------------------------------------------------
    fid = h5open(f_path, "r")
    features = read(fid, f_variable)
    close(fid)

    # --- 2. optional sub-sampling ------------------------------------------
    println("split_ratio = ", split_ratio)
    flush(stdout)
    n_observations = size(features)[end]
    n_data = Int(round(n_observations*f))
    features = features[:,:,:,1:1:n_data]

    idx  = collect(1:n_data)  # set up tracker

    # --- 3. shuffle + split -------------------------------------------------
    features, idxs = MLUtils.shuffleobs(rng, (features, idx))
    train_pair, test_pair = MLUtils.splitobs((features, idxs); at = split_ratio, shuffle = false)

    # --- 4. cast & return ---------------------------------------------------
    train, train_idx = train_pair             # arrays keep alignment
    test,  test_idx  = test_pair

    println("training idx:",train_idx[1:10])
    flush(stdout)
    println("testing idx:",test_idx[1:10])
    flush(stdout)

    return Tx.(train), Tx.(test)
end

function get_data(f_path, f_variable, batchsize, split_ratio;
    f = 1.0,
    FT=Float32,
    rng=Random.GLOBAL_RNG,)

    # xtrain = Dataset(:train, f_path, f_variable; f = f, Tx=FT)[:];
    # xtest = Dataset(:test, f_path, f_variable; f = f, Tx=FT)[:];
     # MW: new codes:
     xtrain, xtest = load_and_split(f_path, f_variable;
     f = f, 
     split_ratio, 
     Tx = FT, 
     rng =  MersenneTwister(1)) #reproducible

    xtrain = MLUtils.shuffleobs(rng, xtrain)
    loader_train = DataLoaders.DataLoader(xtrain, batchsize)
    loader_test = DataLoaders.DataLoader(xtest, batchsize)
    return (; loader_train, loader_test)
end

function get_data_reshuffle(f_path, f_variable, batchsize, split_ratio;
    f = 1.0,
    FT=Float32,
    rng=Random.GLOBAL_RNG,)

    # MW: new codes:
    xtrain, xtest = load_and_split(f_path, f_variable;
                                   f = f, 
                                   split_ratio, 
                                   Tx = FT, 
                                   rng =  MersenneTwister(1)) #reproducible
    @show size(xtrain)
    flush(stdout)
    @show size(xtest)
    flush(stdout)

    n   = size(xtrain)[end]                  # number of observations
    idx = collect(1:n)                     # 1,2,…,n

    loader_train = MLUtils.DataLoader(                         # ➊ data
                        xtrain;                                #    └─ tensor + id‐vector
                        batchsize = batchsize,                 # ➋ keywords start here
                        shuffle   = true,                      #    fresh order every epoch
                        rng       = rng                        #    random number generator
                    )

    loader_test = MLUtils.DataLoader(xtest; batchsize = batchsize)
    return (; loader_train, loader_test)
end


#=
function Dataset_context(split::Symbol, f_path, f_variable; f = 1.0, Tx = Float32)
    # check
    @assert split ∈ [:train, :test]
    features_path = f_path
    # loading
    fid = h5open(features_path, "r")
    features = read(fid, f_variable)
    close(fid)
    
    n_observations = size(features)[end]
    n_data = Int(round(n_observations*f))
    features = features[:,:,:,1:1:n_data]
    
    # splitting
    if split == :train
        features, _ = MLUtils.splitobs(features, at=0.8)
    elseif split == :test
        _, features = MLUtils.splitobs(features, at=0.8)
    end
    return Dataset(split, Tx.(features))
end

function get_data_context(f_path, f_variable, batchsize;
    f = 1.0,
    FT=Float32,
    rng=Random.GLOBAL_RNG,)

    xtrain = Dataset(:train, f_path, f_variable; f = f, Tx=FT)[:];
    xtest = Dataset(:test, f_path, f_variable; f = f, Tx=FT)[:];
    xtrain = MLUtils.shuffleobs(rng, xtrain)
    loader_train = DataLoaders.DataLoader(xtrain, batchsize)
    loader_test = DataLoaders.DataLoader(xtest, batchsize)
    return (; loader_train, loader_test)
end
=#