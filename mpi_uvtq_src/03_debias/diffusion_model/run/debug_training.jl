using Flux
using CUDA
using cuDNN
using Dates
using Random
using TOML
using BSON
using DelimitedFiles

using CliMAgen
using CliMAgen: dict2nt
using CliMAgen: VarianceExplodingSDE, NoiseConditionalScoreNetwork
using CliMAgen: score_matching_loss
using CliMAgen: WarmupSchedule, ExponentialMovingAverage
using CliMAgen: train!, load_model_and_optimizer

# run from qg
include("dataloader.jl") # for data loading

model_toml="Model.toml"

experiment_toml="Experiment.toml"

FT = Float32
toml_dict = TOML.parsefile(model_toml)
α = FT(toml_dict["param_group"]["alpha"])
β = FT(toml_dict["param_group"]["beta"])
γ = FT(toml_dict["param_group"]["gamma"])
σ = FT(toml_dict["param_group"]["sigma"])
f_path = "data/data_$(α)_$(β)_$(γ)_$(σ)_context.hdf5"

# read experiment parameters from file
params = TOML.parsefile(experiment_toml)
params = CliMAgen.dict2nt(params)

savedir = "$(params.experiment.savedir)_$(α)_$(β)_$(γ)_$(σ)"
# set up directory for saving checkpoints
!ispath(savedir) && mkpath(savedir)

# unpack params
rngseed = params.experiment.rngseed
nogpu = params.experiment.nogpu

batchsize = params.data.batchsize
fraction = params.data.fraction
# MW: split = 0.8 means using 80% data for training
split_ratio = params.data.split_ratio 

sigma_min::FT = params.model.sigma_min
sigma_max::FT = params.model.sigma_max
inchannels = params.model.noised_channels
context_channels = params.model.context_channels
shift_input = params.model.shift_input
shift_output = params.model.shift_output
mean_bypass = params.model.mean_bypass
scale_mean_bypass = params.model.scale_mean_bypass
gnorm = params.model.gnorm
proj_kernelsize = params.model.proj_kernelsize
outer_kernelsize = params.model.outer_kernelsize
middle_kernelsize = params.model.middle_kernelsize
inner_kernelsize = params.model.inner_kernelsize
dropout_p::FT = params.model.dropout_p
periodic = params.model.periodic

nwarmup = params.optimizer.nwarmup
gradnorm::FT = params.optimizer.gradnorm
learning_rate::FT = params.optimizer.learning_rate
beta_1::FT = params.optimizer.beta_1
beta_2::FT = params.optimizer.beta_2
epsilon::FT = params.optimizer.epsilon
ema_rate::FT = params.optimizer.ema_rate

nepochs = params.training.nepochs
freq_chckpt = params.training.freq_chckpt

# set up rng
rngseed > 0 && Random.seed!(rngseed)

# set up device
if !nogpu && CUDA.has_cuda()
    device = Flux.gpu
    @info "Training on GPU"
else
    device = Flux.cpu
    @info "Training on CPU"
end

#dataloaders = get_data(f_path, "snapshots", batchsize)
# MW: add more arguments
dataloaders = get_data_reshuffle(f_path, "snapshots", batchsize, split_ratio)