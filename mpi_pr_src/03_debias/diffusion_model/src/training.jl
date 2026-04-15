"""
    train!(model,
           model_smooth,
           lossfn,
           dataloaders,
           opt,
           opt_smooth,
           nepochs,
           device::Function;
           start_epoch=1,
           savedir="./output/",
           logger=nothing,
           freq_chckpt=Inf,
           eval_freq=10)

Carries out the training of the diffusion model
`model` by iterating over all batches of the training data `nepochs` times.

Notes:
- The `model` parameters are updated via gradient descent of `lossfn`, 
  while the `model_smooth` parameters are updated using an exponential
  moving average. 
- Training loss is accumulated as a running average during the gradient
  steps (no separate full-dataset evaluation required).
- Test loss is evaluated every `eval_freq` epochs and on the final epoch.
  On other epochs, the last known test loss is reported.
- If restarting from a previous run, start_epoch is no longer 1, but the final 
  epoch is still `nepochs`.
- The training and test data are stored in `dataloaders`.
"""
function train!(model,
                model_smooth,
                lossfn,
                dataloaders,
                opt,
                opt_smooth,
                nepochs,
                device::Function;
                start_epoch=1,
                savedir="./output/",
                logger=nothing,
                freq_chckpt=Inf,
                eval_freq=10)
    # model parameters
    ps = Flux.params(model)

    # setup smoothed parameters
    ps_smooth = Flux.params(model_smooth)

    # training loop
    loss_test = nothing
    @info "Start Training, total $(nepochs) epochs"
    for epoch = start_epoch:nepochs
        @info "Epoch $(epoch)"

        # update params; train loss is accumulated during the gradient steps
        loss_train = CliMAgen.update_step!(ps, ps_smooth, opt, opt_smooth, dataloaders.loader_train, lossfn, device)

        # evaluate test loss periodically and on the final epoch
        if epoch % eval_freq == 0 || epoch == nepochs || loss_test === nothing
            loss_test = CliMAgen.compute_test_loss(lossfn, dataloaders.loader_test, device)
        end

        for (ltrain, ltest) in zip(loss_train, loss_test)
            @info "Loss: $(ltrain) (train) | $(ltest) (test)"
        end
        open(joinpath(savedir, "losses.txt"),"a") do io
            DelimitedFiles.writedlm(io, transpose([epoch, loss_train...,loss_test...]),',')
        end

        # store model checkpoint on disk
        savepath = joinpath(savedir, "checkpoint.bson")
        CliMAgen.save_model_and_optimizer(Flux.cpu(model), Flux.cpu(model_smooth), opt, opt_smooth, savepath)
        @info "Checkpoint saved to $(savepath)."
        if !(logger isa Nothing)
            log_dict(
                logger, 
                Dict(
                    ["Training/Loss$i" => l for (i,l) in enumerate(loss_train)]...,
                    ["Testing/Loss$i" => l for (i,l) in enumerate(loss_test)]...,
                )
            ) 
        end

        # every so often, we save a checkpoint
        if epoch % freq_chckpt == 0
            savepath = joinpath(savedir, "checkpoint_$(epoch).bson")
            CliMAgen.save_model_and_optimizer(Flux.cpu(model), Flux.cpu(model_smooth), opt, opt_smooth, savepath)
            @info "Checkpoint saved at Epoch $(epoch)."
        end
    end
end

"""
    CliMAgen.update_step!(ps, ps_smooth, opt, opt_smooth, loader_train, lossfn::Function, device::Function)

Updates the parameters `ps` and the exponential-moving averaged set `ps_smooth` by computing
a gradient of the `lossfn` evaluated on each batch of `loader_train`.

Returns the running-average training loss accumulated during the gradient steps,
so that a separate full-dataset evaluation is not needed.
"""
function update_step!(ps, ps_smooth, opt, opt_smooth, loader_train, lossfn::Function, device::Function)
    progress = ProgressMeter.Progress(length(loader_train); showspeed=true)
    loss_sum = nothing
    nbatches = 0

    for batch in loader_train
        batch = device(batch)

        local batch_loss
        grad = Flux.gradient(() -> (batch_loss = lossfn(batch); sum(batch_loss)), ps)

        if loss_sum === nothing
            loss_sum = Float64.(batch_loss)
        else
            loss_sum .+= Float64.(batch_loss)
        end
        nbatches += 1

        Flux.Optimise.update!(opt, ps, grad)
        Flux.Optimise.update!(opt_smooth, ps_smooth, ps)

        ProgressMeter.next!(progress)
    end

    return loss_sum ./ nbatches
end

"""
    CliMAgen.compute_test_loss(lossfn, loader_test, device::Function)

Computes and returns the value of the `lossfn` on the test data
in `loader_test`. The computation is carried out on the GPU or
CPU according to `device`.
"""
function compute_test_loss(lossfn, loader_test, device::Function)
    return Statistics.mean(map(lossfn ∘ device, loader_test))
end

"""
    CliMAgen.compute_losses(lossfn, dataloaders, device::Function)

Computes and returns the value of the `lossfn` on the training
and test data stored in `dataloaders`. The computation
is carried out on the GPU or CPU according to `device`.

Note: Prefer using the train loss returned by `update_step!` plus
`compute_test_loss` to avoid a redundant full-dataset forward pass.
"""
function compute_losses(lossfn, dataloaders, device::Function)
    loader_train, loader_test, = dataloaders
    loss_train = Statistics.mean(map(lossfn ∘ device, loader_train))
    loss_test = Statistics.mean(map(lossfn ∘ device, loader_test))

    return loss_train, loss_test
end

"""
    CliMAgen.save_model_and_optimizer(model, model_smooth, opt, opt_smooth, path::String)

Saves the model parameters and optimizer 
for both the instantaneous model
as well as the exponentially-averaged one to `path`.
"""
function save_model_and_optimizer(model, model_smooth, opt, opt_smooth, path::String)
    BSON.@save path model model_smooth opt opt_smooth
    @info "Model saved at $(path)."
end

"""
    CliMAgen.load_model_and_optimizer(path::String)

Loads and returns the model parameters and optimizer 
for both the instantaneous model
as well as the exponentially-averaged one.
"""
function load_model_and_optimizer(path::String)
    BSON.@load path model model_smooth opt opt_smooth
    return (; model=model, model_smooth=model_smooth, opt=opt, opt_smooth=opt_smooth)
end
