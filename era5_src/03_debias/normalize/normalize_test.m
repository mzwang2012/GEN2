clear;
close all;

opt = 2;  % 0 for computing mean and std, and store them
          % 1 for removing the mean, normalizing by 1/std, and store
          % fluctuations
          % 2 for removing the mean, then normalize by 2sigma.
          % 3 for minmax scaling, as in Tobias & Katherine 2023
          % 4 for computing sigma_max, defined as the maximum value of L2
          % difference between any two snapshots

model = 'sEM'; % set as 'e3sm' or 'sEM';
nudge = 'cr'; % set as 'cr' for free-running data
            % set as 'rnu' for nudged & spectra corrected data


startYear = 2007;
endYear = 2014;
fileid_train = '1.2_2.0_0.0_0.0';
fileid_test = '1.2_2.0_1.0_0.0';
folder_train = 'train_79_18_lag040/';
var_list = 'UVTQ';
write_minmax = false;
n_years = endYear - startYear + 1;
n_var = length(var_list);
opt_clim_mean = 0; % 1 for processing the full field, 0 for processing the fluctuations
if(opt_clim_mean == 0)
    str_f = 'F';
elseif(opt_clim_mean == 1)
    str_f = '';
end

nsteps = 365*8;
tau = 6;
n_mode = 500;

folder_input = strcat('data_hdf5/',folder_train);
if(strcmp(model,'e3sm'))
    file_input = strcat(folder_input,var_list,'_e3sm_',upper(nudge),'_RD_Tau',num2str(tau,'%02d'),...
                    '_',num2str(startYear,'%d'),'_',num2str(endYear,'%d'),'.h5');
elseif(strcmp(model,'sEM'))
    file_input = strcat(folder_input,var_list,str_f,'_',num2str(n_mode,'%d'),'modes_',upper(nudge),'_RD_Tau',num2str(tau,'%02d'),...
                    '_',num2str(startYear,'%d'),'_',num2str(endYear,'%d'),'.h5');
end
n_channel_noise = n_var; % daily max temp + daily mean precip
n_channel_context = n_var; % monthly mean temp
n_channel = n_channel_noise + n_channel_context;

lon = double(h5read(file_input,'/lon'));
lat = double(h5read(file_input,'/lat'));

fileinfo = h5info(file_input,'/snapshots');
array_size = fileinfo.Dataspace.Size;
n_lon = array_size(1);
n_lat = array_size(2);
n_snaps = array_size(4);
disp(n_snaps);

if(opt == 0)
    %% compute mean and standard deviation
    snap_mean = zeros(n_lon,n_lat,n_channel);
    snap_std = zeros(n_lon,n_lat,n_channel);

    for k=1:n_snaps
        snap_tmp = h5read(file_pr,'/snapshots',[1 1 1 k],[n_lon n_lat n_channel 1]);
        snap_tmp = double(snap_tmp);
        snap_mean = snap_mean + snap_tmp;
        snap_std  = snap_std + snap_tmp.^2;
    end
    snap_mean = snap_mean / n_snaps;
    snap_std  = snap_std / n_snaps;
    snap_std  = snap_std - snap_mean.^2;
    snap_std  = sqrt(snap_std);
    file_stats = strcat('mean_MPI-ESM1-2-LR_',member,'_',scenario,'_',...
    num2str(startYear),'_',num2str(endYear),'_',mon_str,'.mat');
    save(file_stats,'snap_mean','snap_std','n_lat','n_lon','n_channel','n_snaps');
elseif(opt == 1)
    %% remove mean, std
    file_stats = strcat('mean_MPI-ESM1-2-LR_',member,'_',scenario,'_',...
    num2str(startYear),'_',num2str(endYear),'_',mon_str,'.mat');
    load(file_stats,'snap_mean','snap_std');

    file_output = 'data_4.0_0.0_0.0_0.0_context.hdf5';
    % To set any dimension to Inf, we must specify the "Chunksize"
    if(~isfile(file_output))
        h5create(file_output,"/snapshots",[n_lon,n_lat,2,Inf],"Chunksize",[n_lon,n_lat,2,30],...
            'DataType','single');
    end

    for k=1:n_snaps
        snap_tmp = h5read(file_pr,'/snapshots',[1 1 1 k],[n_lon n_lat n_channel 1]);
        snap_tmp = (snap_tmp - snap_mean)./snap_std;
        h5write(file_output,"/snapshots",snap_tmp,[1,1,1,k],[n_lon,n_lat,n_channel,1]);
    end
    h5create(file_output,"/lon",[n_lon,1],'DataType','single');
    h5write(file_output,"/lon",single(lon));
    h5create(file_output,"/lat",[n_lat,1],'DataType','single');
    h5write(file_output,"/lat",single(lat));
elseif(opt == 2)
    %% remove mean, normalize by 2sigma
    folder_test = strcat('output_',fileid_test,'/');
    if ~exist(folder_test, 'dir')
        mkdir(folder_test)
    end
    folder_train = strcat('output_',fileid_train,'/');

    file_stats = strcat(folder_train,'mean_std_scale.mat');
    load(file_stats,'glb_std','glb_mean');

    file_output = strcat(folder_test,'data_',fileid_test,'_context.hdf5');
    % To set any dimension to Inf, we must specify the "Chunksize"
    if(~isfile(file_output))
        h5create(file_output,"/snapshots",[n_lon,n_lat,n_channel,nsteps*n_years],'DataType','single');
    end

    for k=1:n_snaps
        snap_tmp = h5read(file_input,'/snapshots',[1 1 1 k],[n_lon n_lat n_channel 1]);
        snap_tmp = snap_tmp - glb_mean;
        snap_tmp = snap_tmp ./ (2*glb_std);
        % WARNING!!! The below line is a mistake. I have commented this out!!!
        % snap_tmp = circshift(snap_tmp,n_lon/2,1);
        h5write(file_output,"/snapshots",single(snap_tmp),[1,1,1,k],[n_lon,n_lat,n_channel,1]);
    end
    h5create(file_output,"/lon",[n_lon,1],'DataType','single');
    h5write(file_output,"/lon",single(lon));
    h5create(file_output,"/lat",[n_lat,1],'DataType','single');
    h5write(file_output,"/lat",single(lat));
elseif(opt == 3)
    %% for each image, split into (1) constant mean + (2) deviation
    % then for (1) and (2), compute min & max value over all training data
    % perform min-max scaling
    % add the scaled data back together
    folder_test = strcat('output_',fileid_test,'/');
    if ~exist(folder_test, 'dir')
        mkdir(folder_test)
    end

    file_stats = strcat(folder_train,'minmax_scale.mat');
    load(file_stats);

    file_output = strcat(folder_test,'data_',fileid_test,'_context.hdf5');
    % To set any dimension to Inf, we must specify the "Chunksize"
    if(~isfile(file_output))
        h5create(file_output,"/snapshots",[n_lon,n_lat,n_channel,Inf],"Chunksize",[n_lon,n_lat,n_channel,30],...
            'DataType','single');
    end

    for k=1:n_snaps
        snap_tmp = h5read(file_input,'/snapshots',[1 1 2 k],[n_lon n_lat n_channel 1]);
        mean_tmp = mean(snap_tmp,[1,2]);
        dev_tmp = snap_tmp - mean_tmp;

        % min-max scaling for the mean & deviation
        mean_tmp = (mean_tmp - (mean_min + mean_max)/2) ./ ((mean_max - mean_min)/2);
        % only do scaling for dev_tmp(:,:,1), because dev_tmp(:,:,2) is
        % almost zero since snap_tmp(:,:,2) is the global mean temperature
        for m = 1:n_channel_noise
            dev_tmp(:,:,m) = (dev_tmp(:,:,m) - ...
                (dev_min(m) + dev_max(m))/2) ./ ((dev_max(m) - dev_min(m))/2);
        end
        % add them back
        snap_tmp = mean_tmp + dev_tmp;
        snap_tmp = circshift(snap_tmp,n_lon/2,1);
        h5write(file_output,"/snapshots",snap_tmp,[1,1,1,k],[n_lon,n_lat,n_channel,1]);
    end
    h5create(file_output,"/lon",[n_lon,1],'DataType','single');
    h5write(file_output,"/lon",single(lon));
    h5create(file_output,"/lat",[n_lat,1],'DataType','single');
    h5write(file_output,"/lat",single(lat));   
elseif(opt == 4)
    %% compute sigma_max
    folder_output = strcat('output_',fileid,'/');
    file_output = strcat(folder_output,'data_',fileid,'_context.hdf5');
    disp(n_snaps);
    snap_1 = h5read(file_output,'/snapshots',[1 1 1 1],[n_lon n_lat 2 1]);
    snap_2 = h5read(file_output,'/snapshots',[1 1 1 n_snaps],[n_lon n_lat 2 1]);
    diff = snap_1(:) - snap_2(:);
    sigma_max = norm(diff);
    disp(sigma_max);
end
