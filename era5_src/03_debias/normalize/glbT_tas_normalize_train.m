clear;
close all;

% U, V, T, Q conditioned on daily & globally averaged T
opt = 2;  % 0 for computing mean and std, and store them
          % 1 for removing the mean, normalizing by 1/std, and store
          % fluctuations
          % 2 for removing the mean, then normalize by 2sigma.
          % 3 for minmax scaling, as in Tobias & Katherine 2023
          % 4 for computing sigma_max, defined as the maximum value of L2
          % difference between any two snapshots

fileid = '1.0_2.0_0.0_0.0';
write_minmax = true;
var_list = 'UVTQ';

startYear = 2007;
endYear = 2014;
skipstep = 1;
n_years = endYear - startYear + 1;
n_var = length(var_list);

nsteps = 365*8;
tau = 99;
n_mode = 500;

folder_input = 'data_hdf5/';
% Read RNU and RD, but only use RD data and extract its global mean temperature
file_input = strcat(folder_input,var_list,'_',num2str(n_mode,'%d'),'modes_RNU_RD_Tau',num2str(tau,'%02d'),...
                    '_',num2str(startYear,'%d'),'_',num2str(endYear,'%d'),'.h5');
% file_input = strcat(folder_input,var_list,'_e3sm_RNU_RD_Tau',num2str(tau,'%02d'),...
%                     '_',num2str(startYear,'%d'),'_',num2str(endYear,'%d'),'.h5');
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
    %% compute snap_mean
    % file_stats = strcat('mean_MPI-ESM1-2-LR_',member,'_',scenario,'_',...
    % num2str(startYear),'_',num2str(endYear),'_',mon_str,'.mat');
    % load(file_stats,'snap_mean','snap_std');
    theta = 90 - lat;
    theta_rad = theta / 180 * pi;
    phi_rad = lon / 180 *pi;
    Mat_sin = reshape(sin(theta_rad),[1,n_lat]);

    folder_output = strcat('output_',fileid,'/');
    if ~exist(folder_output, 'dir')
        mkdir(folder_output)
    end
    snap_mean = zeros(n_lon,n_lat,n_channel_noise+1);
    snap_var = zeros(n_lon,n_lat,n_channel_noise+1);
    for k=1:n_snaps
        % Warning!!! Note the start index of the third dimension
        snap_tmp = zeros(n_lon,n_lat,n_channel_noise);
        snap_tmp(:,:,1:n_channel_noise) = h5read(file_input,'/snapshots',[1 1 1 k],[n_lon n_lat n_channel_noise 1]);

        snap_mean(:,:,1:n_channel_noise) = snap_mean(:,:,1:n_channel_noise) + snap_tmp;
        snap_var(:,:,1:n_channel_noise)  = snap_var(:,:,1:n_channel_noise) + snap_tmp.^2;
    end
    for k=1:8:n_snaps
        % read temperature of the entire day
        snap_tmp = zeros(n_lon,n_lat,8);

        snap_tmp = squeeze(h5read(file_input,'/snapshots',[1 1 3 k],[n_lon n_lat 1 8]));
        % daily average
        snap_tmp = mean(snap_tmp,3);

        % Compute global mean temperature
        T_lat = trapz(phi_rad,snap_tmp,1);
        T_glb_mean = trapz(theta_rad,T_lat.*Mat_sin,2) / (-4*pi);
        snap_tmp(:,:) = T_glb_mean;
        snap_mean(:,:,n_channel_noise+1) = snap_mean(:,:,n_channel_noise+1) + snap_tmp;
        snap_var(:,:,n_channel_noise+1)  = snap_var(:,:,n_channel_noise+1) + snap_tmp.^2;
    end
    snap_mean = snap_mean/n_snaps;
    snap_var  = snap_var / n_snaps;
    snap_var  = snap_var - snap_mean.^2;
    
    T_lat = trapz(phi_rad,snap_mean,1);
    glb_mean = trapz(theta_rad,T_lat.*Mat_sin,2) / (-4*pi);
    T_lat = trapz(phi_rad,snap_var,1);
    glb_var = trapz(theta_rad,T_lat.*Mat_sin,2) / (-4*pi);
    glb_std = sqrt(glb_var);
    disp(glb_mean);
    disp(glb_std);

    file_output = strcat(folder_output,'data_',fileid,'_context.hdf5');
    % To set any dimension to Inf, we must specify the "Chunksize"
    if(~isfile(file_output))
        h5create(file_output,"/snapshots",[n_lon,n_lat,n_channel_noise+1,nsteps*n_years],...
            'DataType','single');
    end

    if(write_minmax)
        disp('store global mean, std');
        file_stats = strcat(folder_output,'mean_std_scale.mat');
        save(file_stats,'glb_std','glb_mean');
    end
    for k=1:n_snaps
        snap_tmp = zeros(n_lon,n_lat,n_channel_noise+1);
        % Warning!!! Note the start index of the third dimension
        snap_tmp(:,:,1:n_channel_noise) = h5read(file_input,'/snapshots',[1 1 1 k],[n_lon n_lat n_channel_noise 1]);
        snap_tmp(:,:,n_channel_noise+1) = ...
                h5read(file_input,'/snapshots',[1 1 3 k],[n_lon n_lat 1 1]);
        % Compute global mean temperature
        T_lat = trapz(phi_rad,snap_tmp(:,:,n_channel_noise+1),1);
        T_glb_mean = trapz(theta_rad,T_lat.*Mat_sin,2) / (-4*pi);
        snap_tmp(:,:,n_channel_noise+1) = T_glb_mean;

        snap_tmp = snap_tmp - glb_mean;
        snap_tmp = snap_tmp ./ (2*glb_std);
        h5write(file_output,"/snapshots",single(snap_tmp),[1,1,1,k],[n_lon,n_lat,n_channel_noise+1,1]);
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
    folder_output = strcat('output_',fileid,'/');
    if ~exist(folder_output, 'dir')
        mkdir(folder_output)
    end

    file_output = strcat(folder_output,'data_',fileid,'_context.hdf5');
    % To set any dimension to Inf, we must specify the "Chunksize"
    if(~isfile(file_output))
        h5create(file_output,"/snapshots",[n_lon,n_lat,n_channel,Inf],"Chunksize",[n_lon,n_lat,n_channel,30],...
            'DataType','single');
    end

    for k=1:n_snaps
        % Warning!!! Note the start index of the third dimension
        snap_tmp = h5read(file_input,'/snapshots',[1 1 2 k],[n_lon n_lat n_channel 1]);
        if(flag_log == 1)
            pr_tmp = log10(snap_tmp(:,:,1)); % not used
            pr_tmp(pr_tmp < threshold) = threshold;
            snap_tmp(:,:,2) = pr_tmp;
        end
        mean_tmp = mean(snap_tmp,[1,2]);
        dev_tmp = snap_tmp - mean_tmp;

        mean_tmp = squeeze(mean_tmp);
        if(k==1)
            mean_min = mean_tmp;
            mean_max = mean_tmp;
        else
            mean_min = min([mean_min,mean_tmp],[],2);
            mean_max = max([mean_max,mean_tmp],[],2);
        end

        dev_tmp_min = squeeze(min(dev_tmp,[],[1,2]));
        dev_tmp_max = squeeze(max(dev_tmp,[],[1,2]));
        if(k==1)
            dev_min = dev_tmp_min;
            dev_max = dev_tmp_max;
        else
            dev_min = min([dev_min,dev_tmp_min],[],2);
            dev_max = max([dev_max,dev_tmp_max],[],2);
        end
    end

    mean_min = reshape(mean_min,[1,1,n_channel]);
    mean_max = reshape(mean_max,[1,1,n_channel]);
    dev_min = reshape(dev_min,[1,1,n_channel]);
    dev_max = reshape(dev_max,[1,1,n_channel]);

    if(write_minmax)
        disp('store global min, max');
        file_stats = strcat(folder_output,'minmax_scale.mat');
        save(file_stats,'mean_min','mean_max','dev_min','dev_max');
    end
    for k=1:n_snaps
        % Warning!!! Note the start index of the third dimension
        snap_tmp = h5read(file_input,'/snapshots',[1 1 2 k],[n_lon n_lat n_channel 1]);
        if(flag_log == 1)
            pr_tmp = log10(snap_tmp(:,:,1)); % not used
            pr_tmp(pr_tmp < threshold) = threshold;
            snap_tmp(:,:,2) = pr_tmp;
        end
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
    % snap_1 = h5read(file_output,'/snapshots',[1 1 1 1],[n_lon n_lat n_channel_noise 1]);
    % snap_2 = h5read(file_output,'/snapshots',[1 1 1 n_snaps],[n_lon n_lat n_channel_noise 1]);
    % diff = snap_1(:) - snap_2(:);
    % sigma_max = norm(diff);
    snaps = h5read(file_output,'/snapshots',[1 1 1 1],[n_lon n_lat n_channel_noise Inf]);
    snaps = reshape(snaps,[n_lon*n_lat*n_channel_noise,n_snaps]);
    maxdist = max_dist(snaps,snaps,'s');
    sigma_max = max(maxdist);
    disp(sigma_max);
end
