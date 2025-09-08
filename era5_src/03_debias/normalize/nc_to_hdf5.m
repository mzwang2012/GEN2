%% Read (1) ERA5 data and (2) Free-running / nudged E3SM data or emulator data
% store as a single hdf5 file
clear;
close all;

model = 'sEM'; % set as 'e3sm' or 'sEM';
nudge = 'cr'; % set as 'cr' for free-running data
            % set as 'rnu' for nudged & spectra corrected data
folder_train = 'train_79_18_lag040/';

opt_clim_mean = 0; % 1 for processing the full field, 0 for processing the fluctuations
if(opt_clim_mean == 0)
    str_f = 'F';
elseif(opt_clim_mean == 1)
    str_f = '';
end

% read data from startYear to endYear
startYear = 2007;
endYear = 2014;

% path for output files
folder_output = strcat('data_hdf5/',folder_train);
if ~exist(folder_output, 'dir')
    mkdir(folder_output)
end
var_list = 'UVTQ';
% for sEM only
tau = 6;
n_mode = 500;

% set the path where ERA5 are stored
folder_rd = strcat('/home/x-mwang8/data_proj_mth24/MW_nudging/ERA5/nudging_data_UVTQ_3hr/',folder_train(1:11),'/');
% set the path where E3SM/emulator data stored
% also set the name for output files
if(strcmp(model,'e3sm'))
    folder_model = '/home/x-mwang8/ben/CLIM30_Struct/';
    file_output = strcat(folder_output,var_list,'_e3sm_',upper(nudge),'_RD_Tau',num2str(tau,'%02d'),...
                    '_',num2str(startYear,'%d'),'_',num2str(endYear,'%d'),'.h5');
elseif(strcmp(model,'sEM'))
    folder_model = strcat('/home/x-mwang8/data_proj_mth24/MW_nudging/ERA5/nudging_data_UVTQ_3hr/',...
        folder_train);

    %
    if(strcmp(nudge,'rnu'))
        folder_nu = strcat('/home/x-mwang8/data_proj_mth24/MW_nudging/ERA5/DM_Results/',...
            folder_train,'sEM500',str_f,'_Rnudged_Tau06_Struct/');
    elseif(strcmp(nudge,'lsnu'))
        folder_nu = strcat('/home/x-mwang8/data_proj_mth24/MW_nudging/ERA5/DM_Results/',...
            folder_train,'sEM500',str_f,'_LSnudged_Tau06_Struct/');
    elseif(strcmp(nudge,'lqnu'))
        folder_nu = strcat('/home/x-mwang8/data_proj_mth24/MW_nudging/ERA5/DM_Results/',...
            folder_train,'sEM500',str_f,'_LQnudged_Tau06_Struct/');
    end
    file_output = strcat(folder_output,var_list,str_f,'_',num2str(n_mode,'%d'),'modes_',upper(nudge),'_RD_Tau',num2str(tau,'%02d'),...
                    '_',num2str(startYear,'%d'),'_',num2str(endYear,'%d'),'.h5');
end


n_years = endYear - startYear + 1;
n_var = length(var_list);

nsteps = 365*8;




disp(file_output);

% Note: the mode shapes have been adjusted to be consistent with the
% clim_grid.mat

load('clim_grid.mat');
[n_lon,n_lat] = size(lon_struct);

n_channel_noise = n_var; % U, V, T, Q from ERA5
n_channel_context = n_var; % U, V, T, Q from emulator / E3SM
n_channel = n_channel_noise + n_channel_context;
disp([n_channel_noise,n_channel_context,n_channel]);

if(~isfile(file_output))
    h5create(file_output,"/snapshots",[n_lon,n_lat,n_channel,nsteps*n_years]);
end

%%
disp('start reading data');
n_snap = 1;

for currentYear = startYear:endYear
    disp(currentYear);
    currentDate = datetime(currentYear,1,1);

    % combine PCA coefficients with mode shapes
    file_rd = strcat(folder_rd,'ERA5F_Level71_Year',num2str(currentYear,'%d'),...
                      '_240x120_k4.nc');
    data_rd = zeros(n_lon,n_lat,n_var,nsteps);
    for m = 1:n_var
        data_rd(:,:,m,:) = reshape(ncread(file_rd,var_list(m)),[n_lon,n_lat,1,nsteps]);
    end
    clear file_rd;

    if(strcmp(model,'e3sm'))
        if(strcmp(nudge,'cr'))
            file_nu = strcat(folder_model,'CLIM30',...
            '_Level71_Year',num2str(currentYear,'%d'),'_240x120_k4.nc');
        elseif(strcmp(nudge,'rnu'))
            file_nu = strcat(folder_model,'Rnudged',...
            '_Level71_Year',num2str(currentYear,'%d'),'_240x120_k4.nc');
        end
    elseif(strcmp(model,'sEM'))
        if(strcmp(nudge,'cr'))
            file_nu = strcat(folder_model,'sEM',num2str(n_mode,'%d'),'F_Free',...
                '_Level71_Year',num2str(currentYear,'%d'),'_240x120_k4.nc');
        elseif(strcmp(nudge,'rnu'))
            file_nu = strcat(folder_nu,'sEM',num2str(n_mode,'%d'),'F_Rnudged_Tau',num2str(tau,'%02d'),...
                '_Level71_Year',num2str(currentYear,'%d'),'_240x120_k4.nc');
        elseif(strcmp(nudge,'lsnu'))
            file_nu = strcat(folder_nu,'sEM',num2str(n_mode,'%d'),'F_LSnudged_Tau',num2str(tau,'%02d'),...
                '_Level71_Year',num2str(currentYear,'%d'),'_240x120_k4.nc');
        elseif(strcmp(nudge,'lqnu'))
            file_nu = strcat(folder_nu,'sEM',num2str(n_mode,'%d'),'F_LQnudged_Tau',num2str(tau,'%02d'),...
                '_Level71_Year',num2str(currentYear,'%d'),'_240x120_k4.nc');
        end
    end
    data_nu = zeros(n_lon,n_lat,n_var,nsteps);
    for m = 1:n_var
        data_nu(:,:,m,:) = reshape(ncread(file_nu,var_list(m)),[n_lon,n_lat,1,nsteps]);
    end

    if(opt_clim_mean == 1)
        disp('revise the code to add climatological mean!!!');
        return;
    end

    h5write(file_output,"/snapshots",data_rd,[1,1,1,n_snap],[n_lon,n_lat,n_var,nsteps]);
    h5write(file_output,"/snapshots",data_nu,[1,1,n_var+1,n_snap],[n_lon,n_lat,n_var,nsteps]);

    n_snap = n_snap + nsteps;
        
end
h5create(file_output,"/lon",[n_lon,1]);
h5write(file_output,"/lon",lon_struct(:,1));
h5create(file_output,"/lat",[n_lat,1]);
h5write(file_output,"/lat",lat_struct(1,:)');
%
