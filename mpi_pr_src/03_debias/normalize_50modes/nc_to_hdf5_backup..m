%% Read (1) ERA5 data and (2) Free-running / nudged E3SM data or emulator data
% store as a single hdf5 file
clear;
close all;

model = 'sEM'; % set as 'e3sm' or 'sEM';
nudge = 'rnu'; % set as 'cr' for free-running data
            % set as 'rnu' for nudged & spectra corrected data

% read data from startYear to endYear
startYear = 1950;
endYear = 2100;

member = 1;

scenario = 'ssp585';

% path for output files
folder_output = 'data_hdf5/';
if ~exist(folder_output, 'dir')
    mkdir(folder_output)
end
var_list = 'UVTQ';
% for sEM only
tau = 6;
n_mode = 500;
nsteps = 365;

% set the path where ERA5 are stored
folder_rd = strcat('/anvil/scratch/x-mwang8/CMIP6_MPI/nudging_data_UVTQ/',upper(scenario),'/');
% set the path where E3SM/emulator data stored
% also set the name for output files
if(strcmp(model,'e3sm'))
    folder_model = '/home/x-mwang8/ben/CLIM30_Struct/';
    file_output = strcat(folder_output,var_list,'_e3sm_',upper(nudge),'_RD_Tau',num2str(tau,'%02d'),...
                    '_',num2str(startYear,'%d'),'_',num2str(endYear,'%d'),'.h5');
elseif(strcmp(model,'sEM'))
    folder_model = folder_rd;
    folder_nu = '/anvil/scratch/x-mwang8/CMIP6_MPI/DM_Results/SSP585F_Rnudged_Tau06_Struct/';
    file_output = strcat(folder_output,var_list,'_',num2str(n_mode,'%d'),'modes_',scenario,'_',...
                    upper(nudge),'_RD_Tau',num2str(tau,'%02d'),...
                    '_',num2str(startYear,'%d'),'_',num2str(endYear,'%d'),'_r',num2str(member,'%02d'),'.h5');
end


n_years = endYear - startYear + 1;
n_var = length(var_list);






disp(file_output);

% Note: the mode shapes have been adjusted to be consistent with the
% clim_grid.mat

load('clim_grid.mat');
[lat_struct,lon_struct] = meshgrid(lat,lon); 
n_lon = length(lon);
n_lat = length(lat);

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
    file_rd = strcat(folder_rd,upper(scenario),'F_Ref_Level71_Year',num2str(currentYear,'%d'),...
                      '_240x120_k4_r',num2str(member,'%02d'),'.nc');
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
            file_nu = strcat(folder_model,upper(scenario),'F_Free',...
                '_Level71_Year',num2str(currentYear,'%d'),'_240x120_k4_r',num2str(member,'%02d'),'.nc');
        elseif(strcmp(nudge,'rnu'))
            file_nu = strcat(folder_nu,upper(scenario),'F_Rnudged_Tau',num2str(tau,'%02d'),...
                '_Level71_Year',num2str(currentYear,'%d'),'_240x120_k4_r',num2str(member,'%02d'),'.nc');
        end
    end
    data_nu = zeros(n_lon,n_lat,n_var,nsteps);
    for m = 1:n_var
        data_nu(:,:,m,:) = reshape(ncread(file_nu,var_list(m)),[n_lon,n_lat,1,nsteps]);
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
