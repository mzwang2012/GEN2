%% Read (1) ERA5 data and (2) Free-running / nudged E3SM data or emulator data
% store as a single hdf5 file
clear;
close all;

% Load shared parameters
run('input_params.m');

if(opt_clim_mean == 0)
    str_f = 'F';
elseif(opt_clim_mean == 1)
    str_f = '';
end

% Derived quantities
n_years = endYear - startYear + 1;
n_var = length(var_list);

% Create output directory if needed
if ~exist(folder_hdf5, 'dir')
    mkdir(folder_hdf5)
end

% Build path to ERA5 reference data
folder_rd_scenario = strcat(folder_rd, upper(scenario), '/');

% Build output filename
if(strcmp(model,'e3sm'))
    folder_model = folder_e3sm;
    file_output = strcat(folder_hdf5, var_list, str_f, '_e3sm_', upper(nudge), '_RD_Tau', num2str(tau,'%02d'), ...
                    '_', num2str(startYear,'%d'), '_', num2str(endYear,'%d'), '.h5');
elseif(strcmp(model,'sEM'))
    folder_model = folder_rd_scenario;
    file_output = strcat(folder_hdf5, var_list, str_f, '_', num2str(n_mode,'%d'), 'modes_', scenario, '_', ...
                    upper(nudge), '_RD_Tau', num2str(tau,'%02d'), ...
                    '_', num2str(startYear,'%d'), '_', num2str(endYear,'%d'), '_r', num2str(member,'%02d'), '.h5');
end

disp(file_output);

load(grid_file);
[lat_struct, lon_struct] = meshgrid(lat, lon);
n_lon = length(lon);
n_lat = length(lat);

n_channel_noise = n_var;
n_channel_context = n_var;
n_channel = n_channel_noise + n_channel_context;
disp([n_channel_noise, n_channel_context, n_channel]);

if(~isfile(file_output))
    h5create(file_output, "/snapshots", [n_lon, n_lat, n_channel, nsteps*n_years]);
end

%%
disp('start reading data');
n_snap = 1;

for currentYear = startYear:endYear
    disp(currentYear);
    currentDate = datetime(currentYear, 1, 1);

    file_rd = strcat(folder_rd_scenario, upper(scenario), 'F_Ref_Level71_Year', num2str(currentYear,'%d'), ...
                      '_240x120_k4_r', num2str(member,'%02d'), '.nc');
    data_rd = zeros(n_lon, n_lat, n_var, nsteps);
    for m = 1:n_var
        data_rd(:,:,m,:) = reshape(ncread(file_rd, var_list(m)), [n_lon, n_lat, 1, nsteps]);
    end
    clear file_rd;

    if(strcmp(model,'e3sm'))
        if(strcmp(nudge,'cr'))
            file_nu = strcat(folder_model, 'CLIM30', ...
            '_Level71_Year', num2str(currentYear,'%d'), '_240x120_k4.nc');
        elseif(strcmp(nudge,'rnu'))
            file_nu = strcat(folder_model, 'Rnudged', ...
            '_Level71_Year', num2str(currentYear,'%d'), '_240x120_k4.nc');
        end
    elseif(strcmp(model,'sEM'))
        if(strcmp(nudge,'cr'))
            file_nu = strcat(folder_model, upper(scenario), 'F_Free', ...
                '_Level71_Year', num2str(currentYear,'%d'), '_240x120_k4_r', num2str(member,'%02d'), '.nc');
        elseif(strcmp(nudge,'rnu'))
            file_nu = strcat(folder_nu, upper(scenario), 'F_Rnudged_Tau', num2str(tau,'%02d'), ...
                '_Level71_Year', num2str(currentYear,'%d'), '_240x120_k4_r', num2str(member,'%02d'), '.nc');
        elseif(strcmp(nudge,'lsnu'))
            file_nu = strcat(folder_nu, upper(scenario), 'F_LSnudged_Tau', num2str(tau,'%02d'), ...
                '_Level71_Year', num2str(currentYear,'%d'), '_240x120_k4_r', num2str(member,'%02d'), '.nc');
        elseif(strcmp(nudge,'lqnu'))
            file_nu = strcat(folder_nu, upper(scenario), 'F_LQnudged_Tau', num2str(tau,'%02d'), ...
                '_Level71_Year', num2str(currentYear,'%d'), '_240x120_k4_r', num2str(member,'%02d'), '.nc');
        end
    end
    data_nu = zeros(n_lon, n_lat, n_var, nsteps);
    for m = 1:n_var
        data_nu(:,:,m,:) = reshape(ncread(file_nu, var_list(m)), [n_lon, n_lat, 1, nsteps]);
    end

    h5write(file_output, "/snapshots", data_rd, [1,1,1,n_snap], [n_lon,n_lat,n_var,nsteps]);
    h5write(file_output, "/snapshots", data_nu, [1,1,n_var+1,n_snap], [n_lon,n_lat,n_var,nsteps]);

    n_snap = n_snap + nsteps;
        
end
h5create(file_output, "/lon", [n_lon,1]);
h5write(file_output, "/lon", lon_struct(:,1));
h5create(file_output, "/lat", [n_lat,1]);
h5write(file_output, "/lat", lat_struct(1,:)');
%
