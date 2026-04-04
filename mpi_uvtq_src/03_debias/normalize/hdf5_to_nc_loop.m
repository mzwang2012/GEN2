%% Read ML-generated HDF5 data and convert to NetCDF files
% Loop version: processes multiple year ranges and ensemble members
clear;
close all;

% Load shared parameters
run('input_params.m');

% Override nudge/scenario locally (may differ from training)
nudge = 'cr';
scenario = 'ssp585';

%% Loop-specific parameters (override startYear, endYear, member from input_params)
hdf5_startYear = 2090;
hdf5_endYear = 2099;
hdf5_skipYear = 10;
mem_start = 1;
mem_end = 10;

%% Script-specific parameters
alpha = '1.2';
flag_remove_blowup = true;

%% Derived quantities
if(opt_clim_mean == 0)
    str_f = 'F';
elseif(opt_clim_mean == 1)
    str_f = '';
end

if(strcmp(scenario,'ssp585'))
    gamma_ssp = 1.0;
elseif(strcmp(scenario,'ssp370'))
    gamma_ssp = 2.0;
elseif(strcmp(scenario,'ssp245'))
    gamma_ssp = 3.0;
elseif(strcmp(scenario,'ssp126'))
    gamma_ssp = 4.0;
end

file_stats = strcat(folder_normalized, 'output_', alpha, '_2.0_0.0_0.0/mean_std_scale.mat');
disp(file_stats);
load(file_stats, 'glb_std', 'glb_mean');

% Output folder for NC files
if(strcmp(nudge, 'cr'))
    folder_output = strcat(folder_parent, 'DM_Results/sEM', num2str(n_mode,'%d'), ...
                    str_f, '_LSnudged_FreeML_Struct/');
elseif(strcmp(nudge, 'rnu'))
    folder_output = strcat(folder_parent, 'DM_Results/sEM', num2str(n_mode,'%d'), ...
                    str_f, '_nudged_Tau', num2str(tau,'%02d'), 'ML_Struct/');
end
% Create folder if it doesn't exist
if ~exist(folder_output, 'dir')
    mkdir(folder_output)
end
% Also create the subfolder for the scenario
if ~exist(strcat(folder_output, upper(scenario)), 'dir')
    mkdir(strcat(folder_output, upper(scenario)))
end
% print the full path to the output folder
disp(folder_output);
disp(strcat(folder_output, upper(scenario)));

load(grid_file);
[lat_struct, lon_struct] = meshgrid(lat, lon);
n_lon = length(lon);
n_lat = length(lat);

n_var = length(var_list);
n_channel_noise = n_var;
n_channel_context = n_var;
n_channel = n_channel_noise + n_channel_context;
disp([n_channel_noise, n_channel_context, n_channel]);

for startYear = hdf5_startYear:hdf5_skipYear:hdf5_endYear
for member = mem_start:mem_end
    endYear = startYear + hdf5_skipYear - 1;
    disp([member, startYear, endYear]);
    gamma = gamma_ssp + (member - 1)/10.0;
    delta = 8.0 + (startYear - 1950)/100;
    fileid_test = strcat(alpha, '_2.0_', num2str(gamma,'%.1f'), '_', num2str(delta,'%.1f'));
    disp(fileid_test);
    file_input = strcat(folder_normalized, 'data_', fileid_test, '_context_analysis.hdf5');
    %%
    disp('start converting');
    n_snap = 1;
    for currentYear = startYear:endYear
        disp(currentYear);
        currentDate = datetime(currentYear, 1, 1);

        data_ml = h5read(file_input, '/samples with various conditionals', [1 1 1 n_snap], [n_lon n_lat n_channel_noise nsteps]);

        if(flag_circshift)
            data_ml = circshift(data_ml, -n_lon/2, 1);
        end

        if(flag_remove_blowup)
            mean_ml = mean(data_ml, [1,2,4]);
            std_ml = std(data_ml, [], [1,2,4]);
            max_ml = max(abs(data_ml - mean_ml), [], [1,2]);
            t_remove = find(squeeze(max_ml(:,:,4,:)) > 15*std_ml(4));
            disp('Some snapshots have extremely large values, removing them...');
            disp(t_remove);
            for k = 1:numel(t_remove)
                data_ml(:,:,:,t_remove(k)) = data_ml(:,:,:,t_remove(k)-1);
            end
            if(numel(t_remove) == 0)
                t_remove = 0;
            end
        end

        disp(size(data_ml));
        U = squeeze(data_ml(:,:,1,:));
        V = squeeze(data_ml(:,:,2,:));
        T = squeeze(data_ml(:,:,3,:));
        Q = squeeze(data_ml(:,:,4,:));
        U = U*(2*glb_std(1)) + glb_mean(1);
        V = V*(2*glb_std(2)) + glb_mean(2);
        T = T*(2*glb_std(3)) + glb_mean(3);
        Q = Q*(2*glb_std(4)) + glb_mean(4);

        if(strcmp(nudge, 'cr'))
            file_output = strcat(folder_output, upper(scenario), '/', ...
                            upper(scenario), 'F_FreeML_Level71_Year', num2str(currentYear,'%d'), ...
                            '_240x120_k4_Tau', num2str(tau,'%02d'), '_r', num2str(member,'%02d'), '.nc');
        elseif(strcmp(nudge, 'rnu'))
            file_output = strcat(folder_output, 'sEM', num2str(n_mode,'%d'), 'F_nudged_Tau', num2str(tau,'%02d'), ...
                            'ML_Level71_Year', num2str(currentYear,'%d'), ...
                            '_240x120_k4_DM_epochs200.nc');
        end
        nccreate(file_output, 'lat_struct', 'Dimensions', {"Nlon",n_lon,"Nlat",n_lat}, 'format', 'netcdf4');
        ncwrite(file_output, 'lat_struct', lat_struct);
        nccreate(file_output, 'lon_struct', 'Dimensions', {"Nlon",n_lon,"Nlat",n_lat});
        ncwrite(file_output, 'lon_struct', lon_struct);
        nccreate(file_output, 't_remove', 'Dimensions', {"Nt",numel(t_remove)});
        ncwrite(file_output, 't_remove', t_remove);
        nccreate(file_output, 'U', 'Dimensions', {"Nlon",n_lon,"Nlat",n_lat,"time",nsteps});
        ncwrite(file_output, 'U', U);
        nccreate(file_output, 'V', 'Dimensions', {"Nlon",n_lon,"Nlat",n_lat,"time",nsteps});
        ncwrite(file_output, 'V', V);
        nccreate(file_output, 'T', 'Dimensions', {"Nlon",n_lon,"Nlat",n_lat,"time",nsteps});
        ncwrite(file_output, 'T', T);
        nccreate(file_output, 'Q', 'Dimensions', {"Nlon",n_lon,"Nlat",n_lat,"time",nsteps});
        ncwrite(file_output, 'Q', Q);

        n_snap = n_snap + nsteps;

    end

end
end
