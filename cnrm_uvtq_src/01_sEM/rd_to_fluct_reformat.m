clear;
close all;

%% User-specified parameters

% Input/output paths
folder_output = '/net/fs06/d3/mzwang/CNRM_uvtq/nudging_data_UVTQ/';
% folder_output = '../../data/sample_data/';
folder_clim = '/net/fs06/d3/mzwang/CNRM_uvtq/rom_output/'; % climatological mean stored location
% Grid file containing variables: lon, lat
grid_file = '../../cnrm_uvtq_data/clim_grid.mat';

% Scenario to use after the historical period
scenario = 'ssp585';

% Historical period end year (inclusive)
historical_end_year = 2014;

% Year range
startYear = 1950;
endYear = 2100;

% Number of steps per year (e.g., 365 for daily data)
nsteps = 365;

% Ensemble member to process
mem_start = 1;
mem_end = 1;

% Output options
write_prim = false; % true for writing primitive variables
write_fluc = true;  % true for writing fluctuations

% Derived values
n_ens = mem_end - mem_start + 1;
n_years = endYear - startYear + 1;

% File naming conventions
filehead_p = strcat(upper(scenario),'_Ref_');
filehead_f = strcat(upper(scenario),'F_Ref_');

% Climatological mean file
file_clim_mean = strcat(folder_clim,'CNRM_surface_Clim_Mean_Year_1950_2100_240x120_k4.nc');



%% Validation and setup

% Check if output options are valid
if(~write_prim && ~write_fluc)
    error('At least one output option must be enabled: write_prim or write_fluc');
end

% Ensure output directory exists
if(~exist(folder_output,'dir'))
    mkdir(folder_output);
end

% Create scenario-specific output folder
folder_scenario = fullfile(folder_output, upper(scenario));
if(~exist(folder_scenario,'dir'))
    mkdir(folder_scenario);
end

% Load coordinates
load(grid_file);
n_lon = length(lon);
n_lat = length(lat);

% Set up parameter structure for data loading
param.n_lon = n_lon;
param.n_lat = n_lat;

% Create coordinate grids
[lat_struct,lon_struct] = meshgrid(lat,lon);

%% Load climatological means (if computing fluctuations)

if(write_fluc)
    % Load climatological means from the computed file
    if(~isfile(file_clim_mean))
        error('Climatological mean file not found: %s\nPlease run clim_mean_compute.m first.', file_clim_mean);
    end
    
    U_mean = ncread(file_clim_mean,'U_mean');
    V_mean = ncread(file_clim_mean,'V_mean');
    T_mean = ncread(file_clim_mean,'T_mean');
    Q_mean = ncread(file_clim_mean,'Q_mean');
    
    fprintf('Loaded climatological means from: %s\n', file_clim_mean);
end

%% Main processing loop

fprintf('Starting processing for years %d-%d, ensemble members %d-%d\n', startYear, endYear, mem_start, mem_end);

for l = mem_start:mem_end
    fprintf('Processing ensemble member %d\n', l);
    
    for currentYear = startYear:endYear
        fprintf('Processing year: %d\n', currentYear);
        
        % Initialize arrays for current year
        U = zeros(n_lon,n_lat,nsteps);
        V = zeros(n_lon,n_lat,nsteps);
        T = zeros(n_lon,n_lat,nsteps);
        Q = zeros(n_lon,n_lat,nsteps);
        
        % Set scenario for data loading
        if(currentYear <= historical_end_year)
            param.scenario = 'historical';
        else
            param.scenario = lower(scenario);
        end
        
        % Set ensemble member identifier
        param.member = strcat('r',num2str(l,'%d'),'i1p1f1');
        
        % Load data for current year
        U = loaddata_CNRM_wrapper(currentYear,'U',param);
        V = loaddata_CNRM_wrapper(currentYear,'V',param);
        T = loaddata_CNRM_wrapper(currentYear,'T',param);
        Q = loaddata_CNRM_wrapper(currentYear,'Q',param);
        
        %% Output fluctuations as netcdf file
        if(write_fluc)
            % Compute fluctuations by subtracting climatological mean
            U_fluc = U - U_mean;
            V_fluc = V - V_mean;
            T_fluc = T - T_mean;
            Q_fluc = Q - Q_mean;
            
            % Create output filename for fluctuations
            file_output = fullfile(folder_scenario, ...
                sprintf('%sLevel71_Year%d_240x120_k4_r%02d.nc', filehead_f, currentYear, l));
            
            % Write fluctuations to netcdf
            write_netcdf_variables(file_output, U_fluc, V_fluc, T_fluc, Q_fluc, ...
                lat_struct, lon_struct, n_lon, n_lat, nsteps, 'fluctuations');
            
            fprintf('  Written fluctuations to: %s\n', file_output);
        end
        
        %% Output primitive variables as netcdf file
        if(write_prim)
            % Recover primitive variables by adding climatological mean back
            U_prim = U + U_mean;
            V_prim = V + V_mean;
            T_prim = T + T_mean;
            Q_prim = Q + Q_mean;
            
            % Create output filename for primitive variables
            file_output = fullfile(folder_scenario, ...
                sprintf('%sLevel71_Year%d_240x120_k4.nc', filehead_p, currentYear));
            
            % Write primitive variables to netcdf
            write_netcdf_variables(file_output, U_prim, V_prim, T_prim, Q_prim, ...
                lat_struct, lon_struct, n_lon, n_lat, nsteps, 'primitive');
            
            fprintf('  Written primitive variables to: %s\n', file_output);
        end
        
        % Clear year-specific data to free memory
        clear U V T Q;
        if(write_fluc)
            clear U_fluc V_fluc T_fluc Q_fluc;
        end
        if(write_prim)
            clear U_prim V_prim T_prim Q_prim;
        end
    end
end

fprintf('Processing completed successfully!\n');

%% Helper function to write netcdf variables
function write_netcdf_variables(filename, U, V, T, Q, lat_struct, lon_struct, n_lon, n_lat, nsteps, var_type)
    % Create netcdf file with all variables
    nccreate(filename,'lat_struct','Dimensions',{"Nlon",n_lon,"Nlat",n_lat},'format','netcdf4');
    ncwrite(filename,'lat_struct',lat_struct);
    
    nccreate(filename,'lon_struct','Dimensions',{"Nlon",n_lon,"Nlat",n_lat});
    ncwrite(filename,'lon_struct',lon_struct);
    
    nccreate(filename,'U','Dimensions',{"Nlon",n_lon,"Nlat",n_lat,"time",nsteps});
    ncwrite(filename,'U',U);
    
    nccreate(filename,'V','Dimensions',{"Nlon",n_lon,"Nlat",n_lat,"time",nsteps});
    ncwrite(filename,'V',V);
    
    nccreate(filename,'T','Dimensions',{"Nlon",n_lon,"Nlat",n_lat,"time",nsteps});
    ncwrite(filename,'T',T);
    
    nccreate(filename,'Q','Dimensions',{"Nlon",n_lon,"Nlat",n_lat,"time",nsteps});
    ncwrite(filename,'Q',Q);
end
