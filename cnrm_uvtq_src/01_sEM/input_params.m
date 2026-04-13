%% User-specified parameters for the following scripts:
% clim_mean_compute.m
% pca_global_mode_compute.m
% pca_global_coeff_compute.m
% emulation_rom.m


% Input/output paths — CNRM-CM6-1-HR data
folder_raw = '/net/fs06/d3/CMIP6/CNRM-CM6-1-HR/';
folder_output = '/net/fs06/d3/mzwang/CNRM_uvtq/rom_output/'; % PCA modes stored location
folder_clim = '/net/fs06/d3/mzwang/CNRM_uvtq/rom_output/'; % climatological mean stored location
folder_plot = '../../cnrm_uvtq_figs/'; % figures stored location
folder_sEM_output = folder_output; % Emulator output stored location
% output file name
file_clim_mean = strcat(folder_clim,'CNRM_surface_Clim_Mean_Year_1950_2100_240x120_k4.nc');
file_mode = strcat(folder_output,'modes_tquv_1950_2100.mat');

% Grid file containing variables: lon (circshifted to [-180,180)), lat
grid_file = '../../cnrm_uvtq_data/clim_grid.mat';

% Ensemble member range (inclusive)
% CNRM-CM6-1-HR has a single realization (r1i1p1f2)
mem_start = 1;
mem_end = 1;

% Scenario to use after the historical period
scenario = 'ssp585';

% Historical period end year (inclusive)
historical_end_year = 2014;

% Year range
startYear = 1950;
endYear = 2100;

% Number of steps per year (e.g., 365 for daily data)
nsteps = 365;

% Number of PCA modes kept
n_mode = 500;

% Number of variables
n_variables = 4;

% Optional step skipping (reserved for future use)
skipstep = 1;
