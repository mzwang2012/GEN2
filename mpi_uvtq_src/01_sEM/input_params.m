%% User-specified parameters for the following scripts:
% clim_mean_compute.m
% pca_global_mode_compute.m
% pca_global_coeff_compute.m
% emulation_rom.m


% Input/output paths — CNRM-CM6-1-HR data
%folder_raw = '/net/fs06/d3/lutjens/bc3/data/raw/CMIP6/MPI-ESM1-2-LR/';
folder_output = '../../cmip6_data/pca_global_ens01/'; % PCA modes stored location
folder_clim = '../../cmip6_data/pca_global_ens01/'; % climatological mean stored location
folder_plot = '../../cmip6_figs/'; % figures stored location
folder_sEM_output = folder_output; % Emulator output stored location
% output file name
file_clim_mean = strcat(folder_clim,'MPI_surface_Clim_Mean_Year_1950_2100_240x120_k4.nc');
file_mode = strcat(folder_output,'modes_tquv_1950_2100.mat');

% Reference NetCDF file for loading coordinates (lat, lon)
coord_file = strcat(folder_raw,'historical/huss/hussmax_day_CNRM-CM6-1-HR_historical_1950.nc');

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
n_mode = 10;

% Number of variables
n_variables = 4;

% Optional step skipping (reserved for future use)
skipstep = 1;


