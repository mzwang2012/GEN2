%% User-specified parameters for the following scripts:
% normalize/nc_to_hdf5.m
% normalize/nc_to_hdf5_loop.m
% normalize/normalize_train.m
% normalize/normalize_test.m
% normalize/normalize_test_loop.m
% normalize/hdf5_to_nc.m
% normalize/hdf5_to_nc_loop.m


% Model type: 'e3sm' or 'sEM'
model = 'sEM';

% Nudging type:
%   'cr'   - free-running data
%   'rnu'  - nudged & spectra corrected data
%   'lsnu' - large-scale nudged data
%   'lqnu' - large-scale + Q nudged data
nudge = 'lsnu';

% Scenario to use after the historical period
scenario = 'ssp585';

% Nudging timescale (hours)
tau = 6;

% Ensemble member
member = 1;

% Climatological mean option: 1 for full field, 0 for fluctuations only
opt_clim_mean = 0;

% Circshift flag: shift longitude by half the grid for centering
flag_circshift = false;

% Year range
startYear = 1950;
endYear = 2100;

% Number of steps per year (e.g., 365 for daily data)
nsteps = 365;

% Variables to process
var_list = 'UVTQ';

% Number of PCA modes kept (for sEM only)
n_mode = 500;

% Grid file containing variables: lon, lat
grid_file = '../../../cnrm_uvtq_data/clim_grid.mat';

% Input data paths
folder_parent = '/net/fs06/d3/mzwang/CNRM_uvtq/';
folder_rd = strcat(folder_parent, 'nudging_data_UVTQ/');
folder_e3sm = '/home/x-mwang8/ben/CLIM30_Struct/';
if(strcmp(nudge,'rnu'))
    folder_nu = strcat(folder_parent, 'DM_Results/SSP585F_Rnudged_Tau', num2str(tau,'%02d'), '_Struct/');
elseif(strcmp(nudge,'lsnu'))
    folder_nu = strcat(folder_parent, 'DM_Results/SSP585F_LSnudged_Tau', num2str(tau,'%02d'), '_Struct/');
elseif(strcmp(nudge,'lqnu'))
    folder_nu = strcat(folder_parent, 'DM_Results/SSP585F_LQnudged_Tau', num2str(tau,'%02d'), '_Struct/');
end

% HDF5 output directory (relative to normalize/)
folder_hdf5 = strcat(folder_parent, 'DM_Results/data_hdf5_Tau',num2str(tau,'%02d'),'/');

folder_normalized = strcat(folder_parent, 'DM_Results/data_normalized_Tau',num2str(tau,'%02d'),'/');


