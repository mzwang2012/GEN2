%% User-specified parameters for the following scripts:
% loaddata_sEM.m
% phyML_local_stats_UVTQ.m


% Scenario to use after the historical period
scenario = 'ssp585';

% Nudging timescale (hours)
tau = 6;

% Number of PCA modes kept (for sEM only)
n_mode = 50;

% Climatological mean option: 1 for full field, 0 for fluctuations only
opt_clim_mean = 0;

% Ensemble member range
mem_start = 1;
mem_end = 10;

% Variables to process
var_list = 'R';

% Number of steps per year (e.g., 365 for daily data)
nsteps = 365;

% Day range for statistics (1-365 for full year, 152-243 for JJA)
day_start = 1;
day_end = 365;

% Year range for statistics
year_start = 2090;
year_end = 2099;
n_year_stats = 10;

% Grid file containing variables: lon, lat
grid_file = '../../mpi_pr_data/clim_grid.mat';

% Climatological mean file (needed when opt_clim_mean == 1)
file_clim = '../../mpi_pr_data/pca_global_ens01/MPI_Level71_Clim_Mean_Year_1950_2100_240x120_k4.nc';

%% Derived paths (no need to modify below this line)

% Data root path (Svante/fs06)
if(n_mode == 500)
    folder_parent = '/net/fs06/d3/mzwang/MPI_pr/';
elseif(n_mode == 50)
    folder_parent = '/net/fs06/d3/mzwang/MPI_pr_50modes/';
else
    error('Unsupported n_mode: %d. Valid options: 50, 500', n_mode);
end

% Fluctuation flag string
if(opt_clim_mean == 0)
    str_f = 'F';
else
    str_f = '';
end

% ML output subfolder (used when opt == 'dm')
folder_dm = strcat('sEM', num2str(n_mode,'%d'), str_f, '_LSnudged_FreeML_Struct/');

% Output path for statistics
if(opt_clim_mean == 0)
    if(n_mode == 500)
        path_output = '../../mpi_pr_data/stats_fluct/500modes/';
    elseif(n_mode == 50)
        path_output = '../../mpi_pr_data/stats_fluct/50modes/';
    end
else
    path_output = '../../mpi_pr_data/stats/';
end

% if tau is not equal to 6, add subfolder tauxx to the path_output
if(tau ~= 6)
    path_output = strcat(path_output, 'tau', num2str(tau,'%02d'), '/');
end

% create the folder if it doesn't exist
if ~exist(path_output, 'dir')
    mkdir(path_output)
end
