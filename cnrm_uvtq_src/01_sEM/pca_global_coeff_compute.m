%% Compute PCA coefficients for U, V, T, Q data projected onto PCA modes
% Projects CMIP6 data onto pre-computed PCA modes to obtain time series coefficients
% Assumes PCA modes have been computed using pca_global_mode_compute.m
clear;
close all;

% Get batch index from filename for parallel processing
currentFile = mfilename;
fileIdx = str2num(currentFile(end-1:end));
disp(fileIdx);
% fileIdx = 1;
coeff_scenario = 'ssp585'; % set to 'historical' first, then 'ssp585'. 
                                % Store the coefficients as separate files.
                                % The file name should be like 'coeff_historical_01.mat'
                                % or 'coeff_ssp585_01.mat'

%% Initialization
% Mode range to process (can be adjusted for parallel processing)
mode_offset = 0;  % Offset for parallel processing
modes_per_batch = 50;  % Number of modes to process in this batch


% Calculate mode range for this batch
startMode = (fileIdx - mode_offset - 1) * modes_per_batch + 1;
endMode = (fileIdx - mode_offset) * modes_per_batch;

fprintf('Processing modes %d to %d (batch %d)\n', startMode, endMode, fileIdx);

%% Load parameters from input_params.m
run('input_params.m');

%% set coeff_startYear and coeff_endYear, depending on the scenario
if(strcmp(coeff_scenario,'historical'))
    coeff_startYear = startYear;
    coeff_endYear = historical_end_year;
else
    coeff_startYear = historical_end_year + 1;
    coeff_endYear = endYear;
end

%% Derived values
n_ens = mem_end - mem_start + 1;
n_years = coeff_endYear - coeff_startYear + 1;
n_snaps = n_years * nsteps;

% Validate mode range
if startMode < 1 || endMode > n_mode
    error('Mode range %d-%d is invalid. Available modes: 1-%d', startMode, endMode, n_mode);
end

fprintf('Processing %d years (%d-%d), %d ensemble members, modes %d-%d\n', ...
    n_years, coeff_startYear, coeff_endYear, n_ens, startMode, endMode);

%% Load coordinates and setup
load(grid_file);
n_lon = length(lon);
n_lat = length(lat);
param.n_lon = n_lon;
param.n_lat = n_lat;

% Create area weighting matrix for spherical coordinates
S_vec = sqrt(sin((90 - lat)/180*pi));
S_mat = repmat(reshape(S_vec,[1,n_lat]),[n_lon,1]);

%% Load climatological means and PCA modes
fprintf('Loading climatological means and PCA modes...\n');

% Load climatological means and global standard deviations
if(~isfile(file_clim_mean))
    error('Climatological mean file not found: %s\nPlease run clim_mean_compute.m first.', file_clim_mean);
end

U_mean = ncread(file_clim_mean,'U_mean');
V_mean = ncread(file_clim_mean,'V_mean');
T_mean = ncread(file_clim_mean,'T_mean');
Q_mean = ncread(file_clim_mean,'Q_mean');
U_glb_std = ncread(file_clim_mean,'U_glb_std');
V_glb_std = ncread(file_clim_mean,'V_glb_std');
T_glb_std = ncread(file_clim_mean,'T_glb_std');
Q_glb_std = ncread(file_clim_mean,'Q_glb_std');

% Load PCA modes
if(~isfile(file_mode))
    error('PCA mode file not found: %s\nPlease run pca_global_mode_compute.m first.', file_mode);
end

load(file_mode, 'lambda', 'mode_U', 'mode_V', 'mode_T', 'mode_Q', 'n_mode');
% VERY IMPORTANT!!!!!!!!!!!!!
disp('multiply mode shapes by S_mat');
mode_T = mode_T .* S_mat;
mode_Q = mode_Q .* S_mat;
mode_U = mode_U .* S_mat;
mode_V = mode_V .* S_mat;

% Validate mode range against available modes
if endMode > n_mode
    error('Requested mode range %d-%d exceeds available modes (1-%d)', startMode, endMode, n_mode);
end

fprintf('Successfully loaded %d PCA modes\n', n_mode);

%% Initialize coefficient array
n_modes_batch = endMode - startMode + 1;
coeff = zeros(n_snaps, n_modes_batch, n_ens);

fprintf('Initialized coefficient array: %d snapshots × %d modes × %d ensemble members\n', ...
    n_snaps, n_modes_batch, n_ens);

%% Project CMIP6 data onto PCA modes
fprintf('Starting projection of data onto PCA modes...\n');

for l = mem_start:mem_end
    fprintf('Processing ensemble member %d/%d\n', l, mem_end);
    
    % Set ensemble member identifier
    param.member = strcat('r',num2str(l,'%d'),'i1p1f1');
    
    for k = 1:n_years
        currentYear = coeff_startYear + k - 1;
        fprintf('  Processing year %d (%d/%d)\n', currentYear, k, n_years);
        
        % Set scenario for data loading
        if(currentYear <= historical_end_year)
            param.scenario = 'historical';
        else
            param.scenario = scenario;
        end
        
        % Load data for current year
        U = loaddata_CNRM_wrapper(currentYear,'U',param);
        V = loaddata_CNRM_wrapper(currentYear,'V',param);
        T = loaddata_CNRM_wrapper(currentYear,'T',param);
        Q = loaddata_CNRM_wrapper(currentYear,'Q',param);
        
        % Normalize data by subtracting climatological mean and dividing by global standard deviation
        % Apply area weighting for spherical coordinates
        T_norm = (T - T_mean) / T_glb_std .* S_mat;
        Q_norm = (Q - Q_mean) / Q_glb_std .* S_mat;
        U_norm = (U - U_mean) / U_glb_std .* S_mat;
        V_norm = (V - V_mean) / V_glb_std .* S_mat;
        
        % Project each time step onto PCA modes
        for j = startMode:endMode
            jndx = j - startMode + 1;
            
            for i = 1:nsteps
                indx = nsteps * (k-1) + i;
                
                % Compute projections for each variable
                proj_T = sum(T_norm(:,:,i) .* mode_T(:,:,j), 'all');
                proj_Q = sum(Q_norm(:,:,i) .* mode_Q(:,:,j), 'all');
                proj_U = sum(U_norm(:,:,i) .* mode_U(:,:,j), 'all');
                proj_V = sum(V_norm(:,:,i) .* mode_V(:,:,j), 'all');
                
                % Store combined projection coefficient
                coeff(indx, jndx, l) = proj_U + proj_V + proj_T + proj_Q;
            end
        end
        
        % Clear year-specific data to free memory
        clear U V T Q U_norm V_norm T_norm Q_norm;
    end
end

%% Save results
fprintf('Saving results...\n');

% Ensure output directory exists
if(~exist(folder_output,'dir'))
    mkdir(folder_output);
end

% Create output filename
outname = fullfile(folder_output, sprintf('coeff_%s_%02d.mat', coeff_scenario, fileIdx));

% Save results with metadata
save(outname, 'coeff_startYear', 'coeff_endYear', 'startMode', 'endMode', 'coeff', ...
    'coeff_scenario', 'mem_start', 'mem_end', 'n_mode', 'lambda', 'fileIdx', '-v7.3');

fprintf('Results saved to: %s\n', outname);
fprintf('Processing completed successfully!\n');

%% Summary statistics
fprintf('\n=== Summary ===\n');
fprintf('Mode range processed: %d-%d\n', startMode, endMode);
fprintf('Years processed: %d-%d (%d years)\n', coeff_startYear, coeff_endYear, n_years);
fprintf('Ensemble members: %d-%d (%d members)\n', mem_start, mem_end, n_ens);
fprintf('Total snapshots: %d\n', n_snaps);
fprintf('Coefficient array size: %s\n', mat2str(size(coeff)));
fprintf('Output file: %s\n', outname);

% fprintf('\n=== Sanity check: Compare with lambda ===\n');
% fprintf('Normalize lambda by: %d\n', (endYear - startYear + 1) * nsteps);
% lambda_batch = lambda(startMode:endMode) / ((endYear - startYear + 1) * nsteps);
% coeff_batch = coeff(:,:,1);
% coeff_var = var(coeff_batch,0,1);
% error = squeeze(coeff_var) - lambda_batch;
% disp(max(abs(error)));

