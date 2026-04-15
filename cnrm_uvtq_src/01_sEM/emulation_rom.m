%% Conditional Gaussian emulation of climate change scenarios 
% Training data: historical + ssp585, one of the ensemble members
% Test data: other ensemble members and new ssp scenarios
% 
% The emulation process:
% 1. Loads PCA coefficients for training data (historical + ssp585)
% 2. Loads global mean temperature for training and testing
% 3. Uses Emulator to predict coefficients for each ensemble member
% 4. Saves predicted coefficients for further analysis
%
% Dependencies:
% - PCA coefficients computed by pca_global_coeff_compute.m
% - Global temperature statistics from global_stats/ directory
% - Emulator function: rom_glbT_lin_mean_var_lagcorr_pred()

clear;
close all;

%% Load parameters from input_params.m first
run('input_params.m');

% Emulator configuration
maxlag = 5;                                  % Maximum lag for correlation analysis. Unit: days
scenario_train = scenario;                   % Scenario for training data  
scenario_pred = 'ssp126';                    % Scenario for prediction
n_ens_train = mem_end - mem_start + 1;       % Ensemble member used for training
n_ens_pred = 1;                              % Total number of ensemble members to process
n_mode_per_file = 50;                        % Number of modes per file
flag_plot = true;                         % Whether to plot the results 

% File paths (emulation-specific)
folder_global_stats = '../../cnrm_uvtq_data/global_stats/';

% Coefficient file naming pattern (should match pca_global_coeff_compute.m output)
coeff_historical_pattern = 'coeff_historical_%02d.mat';
coeff_ssp585_pattern = 'coeff_ssp585_%02d.mat';

% Global temperature statistics files
file_tas_historical = 'historical_tas_mean.mat';
file_tas_ssp585 = 'ssp585_tas_mean.mat';
if(strcmp(scenario_pred,scenario_train))
    file_tas_sspnew = 'ssp585_tas_mean.mat';
else
    file_tas_sspnew = strcat(scenario_pred,'_tas_mean.mat');
end

%% Derived values and validation

% Calculate time periods (using variables from input_params.m)
n_year_training = endYear - startYear + 1;
n_days_historical = (historical_end_year - startYear + 1) * nsteps;
n_days_ssp = (endYear - historical_end_year) * nsteps;
n_days_total = n_days_historical + n_days_ssp;

% Time indices (assume training and prediction time ranges are the same)
t_training = 1 :n_days_total;
t_pred = t_training;

fprintf('=== ROM Emulation Configuration ===\n');
fprintf('Training period: %d-%d (%d years)\n', startYear, endYear, n_year_training);
fprintf('PCA modes used: %d (out of %d available)\n', n_mode, n_mode);
fprintf('Training member: %d\n', n_ens_train);
fprintf('Ensemble members to process: %d\n', n_ens_pred);
fprintf('Maximum lag: %d\n', maxlag);
fprintf('Scenario: %s\n', scenario);

%% Ensure output directory exists
if(~exist(folder_sEM_output,'dir'))
    mkdir(folder_sEM_output);
    fprintf('Created output directory: %s\n', folder_sEM_output);
end

%% Load PCA eigenvalues for normalization
fprintf('\nLoading PCA eigenvalues...\n');
if(~isfile(file_mode))
    error('PCA modes file not found: %s', file_mode);
end

load(file_mode, 'lambda');
lambda = lambda / n_days_total;  % Normalize by total number of days
fprintf('Loaded %d eigenvalues\n', length(lambda));

%% Load PCA coefficients for training
fprintf('\nLoading PCA coefficients for training...\n');

% Calculate number of coefficient files needed
n_coeff_files = ceil(n_mode / n_mode_per_file);  % Assuming 50 modes per file
fprintf('Loading %d coefficient files...\n', n_coeff_files);

data_training = zeros(n_days_total, n_mode);
for k = 1:n_coeff_files
    fprintf('  Loading coefficient file %d/%d...\n', k, n_coeff_files);
    
    % Load historical coefficients
    filename_hist = fullfile(folder_output, sprintf(coeff_historical_pattern, k));
    if(~isfile(filename_hist))
        error('Historical coefficient file not found: %s', filename_hist);
    end
    load(filename_hist, 'coeff');
    coeff_historical = coeff;
    
    % Load ssp585 coefficients
    filename_ssp = fullfile(folder_output, sprintf(coeff_ssp585_pattern, k));
    if(~isfile(filename_ssp))
        error('SSP585 coefficient file not found: %s', filename_ssp);
    end
    load(filename_ssp, 'coeff');
    coeff_ssp585 = coeff;
    
    % Combine historical and ssp585 data
    coeff_combined = [coeff_historical; coeff_ssp585];
    
    % Store in training data array
    istart = (k-1) * n_mode_per_file + 1;
    iend = min(k * n_mode_per_file, n_mode);
    data_training(:, istart:iend) = coeff_combined(:, 1:(iend-istart+1), n_ens_train);
    
    clear coeff_historical coeff_ssp585 coeff_combined;
end

fprintf('Training data loaded: %d days × %d modes\n', size(data_training, 1), size(data_training, 2));

%% Load global temperature statistics
fprintf('\nLoading global temperature statistics...\n');

% Load historical temperature data
file_tas_hist = fullfile(folder_global_stats, file_tas_historical);
if(~isfile(file_tas_hist))
    error('Historical temperature file not found: %s', file_tas_hist);
end
load(file_tas_hist,'T_glb_mean');
tas_historical = T_glb_mean;

% Load ssp585 temperature data
file_tas_ssp = fullfile(folder_global_stats, file_tas_ssp585);
if(~isfile(file_tas_ssp))
    error('SSP585 temperature file not found: %s', file_tas_ssp);
end
load(file_tas_ssp,'T_glb_mean');
tas_ssp585 = T_glb_mean;

% Load testing temperature data
file_tas_sspnew = fullfile(folder_global_stats, file_tas_sspnew);
if(~isfile(file_tas_sspnew))
    error('Testing temperature file not found: %s', file_tas_sspnew);
end
load(file_tas_sspnew,'T_glb_mean');
tas_sspnew = T_glb_mean;

% Prepare training temperature data
T_glb_train = [tas_historical(:, n_ens_train); tas_ssp585(:, n_ens_train)];
T_glb_test = [tas_historical(:, n_ens_pred); tas_sspnew(:, n_ens_pred)];

fprintf('Temperature data loaded: %d days for training member %d\n', length(T_glb_train), n_ens_train);
fprintf('Temperature data loaded: %d days for testing member %d\n', length(T_glb_test), n_ens_pred);

%% Perform ROM emulation for each ensemble member
fprintf('\nStarting ROM emulation...\n');
fprintf('Processing %d ensemble members...\n', n_ens_pred);

for l = 1:n_ens_pred
    fprintf('\nProcessing ensemble member %d/%d...\n', l, n_ens_pred);
    
    % Set random seed for reproducibility
    rng(1);
    
    % Prepare test temperature data for current ensemble member
    T_glb_test = [tas_historical(:, l); tas_sspnew(:, l)];
    
    % Perform ROM prediction
    fprintf('  Running ROM prediction...\n');
    tic;
    coeff_cr = rom_glbT_lin_mean_var_lagcorr_pred(data_training, T_glb_train, T_glb_test, ...
                                                  t_training, t_pred, maxlag);
    elapsed_time = toc;
    fprintf('  ROM prediction completed in %.2f seconds\n', elapsed_time);
    
    % Save results
    file_output = fullfile(folder_sEM_output, sprintf('coeff_cr_lag%03d_%dmodes_%s_mem%03d.mat', ...
                                                      maxlag, n_mode, scenario_pred, l));
    
    save(file_output, 'coeff_cr', 'startYear', 'endYear', ...
         'maxlag', 'scenario_pred', 'n_ens_train', 'n_mode', 'l', 'elapsed_time', '-v7.3');
    
    fprintf('  Results saved to: %s\n', file_output);
    
    % Clear variables to free memory
    % clear coeff_cr T_glb_test;
end

%% Summary
fprintf('\n=== ROM Emulation Summary ===\n');
fprintf('Successfully processed %d ensemble members\n', n_ens_pred);
fprintf('Training period: %d-%d\n', startYear, endYear);
fprintf('PCA modes used: %d\n', n_mode);
fprintf('Maximum lag: %d\n', maxlag);
fprintf('Training member: %d\n', n_ens_train);
fprintf('Output directory: %s\n', folder_sEM_output);
fprintf('ROM emulation completed successfully!\n');

%% Compare predicted coefficients with reference
if(flag_plot)
    mva_days = 30; % moving average days
    for i_mode = 1:9:10
        coeff_rd_mva = movmean(data_training(:,i_mode),mva_days);
        coeff_cr_mva = movmean(coeff_cr(:,i_mode),mva_days);
        figure;
        plot(t_training,coeff_rd_mva,'r','linewidth',2);
        hold on;
        plot(t_training,coeff_cr_mva,'b','linewidth',2);
        legend('Reference','Predicted');
        xlabel('Time');
        ylabel('PCA coefficient');
        set(gca,'xtick',[1:365*10:n_days_total]);
        set(gca,'xticklabel',[startYear:10:endYear]);
        title(sprintf('Mode %d',i_mode));
        set(gca,'TickLabelInterpreter','latex','fontsize',12);
        set(gcf,'Units','inches','Position',[1 1 12 2.5]);
        print(strcat(folder_plot,'rom_time_series_mode',num2str(i_mode)),'-djpeg','-r200');
        close all;
    end
end

%% Optional: Nudging analysis (commented out by default)
% Uncomment the following section if you want to perform nudging analysis
%{
fprintf('\nPerforming nudging analysis...\n');
rng(1);
coeff_nu = rom_glbT_lin_mean_var_lagcorr_nudge(data_training, T_glb_train, T_glb_train, ...
                                               t_training, t_pred, maxlag, tau);

file_nudge = fullfile(folder_sEM_output, sprintf('coeff_nu_lag%03d_%dmodes_%s_tau%.2f.mat', ...
                                                 maxlag, n_mode, scenario, tau));
save(file_nudge, 'coeff_nu', 'startYear', 'endYear', ...
     'maxlag', 'scenario', 'n_ens_train', 'tau', '-v7.3');
fprintf('Nudging results saved to: %s\n', file_nudge);
%}
