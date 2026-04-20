%% Globally-averaged error/RMS time series across year windows.
%  Loads per-window stats files written by phyML_local_stats_UVTQ.m for
%  rd / cr / <opt>, and summarises them as area-weighted RMS quantities
%  versus the starting year of each window.
clearvars -except opt scenario;
close all;

%% Shared parameters (paths, grid file, year range, tau, etc.)
run('input_params.m');

% ML variant to evaluate:
%   'cr'   - free-running (also always loaded below)
%   'rnu'  - spectrally-corrected nudged
%   'lsnu' - local mean-scale nudged
%   'lqnu' - local mean-scale + Q nudged
%   'lsdm' - large-scale diffusion model (GEN^2)
if ~exist('opt','var'); opt = 'lsdm'; end

flag_zeromean = 0;  % set = 1 to enforce mean = 0 for ML results

%% Resolve stats paths
% input_params.m already switches path_output between stats/ and stats_fluct/
% and appends tauXX/ when tau != 6.  For the error time series we always
% read rd/cr from the base folder (those stats are tau-independent) but
% read lsdm from the tauXX/ subfolder when tau != 6.
if opt_clim_mean == 0
    path_base = '../../cnrm_uvtq_data/stats_fluct/';
else
    path_base = '../../cnrm_uvtq_data/stats/';
end
if tau == 6
    path_lsdm = path_base;
else
    path_lsdm = strcat(path_base, 'tau', num2str(tau,'%02d'), '/');
end

%% Grid
load(grid_file);
n_lon = length(lon);
n_lat = length(lat);

%% Year windows
t_year  = year_start:n_year_stats:year_end;
n_files = length(t_year);
n_var   = length(var_list);

%% Preallocate
glb_rms_mean_rd     = zeros(n_var, n_files);
glb_rms_std_rd      = zeros(n_var, n_files);
glb_rms_qntl_975_rd = zeros(n_var, n_files);
glb_rms_skew_rd     = zeros(n_var, n_files);
glb_rms_kurt_rd     = zeros(n_var, n_files);

% glb_err_mean_cr     = zeros(n_var, n_files);
% glb_err_std_cr      = zeros(n_var, n_files);
% glb_err_qntl_975_cr = zeros(n_var, n_files);
% glb_err_skew_cr     = zeros(n_var, n_files);
% glb_err_kurt_cr     = zeros(n_var, n_files);

glb_err_mean_ml     = zeros(n_var, n_files);
glb_err_std_ml      = zeros(n_var, n_files);
glb_err_qntl_975_ml = zeros(n_var, n_files);
glb_err_skew_ml     = zeros(n_var, n_files);
glb_err_kurt_ml     = zeros(n_var, n_files);

%% Area weights (sin of colatitude)
S2_vec = sin((90 - lat)/180*pi);
S2_mat = repmat(reshape(S2_vec,[1,n_lat]),[n_lon,1]);

%% Load stats for each window and accumulate globally-averaged RMS
nn = 1;
for year_read = year_start:n_year_stats:year_end
    disp(year_read);
    year_tag = strcat(num2str(year_read,'%d'),'_', ...
                      num2str(year_read + n_year_stats - 1,'%d'));

    % --- RD ---
    filename = strcat(path_base,'stats_UVTQ_',scenario,'_rd_',...
        'mem_',num2str(mem_start,'%02d'),'_',num2str(mem_end,'%02d'),'_',...
        year_tag,'_',...
        num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
    load(filename,'local_mean','local_std','qntl_975','qntl_025',...
                  'local_skew','local_kurt');
    mean_rd     = circshift(local_mean, n_lon/2, 1);
    std_rd      = circshift(local_std,  n_lon/2, 1);
    qntl_975_rd = circshift(qntl_975,   n_lon/2, 1);
    skew_rd     = circshift(local_skew, n_lon/2, 1);
    kurt_rd     = circshift(local_kurt, n_lon/2, 1);

    % --- CR ---
    % filename = strcat(path_base,'stats_UVTQ_',scenario,'_cr_',...
    %     'mem_',num2str(mem_start,'%02d'),'_',num2str(mem_end,'%02d'),'_',...
    %     year_tag,'_',...
    %     num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
    % load(filename,'local_mean','local_std','qntl_975','qntl_025',...
    %               'local_skew','local_kurt');
    % mean_cr     = circshift(local_mean, n_lon/2, 1);
    % std_cr      = circshift(local_std,  n_lon/2, 1);
    % qntl_975_cr = circshift(qntl_975,   n_lon/2, 1);
    % skew_cr     = circshift(local_skew, n_lon/2, 1);
    % kurt_cr     = circshift(local_kurt, n_lon/2, 1);

    % --- ML (opt) ---
    filename = strcat(path_lsdm,'stats_UVTQ_',scenario,'_',opt,'_',...
        'mem_',num2str(mem_start,'%02d'),'_',num2str(mem_end,'%02d'),'_',...
        year_tag,'_',...
        num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
    load(filename,'local_mean','local_std','qntl_975','qntl_025',...
                  'local_skew','local_kurt');
    mean_ml     = circshift(local_mean, n_lon/2, 1);
    std_ml      = circshift(local_std,  n_lon/2, 1);
    qntl_975_ml = circshift(qntl_975,   n_lon/2, 1);
    skew_ml     = circshift(local_skew, n_lon/2, 1);
    kurt_ml     = circshift(local_kurt, n_lon/2, 1);
    if flag_zeromean == 1
        load('stats/mean_clim.mat','mean_clim');
        mean_ml = mean_clim;
    end

    %% Globally-averaged RMS (reference magnitude and rd/ml errors)
    glb_rms_mean_rd(:,nn)     = squeeze(sqrt(mean(mean_rd    .^2 .* S2_mat, [1,2])));
    glb_rms_std_rd(:,nn)      = squeeze(sqrt(mean(std_rd     .^2 .* S2_mat, [1,2])));
    glb_rms_qntl_975_rd(:,nn) = squeeze(sqrt(mean(qntl_975_rd.^2 .* S2_mat, [1,2])));
    glb_rms_skew_rd(:,nn)     = squeeze(sqrt(mean(skew_rd    .^2 .* S2_mat, [1,2])));
    glb_rms_kurt_rd(:,nn)     = squeeze(sqrt(mean(kurt_rd    .^2 .* S2_mat, [1,2])));

    % glb_err_mean_cr(:,nn)     = squeeze(sqrt(mean((mean_cr    - mean_rd    ).^2 .* S2_mat, [1,2])));
    % glb_err_std_cr(:,nn)      = squeeze(sqrt(mean((std_cr     - std_rd     ).^2 .* S2_mat, [1,2])));
    % glb_err_qntl_975_cr(:,nn) = squeeze(sqrt(mean((qntl_975_cr - qntl_975_rd).^2 .* S2_mat, [1,2])));
    % glb_err_skew_cr(:,nn)     = squeeze(sqrt(mean((skew_cr    - skew_rd    ).^2 .* S2_mat, [1,2])));
    % glb_err_kurt_cr(:,nn)     = squeeze(sqrt(mean((kurt_cr    - kurt_rd    ).^2 .* S2_mat, [1,2])));

    glb_err_mean_ml(:,nn)     = squeeze(sqrt(mean((mean_ml    - mean_rd    ).^2 .* S2_mat, [1,2])));
    glb_err_std_ml(:,nn)      = squeeze(sqrt(mean((std_ml     - std_rd     ).^2 .* S2_mat, [1,2])));
    glb_err_qntl_975_ml(:,nn) = squeeze(sqrt(mean((qntl_975_ml - qntl_975_rd).^2 .* S2_mat, [1,2])));
    glb_err_skew_ml(:,nn)     = squeeze(sqrt(mean((skew_ml    - skew_rd    ).^2 .* S2_mat, [1,2])));
    glb_err_kurt_ml(:,nn)     = squeeze(sqrt(mean((kurt_ml    - kurt_rd    ).^2 .* S2_mat, [1,2])));

    nn = nn + 1;
end

%% Save summary time series
outname = strcat(path_lsdm,'glb_err_',scenario,'_',opt,'_',...
    'tau',num2str(tau,'%02d'),'_',...
    'mem_',num2str(mem_start,'%02d'),'_',num2str(mem_end,'%02d'),'_',...
    num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
    num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
save(outname, ...
    'glb_err_mean_ml', ...
    'glb_err_std_ml', ...
    'glb_err_qntl_975_ml', ...
    'glb_err_skew_ml', ...
    'glb_err_kurt_ml', ...
    'glb_rms_mean_rd','glb_rms_std_rd','glb_rms_qntl_975_rd', ...
    'glb_rms_skew_rd','glb_rms_kurt_rd', ...
    't_year','var_list','scenario','opt','tau', ...
    'mem_start','mem_end','day_start','day_end');
% save(outname, ...
%     'glb_err_mean_cr','glb_err_mean_ml', ...
%     'glb_err_std_cr','glb_err_std_ml', ...
%     'glb_err_qntl_975_cr','glb_err_qntl_975_ml', ...
%     'glb_err_skew_cr','glb_err_skew_ml', ...
%     'glb_err_kurt_cr','glb_err_kurt_ml', ...
%     'glb_rms_mean_rd','glb_rms_std_rd','glb_rms_qntl_975_rd', ...
%     'glb_rms_skew_rd','glb_rms_kurt_rd', ...
%     't_year','var_list','scenario','opt','tau', ...
%     'mem_start','mem_end','day_start','day_end');
