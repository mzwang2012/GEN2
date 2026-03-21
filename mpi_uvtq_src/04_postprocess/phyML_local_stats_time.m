clear;
close all;

path_output = 'stats_fluct/';

% opt = 'pnu';
opt = 'lsdm';
scenario = 'ssp245';
flag_zeromean = 0; % set = 1 to enforce mean = 0 for ML results
flag_print = 0; % set = 1 to save figure as jpg files
flag_load_cmax = 0; % set = 1 to read saved color ranges

mem_start = 1;
mem_end = 10;

n_modes = 500;

year_start = 2010;
year_end = 2090
n_year_stats = 10;
t_year = year_start:n_year_stats:year_end;
n_files = length(t_year);

% set [day_start,day_end] = [1,365] for full-year stats
% set [day_start,day_end] = [152,243] for summer stats
day_start = 1;
day_end = 365;
n_day = day_end - day_start + 1;
n_step_per_day = 1; % # of time steps per day


load('clim_grid.mat');

n_lon = length(lon);
n_lat = length(lat);


load('coastlines.mat');

%% load stats
% RD
glb_rms_mean_rd = zeros(4,n_files);
glb_rms_std_rd = zeros(4,n_files);
glb_rms_qntl_975_cr = zeros(4,n_files);

glb_err_mean_cr = zeros(4,n_files);
glb_err_std_cr = zeros(4,n_files);
glb_err_qntl_975_cr = zeros(4,n_files);
glb_err_mean_ml = zeros(4,n_files);
glb_err_std_ml = zeros(4,n_files);
glb_err_qntl_975_ml = zeros(4,n_files);

nn = 1;
for year_read = year_start:n_year_stats:year_end

filename = strcat(path_output,'stats_UVTQ_',scenario,'_rd_',...
    'mem_',num2str(mem_start,'%02d'),'_',num2str(mem_end,'%02d'),'_',...
    num2str(year_read,'%d'),'_',num2str(year_read + n_year_stats - 1,'%d'),'_',...
    num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
load(filename,'local_mean','local_std','qntl_975','qntl_025');
local_mean = circshift(local_mean,n_lon/2,1);
local_std = circshift(local_std,n_lon/2,1);
qntl_975 = circshift(qntl_975,n_lon/2,1);
qntl_025 = circshift(qntl_025,n_lon/2,1);
mean_rd = local_mean;
std_rd = local_std;
qntl_975_rd = qntl_975;
qntl_025_rd = qntl_025;

load(filename,'local_skew','local_kurt');
local_skew = circshift(local_skew,n_lon/2,1);
local_kurt = circshift(local_kurt,n_lon/2,1);
skew_rd = local_skew;
kurt_rd = local_kurt;

% E
filename = strcat(path_output,'stats_UVTQ_',scenario,'_cr_',...
            'mem_',num2str(mem_start,'%02d'),'_',num2str(mem_end,'%02d'),'_',...
            num2str(year_read,'%d'),'_',num2str(year_read + n_year_stats - 1,'%d'),'_',...
           num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
load(filename,'local_mean','local_std','qntl_975','qntl_025');
local_mean = circshift(local_mean,n_lon/2,1);
local_std = circshift(local_std,n_lon/2,1);
qntl_975 = circshift(qntl_975,n_lon/2,1);
qntl_025 = circshift(qntl_025,n_lon/2,1);
mean_cr = local_mean;
std_cr = local_std;
qntl_975_cr = qntl_975;
qntl_025_cr = qntl_025;

load(filename,'local_skew','local_kurt');
local_skew = circshift(local_skew,n_lon/2,1);
local_kurt = circshift(local_kurt,n_lon/2,1);
skew_cr = local_skew;
kurt_cr = local_kurt;

% ML
% mem_start = 2;
% mem_end = mem_start;
filename = strcat(path_output,'stats_UVTQ_',scenario,'_',opt,'_',...
    'mem_',num2str(mem_start,'%02d'),'_',num2str(mem_end,'%02d'),'_',...
    num2str(year_read,'%d'),'_',num2str(year_read + n_year_stats - 1,'%d'),'_',...
    num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
load(filename,'local_mean','local_std','qntl_975','qntl_025');
local_mean = circshift(local_mean,n_lon/2,1);
local_std = circshift(local_std,n_lon/2,1);
qntl_975 = circshift(qntl_975,n_lon/2,1);
qntl_025 = circshift(qntl_025,n_lon/2,1);
mean_ml = local_mean;
if(flag_zeromean == 1)
    load('stats/mean_clim.mat');
    mean_ml = mean_clim;
end
std_ml = local_std;
qntl_975_ml = qntl_975;
qntl_025_ml = qntl_025;

load(filename,'local_skew','local_kurt');
local_skew = circshift(local_skew,n_lon/2,1);
local_kurt = circshift(local_kurt,n_lon/2,1);
skew_ml = local_skew;
kurt_ml = local_kurt;



%% compute error
S2_vec = sin((90 - lat)/180*pi);
S2_mat = repmat(reshape(S2_vec,[1,n_lat]),[n_lon,1]);
glb_rms_mean_rd(:,nn) = squeeze(sqrt(mean((mean_rd).^2.*S2_mat,[1,2])));
glb_rms_std_rd(:,nn) = squeeze(sqrt(mean((std_rd).^2.*S2_mat,[1,2])));
glb_rms_qntl_975_rd(:,nn) = squeeze(sqrt(mean((qntl_975_rd).^2.*S2_mat,[1,2])));
glb_rms_skew_rd(:,nn) = squeeze(sqrt(mean((skew_rd).^2.*S2_mat,[1,2])));
glb_rms_kurt_rd(:,nn) = squeeze(sqrt(mean((kurt_rd).^2.*S2_mat,[1,2])));

glb_err_mean_cr(:,nn) = squeeze(sqrt(mean((mean_cr - mean_rd).^2.*S2_mat,[1,2])));
glb_err_mean_ml(:,nn) = squeeze(sqrt(mean((mean_ml - mean_rd).^2.*S2_mat,[1,2])));
glb_err_std_cr(:,nn) = squeeze(sqrt(mean((std_cr - std_rd).^2.*S2_mat,[1,2])));
glb_err_std_ml(:,nn) = squeeze(sqrt(mean((std_ml - std_rd).^2.*S2_mat,[1,2])));
glb_err_qntl_975_cr(:,nn) = squeeze(sqrt(mean((qntl_975_cr - qntl_975_rd).^2.*S2_mat,[1,2])));
glb_err_qntl_975_ml(:,nn) = squeeze(sqrt(mean((qntl_975_ml - qntl_975_rd).^2.*S2_mat,[1,2])));
glb_err_skew_cr(:,nn) = squeeze(sqrt(mean((skew_cr - skew_rd).^2.*S2_mat,[1,2])));
glb_err_skew_ml(:,nn) = squeeze(sqrt(mean((skew_ml - skew_rd).^2.*S2_mat,[1,2])));
glb_err_kurt_cr(:,nn) = squeeze(sqrt(mean((kurt_cr - kurt_rd).^2.*S2_mat,[1,2])));
glb_err_kurt_ml(:,nn) = squeeze(sqrt(mean((kurt_ml - kurt_rd).^2.*S2_mat,[1,2])));

nn = nn + 1;
end

outname = strcat(path_output,'glb_err_',scenario,'.mat');
save(outname,'glb_err_mean_cr','glb_err_mean_ml','glb_err_std_cr','glb_err_std_ml',...
    'glb_err_qntl_975_cr','glb_err_qntl_975_ml',...
    'glb_err_skew_cr','glb_err_skew_ml',...
    'glb_err_kurt_cr','glb_err_kurt_ml',...
    'glb_rms_mean_rd','glb_rms_std_rd','glb_rms_qntl_975_rd',...
    'glb_rms_skew_rd','glb_rms_kurt_rd','t_year');