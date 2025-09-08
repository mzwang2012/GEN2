clear;
close all;

% currentFile = mfilename;
% fileIdx = str2num(currentFile(end-1:end));
% disp(fileIdx);
% n_seed = fileIdx;

n_seed = 1;

n_eig = 500;
maxlag = 8; % *3hrs
tau = 2; % * 3hrs
tau_hrs = tau*3;

folder = '/home/x-mwang8/data_proj_mth24/MW_nudging/ERA5/PCA_UVTQ_3hr/train_07_14/';
n_year_pred = 40; % total years of free running & reference data
n_hr_pred = 365*8*n_year_pred;
t_pred = 1:n_hr_pred;

year_training_start = 2007; %2011; %2007;
year_training_end = 2014; %2014; %2014;
% year_training_start = 2007; %2011; %2007;
% year_training_end = 2014; %2014; %2014;
n_year_training = year_training_end - year_training_start + 1; % use 5 years for nudging
n_hr_training = 365*8*n_year_training;
t_training = (year_training_start-1979)*365*8+1:(year_training_end-1979+1)*365*8;


%% load grid and get the coarse grid
load('clim_grid.mat');
[n_lon,n_lat] = size(lon_struct);

% S_vec = sqrt(sin((90 - lat)/180*pi));
% S_mat = repmat(reshape(S_vec,[1,n_lat]),[n_lon,1]);
% nlength = n_lon * n_lat;

%% load global mean tmx
load('T_glb_mean.mat','T_glb_mean');

T_glb = T_glb_mean;
clear T_glb_mean;
%% load PCA coefficients
coeff_full = zeros(365*40*8,n_eig);
n_file = ceil(n_eig/50);
for k=1:n_file
    load(strcat(folder,'tquv_3hr_pca_07_14_coeff_',num2str(k,'%02d'),'.mat'),'coeff');
    istart = (k-1)*50 + 1;
    iend = k*50;
    coeff_full(:,istart:iend) = coeff;
end
coeff = coeff_full;
clear coeff_full;
% load('PCA/eigs_uvtq_3hr_PCA_07_14.mat','lambda');
% lambda = lambda(1,:);

%%
data_training = coeff(t_training,1:n_eig);
rng(n_seed);
%coeff_cr = rom_glbT_lin_mean_pred(data_training,T_glb(t_training),T_glb(1:n_hr_pred),...
%   t_training,t_pred);
%coeff_cr = rom_glbT_lin_mean_lagcorr_pred(data_training,T_glb(t_training),T_glb(1:n_hr_pred),...
%   t_training,t_pred,maxlag);
%disp('cr done!');
%clear data_training;
rng(n_seed);
disp('start nu!');
% coeff_nu = rom_glbT_lin_mean_var_nudge(data_training,t_training,t_training,t_training,t_training,tau);
data_nudge = coeff(1:n_hr_pred,1:n_eig);
%coeff_nu = rom_glbT_lin_mean_nudge(data_nudge,T_glb(t_training),T_glb(1:n_hr_pred),...
%   t_training,t_pred,tau);
coeff_nu = rom_glbT_lin_mean_lagcorr_Qnudge(data_nudge,T_glb(t_training),T_glb(1:n_hr_pred),...
   t_training,t_pred,maxlag,tau);
% [coeff_nu,tau_array] = rom_glbT_lin_mean_nudge_adptau(data_nudge,T_glb(t_training),T_glb(1:n_hr_pred),...
%     t_training,t_pred);
disp('nu done!');
clear data_nudge;
% coeff_rd = coeff(1:n_hr_pred,1:n_eig);

% correct the mean and variance for the nudged coefficients:
% coeff_nu = coeff_nu - mean(coeff_nu(1:n_day_training,:),1);
% coeff_nu = coeff_nu .* std(coeff_cr(1:n_day_training,:),[],1) ./ std(coeff_cr(1:n_day_training,:),[],1);
% coeff_nu = coeff_nu + mean(coeff_cr(1:n_day_training,:),1);

%file_output = strcat(folder,'coeff_cr_lag',num2str(maxlag,'%03d'),'_',num2str(n_eig,'%d'),'modes_',num2str(n_seed,'%02d'),'.mat');
%save(file_output,'coeff_cr','year_training_start','year_training_end','maxlag');
%file_output = strcat(folder,'coeff_cr_',num2str(n_eig,'%d'),'modes_',num2str(n_seed,'%02d'),'.mat');
%save(file_output,'coeff_cr','year_training_start','year_training_end');
file_output = strcat(folder,'coeff_Qnu_lag',num2str(maxlag,'%03d'),'_',num2str(n_eig,'%d'),'modes_tau',num2str(tau_hrs,'%d'),...
              '_',num2str(n_seed,'%02d'),'.mat');
save(file_output,'coeff_nu','coeff_nu','year_training_start','year_training_end','tau_hrs','maxlag');
%file_output = strcat(folder,'coeff_nu_',num2str(n_eig,'%d'),'modes_tau',num2str(tau_hrs,'%d'),...
%              '_',num2str(n_seed,'%02d'),'.mat');
%save(file_output,'coeff_nu','coeff_nu','year_training_start','year_training_end','tau_hrs');
% file_output = strcat(folder,'coeff_nu_',num2str(n_eig,'%d'),'modes_adptau_half.mat');
% save(file_output,'coeff_nu','coeff_nu','year_training_start','year_training_end','tau_array');


%% export
% file_output = strcat('nudging/POD_Space_ML/nudging_data/ERA5_PCA_coeff_train_',...
%     num2str(year_training_start,'%d'),'_',...
%     num2str(year_training_end,'%d'),'_tau_6.0.mat');
% save(file_output,'tau','coeff_nu',...
%     'coeff_cr','n_year_training','year_training_start','year_training_end');
% save('nudging_data/UVTQ_PCA_coeff_50modes_train_2007_2014_tau_6days.mat','coeff_rd','coeff_cr','coeff_nu');
