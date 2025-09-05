clear;
close all;

n_eig = 500;
tau = 1;
mem_train = 1;
n_ens = 1;
maxlag = 5;
folder_output = '/net/fs06/d3/mzwang/MPI_uvtq/rom_output/';

coeff_id = 1;
year_training_start = 1950;
year_training_end = 2100;
n_year_training = year_training_end - year_training_start + 1;
t_training = (year_training_start-1950)*365+1:(year_training_end-1950+1)*365;
scenario = 'ssp585';

n_days_historical = (2015 - 1950)*365;
time_historical = 1:n_days_historical;
n_days_ssp = (2100-2015+1)*365;
time_ssp = (n_days_historical+1):(n_days_historical+n_days_ssp);

n_year_pred = 2100 - 1950 + 1;
n_day_pred = n_year_pred * 365;
t_pred = 1:n_day_pred;

load('pca_global_ens01/modes_tquv_1950_2100.mat','lambda');
lambda = lambda / (n_days_historical+n_days_ssp);

%% load coefficients
l1 = n_year_training*365;
data_training = zeros(l1,n_eig);
for k = 1:(n_eig/50)
    disp(k);
    filename = strcat('pca_global_ens01/tquv_365_global_historical_coeff_',num2str(k,'%02d'),'.mat');
    load(filename,'coeff');
    coeff_historical = coeff;

    %% DANGER ZONE!!!!!!!!!! Always use ssp585 for training !!!!!!!!!! %%
    filename = strcat('pca_global_ens01/tquv_365_global_ssp585_coeff_',num2str(k,'%02d'),'.mat');
    load(filename,'coeff');
    coeff_ssp585 = coeff;

    % combine historical and ssp585 into one array
    coeff = [coeff_historical; coeff_ssp585];

    istart = (k-1)*50+1;
    iend = k*50;
    data_training(:,istart:iend) = coeff;
end


%% load global stats
load('global_stats/historical_tas_mean.mat');
tas_historical = T_glb_mean(:,:);

load('global_stats/ssp585_tas_mean.mat');
tas_ssp585 = T_glb_mean(:,:);

%%
T_glb_train = [tas_historical(:,mem_train);tas_ssp585(:,mem_train)];
% T_glb = T_glb - repmat(Tmx_clim,[151,1]);

%for l = 1:n_eig
%    disp(l);
%    rng(1);
%    coeff_cr = rom_glbT_lin_mean_var_lagcorr_pred(data_training,T_glb_train,T_glb_test,...
%        t_training,t_pred,maxlag);    
%    file_output = strcat(folder_output,'coeff_cr_lag',num2str(maxlag,'%03d'),'_',num2str(n_eig,'%d'),'modes_',scenario,'_mem',num2str(l,'%02d'),'.mat');
%    save(file_output,'coeff_cr','year_training_start','year_training_end','maxlag','scenario','mem_train');
%end
disp('start nuding!');
l = 1;
T_glb_test = [tas_historical(:,l);tas_ssp585(:,l)];
rng(1);
coeff_nu = rom_glbT_lin_mean_var_lagcorr_nudge(data_training,T_glb_train,T_glb_train,t_training,t_pred,maxlag,tau);
file_output = strcat(folder_output,'coeff_nu_lag',num2str(maxlag,'%03d'),'_tau',num2str(tau,'%.2f'),'_',...
	      num2str(n_eig,'%d'),'modes_',scenario,'_mem',num2str(l,'%02d'),'.mat');
save(file_output,'coeff_nu','year_training_start','year_training_end','maxlag','scenario','mem_train');

