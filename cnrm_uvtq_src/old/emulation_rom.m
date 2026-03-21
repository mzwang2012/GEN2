clear;
close all;

n_eig = 2000;
tau = 6;
scenario = 'ssp585';

year_training_start = 1950;
year_training_end = 2100;
n_year_training = year_training_end - year_training_start + 1;
t_training = (year_training_start-1950)*365+1:(year_training_end-1950+1)*365;

n_days_historical = (2015 - 1950)*365;
time_historical = 1:n_days_historical;
n_days_ssp = (2100-2015+1)*365;
time_ssp = (n_days_historical+1):(n_days_historical+n_days_ssp);

n_year_pred = 2100 - 1950 + 1;
n_day_pred = n_year_pred * 365;
t_pred = 1:n_day_pred;

%% load PCA coefficients
disp('start loading pca coefficients');
l1 = n_year_training*365;
data_training = zeros(l1,n_eig);
for k = 1:(n_eig/50)
    disp(k);
    filename = strcat('pca_global/uvtq_365_global_historical_coeff_',num2str(k,'%02d'),'.mat');
    load(filename,'coeff');
    coeff_historical = coeff;

    %% DANGER ZONE!!!!!!!!!! Always use ssp585 for training !!!!!!!!!! %%
    filename = strcat('pca_global/uvtq_365_global_ssp585_coeff_',num2str(k,'%02d'),'.mat');
    load(filename,'coeff');
    coeff_ssp585 = coeff;

    % combine historical and ssp585 into one array
    coeff = [coeff_historical; coeff_ssp585];

    istart = (k-1)*50+1;
    iend = k*50;
    data_training(:,istart:iend) = coeff;
end
disp('finish loading pca coefficients');

%% load global stats
%load('pca_global/Tmx_clim_historical_day.mat','Tmx_clim');
load('global_stats/historical_tas_mean_1.mat');
tas_historical = T_glb_mean;
load('global_stats/historical_tas_mean_2.mat');
tas_historical = [tas_historical; T_glb_mean];
load('global_stats/historical_tas_mean_3.mat');
tas_historical = [tas_historical; T_glb_mean];
load('global_stats/historical_tas_mean_4.mat');
tas_historical = [tas_historical; T_glb_mean];

tas_historical = tas_historical(365*100+1:end);

load('global_stats/ssp126_tas_mean_1.mat');
tas_ssp126 = T_glb_mean;
load('global_stats/ssp126_tas_mean_2.mat');
tas_ssp126 = [tas_ssp126; T_glb_mean];

load('global_stats/ssp585_tas_mean_1.mat');
tas_ssp585 = T_glb_mean;
load('global_stats/ssp585_tas_mean_2.mat');
tas_ssp585 = [tas_ssp585; T_glb_mean];



%% set up training data, call ROM
T_glb = [tas_historical;tas_ssp585];
% ROM
rng(1);
disp('free running...');
coeff_cr_full = rom_glbT_lin_mean_var_pred(data_training,T_glb,T_glb,...
    t_training,t_pred);
% nudged
rng(1);
disp('nudged emulation...');
coeff_nu_full = rom_glbT_lin_mean_var_nudge(data_training,T_glb,T_glb,t_training,t_pred,tau);


%% output
disp('outputing coeffs...');
daystart = (startYear - 1950)*365 + 1;
dayend   = (endYear - 1950 + 1)*365;
disp([daystart,dayend]);
for k=1:(n_eig/50)
    istart = (k-1)*50+1;
    iend = k*50;
    coeff_cr = coeff_cr_full(daystart:dayend,istart:iend,:);
    coeff_nu = coeff_nu_full(daystart:dayend,istart:iend,:);
    filename = strcat('rom_output/coeff_nu_tau',num2str(tau,'%d'),'_',scenario,'_',num2str(k,'%02d'),'.mat');
    save(filename,'coeff_nu','year_training_start','year_training_end','tau');
end
disp('all done!');
