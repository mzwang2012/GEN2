clear;
close all;

folder = '/anvil/projects/x-mth240010/MW_nudging/ERA5/';

n_modes = 500;
epoch = 200;
tau = 6;

year_start = 1979;
year_end = 2018;
n_year_training = 8;
nsteps = 365*8;

load('clim_grid.mat');
lat = lat_struct(1,:)';
lon = lon_struct(:,1);

i = 227;
j = 13;

data_rd = zeros(n_year_training*nsteps,4);
data_cr = zeros(n_year_training*nsteps,4);
data_nu = zeros(n_year_training*nsteps,4);
data_Rnu = zeros(n_year_training*nsteps,4);
data_ml = zeros(n_year_training*nsteps,4);
%%

for year_read = year_start:year_end
    disp(year_read);
    istart = (year_read - year_start)*nsteps + 1;
    iend   = (year_read - year_start + 1)*nsteps;
    disp('rd');
    file_rd = strcat(folder,'nudging_data_UVTQ_3hr/train_79_18/ERA5F_Level71_Year',...
        num2str(year_read,'%d'),'_240x120_k4.nc');
    tmp = ncread(file_rd,'U',[i,j,1],[1,1,nsteps]);
    data_rd(istart:iend,1) = reshape(tmp,[nsteps,1]);
    tmp = ncread(file_rd,'V',[i,j,1],[1,1,nsteps]);
    data_rd(istart:iend,2) = reshape(tmp,[nsteps,1]);
    tmp = ncread(file_rd,'T',[i,j,1],[1,1,nsteps]);
    data_rd(istart:iend,3) = reshape(tmp,[nsteps,1]);
    tmp = ncread(file_rd,'Q',[i,j,1],[1,1,nsteps]);
    data_rd(istart:iend,4) = reshape(tmp,[nsteps,1]);
    
    %%
    disp('cr');
    file_cr = strcat(folder,'nudging_data_UVTQ_3hr/train_79_18_lag040/',...
        'sEM',num2str(n_modes,'%d'),'F_Free_Level71_Year',...
        num2str(year_read,'%d'),'_240x120_k4.nc');
    tmp = ncread(file_cr,'U',[i,j,1],[1,1,nsteps]);
    data_cr(istart:iend,1) = reshape(tmp,[nsteps,1]);
    tmp = ncread(file_cr,'V',[i,j,1],[1,1,nsteps]);
    data_cr(istart:iend,2) = reshape(tmp,[nsteps,1]);
    tmp = ncread(file_cr,'T',[i,j,1],[1,1,nsteps]);
    data_cr(istart:iend,3) = reshape(tmp,[nsteps,1]);
    tmp = ncread(file_cr,'Q',[i,j,1],[1,1,nsteps]);
    data_cr(istart:iend,4) = reshape(tmp,[nsteps,1]);

    %%
    disp('nu');
    file_nu = strcat(folder,'nudging_data_UVTQ_3hr/train_79_18_lag040/',...
        'sEM',num2str(n_modes,'%d'),'F_Nudged_Tau',num2str(tau,'%02d'),'_Level71_Year',...
        num2str(year_read,'%d'),'_240x120_k4.nc');
    tmp = ncread(file_nu,'U',[i,j,1],[1,1,nsteps]);
    data_nu(istart:iend,1) = reshape(tmp,[nsteps,1]);
    tmp = ncread(file_nu,'V',[i,j,1],[1,1,nsteps]);
    data_nu(istart:iend,2) = reshape(tmp,[nsteps,1]);
    tmp = ncread(file_nu,'T',[i,j,1],[1,1,nsteps]);
    data_nu(istart:iend,3) = reshape(tmp,[nsteps,1]);
    tmp = ncread(file_nu,'Q',[i,j,1],[1,1,nsteps]);
    data_nu(istart:iend,4) = reshape(tmp,[nsteps,1]);
    
    %%
    disp('Rnu');
    file_Rnu = strcat(folder,'DM_Results/train_79_18_lag040/sEM',num2str(n_modes,'%d'),'F_Rnudged_Tau',num2str(tau,'%02d'),'_Struct/',...
        'sEM',num2str(n_modes,'%d'),'F_Rnudged_Tau',num2str(tau,'%02d'),'_Level71_Year',...
        num2str(year_read,'%d'),'_240x120_k4.nc');
    disp(file_Rnu);
    tmp = ncread(file_Rnu,'U',[i,j,1],[1,1,nsteps]);
    data_Rnu(istart:iend,1) = reshape(tmp,[nsteps,1]);
    tmp = ncread(file_Rnu,'V',[i,j,1],[1,1,nsteps]);
    data_Rnu(istart:iend,2) = reshape(tmp,[nsteps,1]);
    tmp = ncread(file_Rnu,'T',[i,j,1],[1,1,nsteps]);
    data_Rnu(istart:iend,3) = reshape(tmp,[nsteps,1]);
    tmp = ncread(file_Rnu,'Q',[i,j,1],[1,1,nsteps]);
    data_Rnu(istart:iend,4) = reshape(tmp,[nsteps,1]);

    %%
    disp('dm');
    %file_ml = strcat(folder,'ML_Results/sEM',num2str(n_modes,'%d'),'F_Rnudged_Tau',num2str(tau,'%d'),'ML_Struct/',...
    %    'sEM',num2str(n_modes,'%d'),'F_Rnudged_Tau',num2str(tau,'%d'),'ML_Level71_Year',...
    %    num2str(year_read,'%d'),'_240x120',...
    %    '_k4_BBNet55_epochs',num2str(epoch,'%d'),'.nc');
    file_ml = strcat(folder,'DM_Results/train_79_18_lag040/sEM',num2str(n_modes,'%d'),'F_FreeML_Struct/',...
        'sEM',num2str(n_modes,'%d'),'F_FreeML_Level71_Year',...
        num2str(year_read,'%d'),'_240x120',...
        '_k4_DM_epochs',num2str(epoch,'%d'),'_Train_Tau',num2str(tau,'%02d'),'.nc');
    tmp = ncread(file_ml,'U',[i,j,1],[1,1,nsteps]);
    data_ml(istart:iend,1) = reshape(tmp,[nsteps,1]);
    tmp = ncread(file_ml,'V',[i,j,1],[1,1,nsteps]);
    data_ml(istart:iend,2) = reshape(tmp,[nsteps,1]);
    tmp = ncread(file_ml,'T',[i,j,1],[1,1,nsteps]);
    data_ml(istart:iend,3) = reshape(tmp,[nsteps,1]);
    tmp = ncread(file_ml,'Q',[i,j,1],[1,1,nsteps]);
    data_ml(istart:iend,4) = reshape(tmp,[nsteps,1]);
end
save(strcat('local_time_series_i',num2str(i,'%d'),'_j',num2str(j,'%d'),'.mat'),...
     'data_cr','data_nu','data_Rnu','data_rd','data_ml','year_start','year_end');
%% plot
%figure;
%plot(data_rd,'b','linewidth',1.2);
%hold on;
%plot(data_cr,'k','linewidth',1.2);
%plot(data_ml,'g','linewidth',1.2);
