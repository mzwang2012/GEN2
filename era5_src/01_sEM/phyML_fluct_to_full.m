clear;
close all;

opt_clim_mean = 0; % 1 for including climatological mean, 0 for not including

startYear = 1979;
endYear = 2018;
skipstep = 1;
n_years = endYear - startYear + 1;
%n_days =  n_years * 365;

nsteps = 365*8;

folder = '/home/x-mwang8/data_proj_mth24/MW_nudging/ERA5/nudging_data_UVTQ_3hr/';
folder_output = '/home/x-mwang8/data_proj_mth24/MW_nudging/ERA5/nudging_data_UVTQ_3hr/';
file_clim = strcat('/home/x-mwang8/data_proj_mth24/MW_nudging/ERA5/PCA_UVTQ_3hr/',...
    'ERA5_Level71_Clim_Mean_Year_2007_2014_240x120_k4.nc');

load('clim_grid.mat');
[n_lon,n_lat] = size(lon_struct);

%% load clim mean
% read climatological mean and global standar deviation
U_mean = ncread(file_clim,'U_mean');
V_mean = ncread(file_clim,'V_mean');
T_mean = ncread(file_clim,'T_mean');
Q_mean = ncread(file_clim,'Q_mean');
%U_glb_std = ncread(file_clim,'U_glb_std');
%V_glb_std = ncread(file_clim,'V_glb_std');
%T_glb_std = ncread(file_clim,'T_glb_std');
%Q_glb_std = ncread(file_clim,'Q_glb_std');

%%
for k = 1:n_years
    currentYear = startYear + k - 1;
    disp(currentYear);
    currentDate = datetime(currentYear,1,1);

    tic;
    %file_input = strcat(folder,'ERA5F_Level71_Year',num2str(currentYear,'%d'),'_240x120_k4.nc');
    %file_input = strcat(folder,'sEM50F_Free_Level71_Year',num2str(currentYear,'%d'),'_240x120_k4.nc');
    file_input = strcat(folder,'sEM50F_Nudged_Tau06_Level71_Year',num2str(currentYear,'%d'),'_240x120_k4.nc');
    U = ncread(file_input,'U');
    V = ncread(file_input,'V');
    T = ncread(file_input,'T');
    Q = ncread(file_input,'Q');
    toc;
    % fix bug
    %[U,V,T,Q] = fixbug_level71(U,V,T,Q,currentYear);

    % subtract the mean field
    % 2D matrix S_mat will be multiplied by each slice of 3D Tmx
    U    = (U  + U_mean);
    V    = (V  + V_mean);
    T    = (T  + T_mean);
    Q    = (Q  + Q_mean);

    %% output as netcdf file
    %file_output = strcat(folder_output,'ERA5_Level71_Year',num2str(currentYear,'%d'),'_240x120_k4.nc');
    %file_output = strcat(folder_output,'sEM50_Free_Level71_Year',num2str(currentYear,'%d'),'_240x120_k4.nc');
    file_output = strcat(folder_output,'sEM50_Nudged_Tau60_Level71_Year',num2str(currentYear,'%d'),'_240x120_k4.nc');
    nccreate(file_output,'lat_struct','Dimensions',{"Nlon",n_lon,"Nlat",n_lat});
    ncwrite(file_output,'lat_struct',lat_struct);
    nccreate(file_output,'lon_struct','Dimensions',{"Nlon",n_lon,"Nlat",n_lat});
    ncwrite(file_output,'lon_struct',lon_struct);
    nccreate(file_output,'U','Dimensions',{"Nlon",n_lon,"Nlat",n_lat,"time",nsteps});
    ncwrite(file_output,'U',U);
    nccreate(file_output,'V','Dimensions',{"Nlon",n_lon,"Nlat",n_lat,"time",nsteps});
    ncwrite(file_output,'V',V);
    nccreate(file_output,'T','Dimensions',{"Nlon",n_lon,"Nlat",n_lat,"time",nsteps});
    ncwrite(file_output,'T',T);
    nccreate(file_output,'Q','Dimensions',{"Nlon",n_lon,"Nlat",n_lat,"time",nsteps});
    ncwrite(file_output,'Q',Q);
end
