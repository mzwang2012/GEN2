clear;
close all;

opt_clim_mean = 0; % 1 for including climatological mean, 0 for not including
variable = 'UVTQF';

startYear = 2015;
endYear = 2100;
scenario = 'ssp370';
skipstep = 1;
n_years = endYear - startYear + 1;
%n_days =  n_years * 365;

nsteps = 365;

folder = '/net/fs06/d3/CMIP6/CNRM-CM6-1-HR/';

folder_output = '/net/fs06/d3/mzwang/Physical_Space_ML/CMIP6_CNRM/nudging_data_UVTQ/';
% load coordinates
folder_clim = 'pca_global/';
file_clim = strcat(folder_clim,'CNRM_SSP585_Level71_Clim_Mean_Year_1950_2100_240x120_k4.nc');
load('clim_grid.mat');
n_lon = length(lon);
n_lat = length(lat);

%% load clim mean
% read climatological mean and global standar deviation
U_mean = ncread(file_clim,'U_mean');
V_mean = ncread(file_clim,'V_mean');
T_mean = ncread(file_clim,'T_mean');
Q_mean = ncread(file_clim,'Q_mean');
U_glb_std = ncread(file_clim,'U_glb_std');
V_glb_std = ncread(file_clim,'V_glb_std');
T_glb_std = ncread(file_clim,'T_glb_std');
Q_glb_std = ncread(file_clim,'Q_glb_std');

[lat_struct,lon_struct] = meshgrid(lat,lon);
%%
for k = 1:n_years
    currentYear = startYear + k - 1;
    disp(currentYear);
    currentDate = datetime(currentYear,1,1);

    tic;
    % read data from CMIP6, returns U(n_lon,n_lat,365)
    [U,V] = cmip6_read_proj_UV(folder,scenario,'sfcWindmaxUV',currentYear,n_lon,n_lat);
    T = cmip6_read_proj_T(folder,scenario,'tas3hrmax',currentYear,n_lon,n_lat);
    Q = cmip6_read_proj_Q(folder,scenario,'huss',currentYear,n_lon,n_lat);
    toc;

    % circshift
    U = circshift(U,n_lon/2,1);
    V = circshift(V,n_lon/2,1);
    T = circshift(T,n_lon/2,1);
    Q = circshift(Q,n_lon/2,1);
    toc;

    % subtract the mean field
    % 2D matrix S_mat will be multiplied by each slice of 3D Tmx
    U    = U  - U_mean;
    V    = V  - V_mean;
    T    = T  - T_mean;
    Q    = Q  - Q_mean;

    %% output as netcdf file
    file_output = strcat(folder_output,upper(scenario),'F_Ref_Level71_Year',num2str(currentYear,'%d'),'_240x120_k4.nc');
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
