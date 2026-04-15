%% small script to extract the grid information from the netCDF file

clear;
close all; 

folder_raw = '/net/fs06/d3/CMIP6/MPI-ESM1-2-LR/r1i1p1f1/historical/huss/250_km/day/';
filename = 'hussmax_day_MPI-ESM1-2-LR_historical_r1i1p1f1_gn_1950.nc';
folder_output = '../../data_temp/';

lon = ncread(strcat(folder_raw, filename), 'lon');
lat = ncread(strcat(folder_raw, filename), 'lat');
save(strcat(folder_output,'clim_grid.mat'),'lon','lat');