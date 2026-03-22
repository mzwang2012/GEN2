% Project CNRM data onto 240x120 grids
% Since CNRM-CM6-1-HR model uses 720x360 grids, we simply sub-sample every 3 grid points

%% Initialization
clear;
close all;

for opt = 4; % 1 for 3hour tasmax; 2 for Q; 3 for U and V; 4 for tasmax

switch opt
    case 1
        variable = 'tas3hrmax';
    case 2
        variable = 'huss';
    case 3
        variable = 'sfcWindmaxUV';
    case 4
        variable = 'tasmax';
end

% path to CMIP6 data
folder = '/net/fs06/d3/CMIP6/CNRM-CM6-1-HR/';
scenario = 'ssp126';

startYear = 2015;
endYear = 2100;
n_years = endYear - startYear + 1;
%n_days =  n_years * 365;

% load coordinates
filename = strcat(folder,'historical/huss/hussmax_day_CNRM-CM6-1-HR_historical_1950.nc');
disp(filename);
lat_full = ncread(filename,'lat');
lon_full = ncread(filename,'lon');
n_lon_full = length(lon_full);
n_lat_full = length(lat_full);

lat = lat_full(1:3:end);
lon = lon_full(1:3:end);
n_lon = length(lon);
n_lat = length(lat);

%save('project_grid.mat','lat','lon');

folder_output = strcat(folder,scenario,'/',variable,'/240x120/');

if ~exist(folder_output, 'dir')
    % If the folder does not exist, create it
    mkdir(folder_output);
    disp(['Folder created: ', folder_output]);
else
    disp(['Folder already exists: ', folder_output]);
end

switch opt
    case 1
        for k = 1:n_years
            currentYear = startYear + k - 1;
            disp(currentYear);
            % read data from CMIP6, returns data(n_lon,n_lat,365)
            tas_full = cmip6_read_tas3hrmax(folder,scenario,variable,currentYear,n_lon_full,n_lat_full);
            tas = tas_full(1:3:end,1:3:end,:);
            outfilename = strcat(folder_output,...
                'tas3hrmax_day_240x120_',scenario,'_',num2str(currentYear),'.nc');
            nccreate(outfilename,'tasmax','Dimensions',{'lon',n_lon,'lat',n_lat,'time',365},'DataType','single');
            ncwrite(outfilename,'tasmax',single(tas));
            nccreate(outfilename,'lon','Dimensions',{'lon',n_lon},'DataType','single');
            ncwrite(outfilename,'lon',single(lon));
            nccreate(outfilename,'lat','Dimensions',{'lat',n_lat},'DataType','single');
            ncwrite(outfilename,'lat',single(lat));
        end
    case 2
        for k = 1:n_years
            currentYear = startYear + k - 1;
            disp(currentYear);
            % read data from CMIP6, returns data(n_lon,n_lat,365)
            huss_full = cmip6_read_huss(folder,scenario,variable,currentYear,n_lon_full,n_lat_full);
            huss = huss_full(1:3:end,1:3:end,:);
            outfilename = strcat(folder_output,...
                'hussmax_day_240x120_',scenario,'_',num2str(currentYear),'.nc');
            nccreate(outfilename,'hussmax','Dimensions',{'lon',n_lon,'lat',n_lat,'time',365},'DataType','single');
            ncwrite(outfilename,'hussmax',single(huss));
            nccreate(outfilename,'lon','Dimensions',{'lon',n_lon},'DataType','single');
            ncwrite(outfilename,'lon',single(lon));
            nccreate(outfilename,'lat','Dimensions',{'lat',n_lat},'DataType','single');
            ncwrite(outfilename,'lat',single(lat));
        end
    case 3
        for k = 1:n_years
            currentYear = startYear + k - 1;
            disp(currentYear);
            % read data from CMIP6, returns data(n_lon,n_lat,365)
            [u_full,v_full] = cmip6_read_maxuv(folder,scenario,variable,currentYear,n_lon_full,n_lat_full);
            u = u_full(1:3:end,1:3:end,:);
            v = v_full(1:3:end,1:3:end,:);
            outfilename = strcat(folder_output,...
                'sfcWindmaxUV_day_240x120_',scenario,'_',num2str(currentYear),'.nc');
            nccreate(outfilename,'sfcWindmaxU','Dimensions',{'lon',n_lon,'lat',n_lat,'time',365},'DataType','single');
            ncwrite(outfilename,'sfcWindmaxU',single(u));
            nccreate(outfilename,'sfcWindmaxV','Dimensions',{'lon',n_lon,'lat',n_lat,'time',365},'DataType','single');
            ncwrite(outfilename,'sfcWindmaxV',single(v));
            nccreate(outfilename,'lon','Dimensions',{'lon',n_lon},'DataType','single');
            ncwrite(outfilename,'lon',single(lon));
            nccreate(outfilename,'lat','Dimensions',{'lat',n_lat},'DataType','single');
            ncwrite(outfilename,'lat',single(lat));
        end
    case 4
        for k = 1:n_years
            currentYear = startYear + k - 1;
            disp(currentYear);
            % read data from CMIP6, returns data(n_lon,n_lat,365)
            tas_full = cnrm_read_Tmx(folder,scenario,variable,currentYear,n_lon_full,n_lat_full);
            tas = tas_full(1:3:end,1:3:end,:);
            outfilename = strcat(folder_output,...
                'tasmax_day_240x120_',scenario,'_',num2str(currentYear),'.nc');
            nccreate(outfilename,'tasmax','Dimensions',{'lon',n_lon,'lat',n_lat,'time',365},'DataType','single');
            ncwrite(outfilename,'tasmax',single(tas));
            nccreate(outfilename,'lon','Dimensions',{'lon',n_lon},'DataType','single');
            ncwrite(outfilename,'lon',single(lon));
            nccreate(outfilename,'lat','Dimensions',{'lat',n_lat},'DataType','single');
            ncwrite(outfilename,'lat',single(lat));
        end
end
end