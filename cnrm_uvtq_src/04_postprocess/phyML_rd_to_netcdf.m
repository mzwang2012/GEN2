clear;
close all;

% get the name of the currently running script
currentFile = mfilename;
fileIdx = str2num(currentFile(end-2:end));
disp(fileIdx);

mem = fileIdx;
l = mem;

scenario = 'SSP585';
startYear = 1950;
endYear = 2100;
skipstep = 1;
n_years = endYear - startYear + 1;

nsteps = 365;

opt = 'rd'; % choose cr, nu, or rd

write_prim = false; % true for writing primitive variable
write_fluc = true; % true for writing fluctuations
if(~write_prim && ~write_fluc)
    disp('ARE YOU SURE????????');
end

folder_output = strcat('/net/fs06/d3/mzwang/MPI_uvtq/nudging_data_UVTQ/',scenario,'/');

filehead_p = strcat(scenario,'_Ref_');
filehead_f = strcat(scenario,'F_Ref_');

% load mode shapes & clim mean
file_clim = strcat('pca_global_ens01/MPI_Level71_Clim_Mean_Year_1950_2100_240x120_k4.nc');
if(write_fluc)
    U_mean = ncread(file_clim,'U_mean');
    V_mean = ncread(file_clim,'V_mean');
    T_mean = ncread(file_clim,'T_mean');
    Q_mean = ncread(file_clim,'Q_mean');
end

% Note: the mode shapes have been adjusted to be consistent with the
% clim_grid.mat

load('clim_grid.mat');
n_lon = length(lon);
n_lat = length(lat);

[lat_struct,lon_struct] = meshgrid(lat,lon);
%%
disp('BANG!!!');
year_start = 1950;
for currentYear = startYear:endYear
    disp(currentYear);

    U = zeros(n_lon,n_lat,nsteps);
    V = zeros(n_lon,n_lat,nsteps);
    T = zeros(n_lon,n_lat,nsteps);
    Q = zeros(n_lon,n_lat,nsteps);
    % load data from netcdf file
    param.n_lon = n_lon;
    param.n_lat = n_lat;
    if(currentYear <= 2014)
        param.scenario = 'historical';
    else
        param.scenario = lower(scenario);
    end
    param.member = strcat('r',num2str(mem,'%d'),'i1p1f1');
    U = loaddata_sEM('rd','','',currentYear,'U',param);
    V = loaddata_sEM('rd','','',currentYear,'V',param);
    T = loaddata_sEM('rd','','',currentYear,'T',param);
    Q = loaddata_sEM('rd','','',currentYear,'Q',param);

    %% output fluctuations as netcdf file
    if(write_fluc)
        U = U - U_mean;
        V = V - V_mean;
        T = T - T_mean;
        Q = Q - Q_mean;
        file_output = strcat(folder_output,filehead_f,'Level71_Year',num2str(currentYear,'%d'),'_240x120_k4_r',num2str(mem,'%02d'),'.nc');
        nccreate(file_output,'lat_struct','Dimensions',{"Nlon",n_lon,"Nlat",n_lat},'format','netcdf4');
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

    %% output primitive variable as netcdf file
    if(write_prim)
        % Recover the primitive variable
        U = U + U_mean;
        V = V + V_mean;
        T = T + T_mean;
        Q = Q + Q_mean;
        file_output = strcat(folder_output,filehead_p,'Level71_Year',num2str(currentYear,'%d'),'_240x120_k4.nc');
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
end

%
