clear;
close all;

%%%%%%%%%%%%%%%%
% circshift the longitude and compute climatological mean
%%%%%%%%%%%%%%%%

%% Initialization
flag = 1;   % 0 for computing climatological mean
            % 1 for computing global averaged variance

% path to CMIP6 data
folder = '/net/fs06/d3/CMIP6/CNRM-CM6-1-HR/';
folder_output = 'pca_global/';
scenario = 'ssp585';
variable = 'sfcWindmaxUV';

startYear = 1950;
endYear = 2100;
n_years = endYear - startYear + 1;
nsteps = 365;

% load coordinates
load('../preprocess_raw_data/project_grid.mat');
n_lon = length(lon);
n_lat = length(lat);

% circshift lon
lon = [lon(n_lon/2+1:n_lon) - 360; lon(1:n_lon/2)];
save('clim_grid.mat','lon','lat');

% create netcdf file
file_output = strcat(folder_output,'CNRM_SSP5_Level71_Clim_Mean_Year_',num2str(startYear,'%d'),...
    '_',num2str(endYear,'%d'),'_240x120_k4.nc');
if(~isfile(file_output))
    nccreate(file_output,"scenario","Format","netcdf4","DataType","string");
    ncwrite(file_output,"scenario",scenario);
    nccreate(file_output,"U_mean",'Dimension',{"Nlon",n_lon,"Nlat",n_lat,"time",nsteps})
    nccreate(file_output,"V_mean",'Dimension',{"Nlon",n_lon,"Nlat",n_lat,"time",nsteps})
    nccreate(file_output,"T_mean",'Dimension',{"Nlon",n_lon,"Nlat",n_lat,"time",nsteps})
    nccreate(file_output,"Q_mean",'Dimension',{"Nlon",n_lon,"Nlat",n_lat,"time",nsteps})
    nccreate(file_output,"U_glb_std");
    nccreate(file_output,"V_glb_std");
    nccreate(file_output,"T_glb_std");
    nccreate(file_output,"Q_glb_std");
end

if(flag == 0)
    %% compute climatological mean
    U_mean = zeros(n_lon,n_lat,nsteps);
    V_mean = zeros(n_lon,n_lat,nsteps);
    T_mean = zeros(n_lon,n_lat,nsteps);
    Q_mean = zeros(n_lon,n_lat,nsteps);
    for k = 1:n_years
        currentYear = startYear + k - 1;
        disp(currentYear);
        % read data from CMIP6, returns U(n_lon,n_lat,365)
        [U,V] = cmip6_read_proj_UV(folder,scenario,'sfcWindmaxUV',currentYear,n_lon,n_lat);
        T = cmip6_read_proj_T(folder,scenario,'tas3hrmax',currentYear,n_lon,n_lat);
        Q = cmip6_read_proj_Q(folder,scenario,'huss',currentYear,n_lon,n_lat);

        % circshift
        U = circshift(U,n_lon/2,1);
        V = circshift(V,n_lon/2,1);
        T = circshift(T,n_lon/2,1);
        Q = circshift(Q,n_lon/2,1);

        U_mean = U_mean + U;
        V_mean = V_mean + V;
        T_mean = T_mean + T;
        Q_mean = Q_mean + Q;

        clear U;
        clear T;
        clear V;
        clear Q;
    end
    U_mean = U_mean / n_years;
    V_mean = V_mean / n_years;
    T_mean = T_mean / n_years;
    Q_mean = Q_mean / n_years;
    
    ncwrite(file_output,'U_mean',U_mean);
    ncwrite(file_output,'V_mean',V_mean);
    ncwrite(file_output,'T_mean',T_mean);
    ncwrite(file_output,'Q_mean',Q_mean);

elseif(flag == 1)
    %% compute globa averaged variance
    % degree to radian
    theta = 90 - lat;
    theta_rad = theta / 180 * pi;
    phi_rad = lon / 180 *pi;
    Mat_sin = reshape(sin(theta_rad),[1,n_lat]);
    % initialization
    U2_mean = zeros(n_lon,n_lat,nsteps);
    V2_mean = zeros(n_lon,n_lat,nsteps);
    T2_mean = zeros(n_lon,n_lat,nsteps);
    Q2_mean = zeros(n_lon,n_lat,nsteps);

    U_mean = ncread(file_output,'U_mean');
    V_mean = ncread(file_output,'V_mean');
    T_mean = ncread(file_output,'T_mean');
    Q_mean = ncread(file_output,'Q_mean');
    
    % Read each snapshot, subtract the climatological mean
    for k = 1:n_years
        currentYear = startYear + k - 1;
        disp(currentYear);
        % read data from CMIP6, returns U(n_lon,n_lat,365)
        [U,V] = cmip6_read_proj_UV(folder,scenario,'sfcWindmaxUV',currentYear,n_lon,n_lat);
        T = cmip6_read_proj_T(folder,scenario,'tas3hrmax',currentYear,n_lon,n_lat);
        Q = cmip6_read_proj_Q(folder,scenario,'huss',currentYear,n_lon,n_lat);

        % circshift
        U = circshift(U,n_lon/2,1);
        V = circshift(V,n_lon/2,1);
        T = circshift(T,n_lon/2,1);
        Q = circshift(Q,n_lon/2,1);

        U = U - U_mean;
        U2_mean = U2_mean + U.^2;
        V = V - V_mean;
        V2_mean = V2_mean + V.^2;
        T = T - T_mean;
        T2_mean = T2_mean + T.^2;
        Q = Q - Q_mean;
        Q2_mean = Q2_mean + Q.^2;
        clear U;
        clear T;
        clear V;
        clear Q;
    end

    U2_mean = U2_mean / n_years;
    V2_mean = V2_mean / n_years;
    T2_mean = T2_mean / n_years;
    Q2_mean = Q2_mean / n_years;

    U2_mean = mean(U2_mean,3);
    V2_mean = mean(V2_mean,3);
    T2_mean = mean(T2_mean,3);
    Q2_mean = mean(Q2_mean,3);

    %% global mean: 2D integration \int 
    U2_mean_lat = trapz(phi_rad,U2_mean,1);
    U_glb_var = trapz(theta_rad,U2_mean_lat.*Mat_sin,2) / (-4*pi);
    U_glb_std = sqrt(U_glb_var);
    V2_mean_lat = trapz(phi_rad,V2_mean,1);
    V_glb_var = trapz(theta_rad,V2_mean_lat.*Mat_sin,2) / (-4*pi);
    V_glb_std = sqrt(V_glb_var);
    T2_mean_lat = trapz(phi_rad,T2_mean,1);
    T_glb_var = trapz(theta_rad,T2_mean_lat.*Mat_sin,2) / (-4*pi);
    T_glb_std = sqrt(T_glb_var);
    Q2_mean_lat = trapz(phi_rad,Q2_mean,1);
    Q_glb_var = trapz(theta_rad,Q2_mean_lat.*Mat_sin,2) / (-4*pi);
    Q_glb_std = sqrt(Q_glb_var);
    disp([U_glb_std,V_glb_std,T_glb_std,Q_glb_std]);
    ncwrite(file_output,'U_glb_std',U_glb_std);
    ncwrite(file_output,'V_glb_std',V_glb_std);
    ncwrite(file_output,'T_glb_std',T_glb_std);
    ncwrite(file_output,'Q_glb_std',Q_glb_std);
end
