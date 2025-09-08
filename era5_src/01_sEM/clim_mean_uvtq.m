clear;
close all;

%% Initialization
flag = 1;   % 0 for computing climatological mean
            % 1 for computing global averaged variance

folder = '/home/x-mwang8/data_proj_mth24/MW_nudging/ERA5/ERA5_Struct_Level71/';
folder_output = '/home/x-mwang8/data_proj_mth24/MW_nudging/ERA5/PCA_UVTQ_3hr/79_18/'

startYear = 1979;
endYear = 2018;
skipstep = 1;
n_years = endYear - startYear + 1;
%n_days =  n_years * 365;

nsteps = 365*8;

% load coordinates
load('clim_grid.mat');
[n_lon,n_lat] = size(lon_struct);

file_output = strcat(folder_output,'ERA5_Level71_Clim_Mean_Year_',num2str(startYear,'%d'),...
    '_',num2str(endYear,'%d'),'_240x120_k4.nc');
if(~isfile(file_output))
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
    U_mean = zeros(n_lon,n_lat,365*8);
    V_mean = zeros(n_lon,n_lat,365*8);
    T_mean = zeros(n_lon,n_lat,365*8);
    Q_mean = zeros(n_lon,n_lat,365*8);    
    for k = 1:n_years
        currentYear = startYear + k - 1;
        disp(currentYear);
        % read data from CMIP6, returns Tmx(n_lon,n_lat,365)
        file_input = strcat(folder,'ERA5_Level71_Year',num2str(currentYear,'%d'),'_240x120_k4.nc');
        U = ncread(file_input,'U');
        V = ncread(file_input,'V');
        T = ncread(file_input,'T');
        Q = ncread(file_input,'Q');
        % fix bug
        [U,V,T,Q] = fixbug_level71(U,V,T,Q,currentYear);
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
    theta = 90 - lat_struct(1,:);
    theta_rad = theta / 180 * pi;
    phi_rad = lon_struct(:,1) / 180 *pi;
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
        % read data from CMIP6, returns Tmx(n_lon,n_lat,365)
        file_input = strcat(folder,'ERA5_Level71_Year',num2str(currentYear,'%d'),'_240x120_k4.nc');
        U = ncread(file_input,'U');
        V = ncread(file_input,'V');
        T = ncread(file_input,'T');
        Q = ncread(file_input,'Q');
        % fix bug
        [U,V,T,Q] = fixbug_level71(U,V,T,Q,currentYear);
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
