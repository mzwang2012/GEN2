clear;
close all;

% Mode flag
% 0: compute climatological mean
% 1: compute global averaged standard deviation (uses previously saved means)
flag = 1;
% set flag = 0 first, then set to 1 to compute global averaged standard deviation

%% User-specified parameters
run('input_params.m');

% Derived values
n_ens = mem_end - mem_start + 1;
n_years = endYear - startYear + 1;
%n_days =  n_years * 365;

% load coordinates
load(grid_file);
n_lon = length(lon);
n_lat = length(lat);
param.n_lon = n_lon;
param.n_lat = n_lat;

% Ensure output directory exists and build output file path
if(~exist(folder_clim,'dir'))
    mkdir(folder_clim);
end

if(~isfile(file_clim_mean))
    nccreate(file_clim_mean,"U_mean",'Dimension',{"Nlon",n_lon,"Nlat",n_lat,"time",nsteps})
    nccreate(file_clim_mean,"V_mean",'Dimension',{"Nlon",n_lon,"Nlat",n_lat,"time",nsteps})
    nccreate(file_clim_mean,"T_mean",'Dimension',{"Nlon",n_lon,"Nlat",n_lat,"time",nsteps})
    nccreate(file_clim_mean,"Q_mean",'Dimension',{"Nlon",n_lon,"Nlat",n_lat,"time",nsteps})
    nccreate(file_clim_mean,"U_glb_std");
    nccreate(file_clim_mean,"V_glb_std");
    nccreate(file_clim_mean,"T_glb_std");
    nccreate(file_clim_mean,"Q_glb_std");
end

if(flag == 0)
    %% compute climatological mean
    U_mean = zeros(n_lon,n_lat,nsteps);
    V_mean = zeros(n_lon,n_lat,nsteps);
    T_mean = zeros(n_lon,n_lat,nsteps);
    Q_mean = zeros(n_lon,n_lat,nsteps);
    for l = mem_start:mem_end
    for k = 1:n_years
        currentYear = startYear + k - 1;
        disp(currentYear);
        % read data from CMIP6, returns Tmx(n_lon,n_lat,365)
        if(currentYear <= historical_end_year)
            param.scenario = 'historical';
        else
            param.scenario = scenario;
        end
        param.member = strcat('r',num2str(l,'%d'),'i1p1f1');
        U = loaddata_MPI_wrapper(currentYear,'U',param);
        V = loaddata_MPI_wrapper(currentYear,'V',param);
        T = loaddata_MPI_wrapper(currentYear,'T',param);
        Q = loaddata_MPI_wrapper(currentYear,'Q',param);
 
        U_mean = U_mean + U;
        V_mean = V_mean + V;
        T_mean = T_mean + T;
        Q_mean = Q_mean + Q;
        clear U;
        clear T;
        clear V;
        clear Q;
    end
    end
    U_mean = U_mean / n_years / n_ens;
    V_mean = V_mean / n_years / n_ens;
    T_mean = T_mean / n_years / n_ens;
    Q_mean = Q_mean / n_years / n_ens;
    
    ncwrite(file_clim_mean,'U_mean',U_mean);
    ncwrite(file_clim_mean,'V_mean',V_mean);
    ncwrite(file_clim_mean,'T_mean',T_mean);
    ncwrite(file_clim_mean,'Q_mean',Q_mean);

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

    U_mean = ncread(file_clim_mean,'U_mean');
    V_mean = ncread(file_clim_mean,'V_mean');
    T_mean = ncread(file_clim_mean,'T_mean');
    Q_mean = ncread(file_clim_mean,'Q_mean');
    
    % Read each snapshot, subtract the climatological mean
    for l = mem_start:mem_end
    for k = 1:n_years
        currentYear = startYear + k - 1;
        disp(currentYear);
        % read data from CMIP6, returns Tmx(n_lon,n_lat,365)
        if(currentYear <= historical_end_year)
            param.scenario = 'historical';
        else
            param.scenario = scenario;
        end
        param.member = strcat('r',num2str(l,'%d'),'i1p1f1');
        U = loaddata_MPI_wrapper(currentYear,'U',param);
        V = loaddata_MPI_wrapper(currentYear,'V',param);
        T = loaddata_MPI_wrapper(currentYear,'T',param);
        Q = loaddata_MPI_wrapper(currentYear,'Q',param);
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
    end

    U2_mean = U2_mean / n_years / n_ens;
    V2_mean = V2_mean / n_years / n_ens;
    T2_mean = T2_mean / n_years / n_ens;
    Q2_mean = Q2_mean / n_years / n_ens;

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
    ncwrite(file_clim_mean,'U_glb_std',U_glb_std);
    ncwrite(file_clim_mean,'V_glb_std',V_glb_std);
    ncwrite(file_clim_mean,'T_glb_std',T_glb_std);
    ncwrite(file_clim_mean,'Q_glb_std',Q_glb_std);
end
