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
    nccreate(file_clim_mean,"R_mean",'Dimension',{"Nlon",n_lon,"Nlat",n_lat,"time",nsteps});
end

if(flag == 0)
    %% compute climatological mean
    R_mean = zeros(n_lon,n_lat,nsteps);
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
        R = loaddata_MPI_wrapper(currentYear,'R',param);
        R_mean = R_mean + R;
        clear R;
    end
    end
    R_mean = R_mean / n_years / n_ens;
    
    ncwrite(file_clim_mean,'R_mean',R_mean);

elseif(flag == 1)
    %% compute globa averaged variance
    % degree to radian
    theta = 90 - lat;
    theta_rad = theta / 180 * pi;
    phi_rad = lon / 180 *pi;
    
    Mat_sin = reshape(sin(theta_rad),[1,n_lat]);
    % initialization
    R2_mean = zeros(n_lon,n_lat,nsteps);

    R_mean = ncread(file_clim_mean,'R_mean');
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
        R = loaddata_MPI_wrapper(currentYear,'R',param);
        R = R - R_mean;
        R2_mean = R2_mean + R.^2;
        clear R;
    end
    end

    R2_mean = R2_mean / n_years / n_ens;

    R2_mean = mean(R2_mean,3);

    %% global mean: 2D integration \int 
    R2_mean_lat = trapz(phi_rad,R2_mean,1);
    R_glb_var = trapz(theta_rad,R2_mean_lat.*Mat_sin,2) / (-4*pi);
    R_glb_std = sqrt(R_glb_var);
    disp([R_glb_std]);
    nccreate(file_clim_mean,"R_glb_std");
    ncwrite(file_clim_mean,'R_glb_std',R_glb_std);
end
