clear;
close all;

%folder_raw = '/net/fs09/d0/lutjens/raw/CMIP6/MPI-ESM1-2-LR/r1i1p1f1/historical/tasmax/250_km/day/';
folder_raw = '/net/fs06/d3/lutjens/bc3/data/raw/CMIP6/MPI-ESM1-2-LR/';
folder_output = '../../data/';
n_ens = 50;

scenario = 'ssp585';  % ssp119, 126, 245, 370, 585
variable = 'tas';

if(strcmp(scenario,'historical'))
    startYear = 1950;
    endYear = 2014;
elseif(strcmp(scenario(1:3),'ssp'))
    startYear = 2015;
    endYear = 2100;
else
    error('Scenario not supported');
end

skipDay = 1;
n_years = endYear - startYear + 1;

% load coordinates
load(strcat(folder_output,'clim_grid.mat'));
n_lat = length(lat);
n_lon = length(lon);
%% degree to radian
theta = 90 - lat;
theta_rad = theta / 180 * pi;
phi_rad = lon / 180 *pi;
Mat_sin = reshape(sin(theta_rad),[1,n_lat]);

%% compute global mean
T_glb_mean = zeros(n_years*365,n_ens);
for l = 1:n_ens
    member = strcat('r',num2str(l,'%d'),'i1p1f1');
    disp(member);
    istart = 0;
    iend = 0;
    T_glb_mean_tmp = zeros(n_years*365,1);
    for k = 1:n_years
        istart = iend + 1;
        iend = iend + 365;
        currentYear = startYear + k - 1;
        disp(currentYear);
        % read data from CMIP6, returns Tmx(n_lon,n_lat,365)
        if(l==8 && currentYear==1989)
            %% WARNING!!!! Address a bug in the data
            folder_tmp = '/net/fs06/d3/mzwang/bc3/data/raw/CMIP6/MPI-ESM1-2-LR/';
            disp(folder_tmp);
            Tmx = MPI_LR_read_mon_tas(folder_tmp,member,scenario,variable,currentYear,n_lon,n_lat);
        else
            Tmx = MPI_LR_read_mon_tas(folder_raw,member,scenario,variable,currentYear,n_lon,n_lat);
        end
    
        %% global mean: 2D integration \int 
        Tmx_lat = trapz(phi_rad,Tmx,1);
        Tmx_mean = trapz(theta_rad,Tmx_lat.*Mat_sin,2) / (-4*pi);
        disp(Tmx_mean(1));
        Tmx_mean = squeeze(Tmx_mean);
        % Transform monthly mean [12,1] vector to [365,1] vector, with constant in each month
        Tmx_mean_365 = zeros(365,1);
        Tmx_mean_365(1  :31)  = Tmx_mean(1);
        Tmx_mean_365(32 :59)  = Tmx_mean(2);
        Tmx_mean_365(60 :90)  = Tmx_mean(3);
        Tmx_mean_365(91 :120) = Tmx_mean(4);
        Tmx_mean_365(121:151) = Tmx_mean(5);
        Tmx_mean_365(152:181) = Tmx_mean(6);
        Tmx_mean_365(182:212) = Tmx_mean(7);
        Tmx_mean_365(213:243) = Tmx_mean(8);
        Tmx_mean_365(244:273) = Tmx_mean(9);
        Tmx_mean_365(274:304) = Tmx_mean(10);
        Tmx_mean_365(305:334) = Tmx_mean(11);
        Tmx_mean_365(335:365) = Tmx_mean(12);
        T_glb_mean_tmp(istart:iend) = Tmx_mean_365;
        disp([T_glb_mean_tmp(istart),T_glb_mean_tmp(iend)]);
        if(sum(isnan(Tmx_mean_365)))
                disp('nan');
        end
    end
    %T_glb_mean = T_glb_mean + T_glb_mean_tmp;
    T_glb_mean(:,l) = T_glb_mean_tmp;
end

%T_glb_mean = T_glb_mean / n_ens;

% check if global_stats folder exists under folder_output
if ~exist(strcat(folder_output,'global_stats/'), 'dir')
    mkdir(strcat(folder_output,'global_stats/'));
end
outname = strcat(folder_output,'global_stats/',scenario,'_tas_mean.mat');    
save(outname,'startYear','endYear','T_glb_mean','n_ens');
