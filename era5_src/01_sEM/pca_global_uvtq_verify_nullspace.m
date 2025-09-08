clear;
close all;

%% Initialization

flag = 1;   % 1 for computing covariance matrix
            % 2 for eigen decomposition

n_eig = 2000;

startYear = 2007;
endYear = 2014;
skipstep = 1;
n_years = endYear - startYear + 1;
n_variables = 4;
%n_days =  n_years * 365;

folder = '/home/x-mwang8/data_proj_mth24/MW_nudging/ERA5/ERA5_Struct/';
folder_clim = '/home/x-mwang8/data_proj_mth24/MW_nudging/ERA5/PCA_UVTQ_3hr/';
file_clim = strcat(folder_clim,'ERA5_Level71_Clim_Mean_Year_',num2str(startYear,'%d'),...
    '_',num2str(endYear,'%d'),'_240x120_k4.nc');
folder_output = folder_clim;


nsteps = 365*8;

% load coordinates
load('clim_grid.mat');
[n_lon,n_lat] = size(lon_struct);

hr = 1; % first 3hr on 1st day of each year

T_mean_hr = zeros(n_lon,n_lat);
Q_mean_hr = zeros(n_lon,n_lat);
U_mean_hr = zeros(n_lon,n_lat);
V_mean_hr = zeros(n_lon,n_lat);

if(flag == 1)
    % initialization
    n_snaps = n_years*nsteps;
    S_vec = sqrt(sin((90 - lat_struct(1,:))/180*pi));
    S_mat = repmat(reshape(S_vec,[1,n_lat]),[n_lon,1]);
    nlength = n_lon * n_lat;    

    % read climatological mean and global standar deviation
    T_mean = ncread(file_clim,'T_mean');
    Q_mean = ncread(file_clim,'Q_mean');
    U_mean = ncread(file_clim,'U_mean');
    V_mean = ncread(file_clim,'V_mean');
    T_glb_std = ncread(file_clim,'T_glb_std');
    Q_glb_std = ncread(file_clim,'Q_glb_std');
    U_glb_std = ncread(file_clim,'U_glb_std');
    V_glb_std = ncread(file_clim,'V_glb_std');

    istart = 0;
    iend = 0;
    % restart
    % inname = strcat('pca_historical/matxtx_Tmx_365skip2_global_historical.mat');
    % load(inname);
    % tmpYear = year1;    
    for year1 = startYear:endYear
    % for year1 = tmpYear:endYear
        disp(year1);
        % read data 
        tic;
        file_input = strcat(folder,'ERA5_Level71_Year',num2str(year1,'%d'),'_240x120_k4.nc');
        U = ncread(file_input,'U');
        V = ncread(file_input,'V');
        T = ncread(file_input,'T');
        Q = ncread(file_input,'Q');
        % fix bug
        [U,V,T,Q] = fixbug_level71(U,V,T,Q,year1);
        toc;
        
        % subtract the mean field
        % 2D matrix S_mat will be multiplied by each slice of 3D Tmx
        T    = (T  - T_mean)/T_glb_std .* S_mat;
        Q    = (Q  - Q_mean)/Q_glb_std .* S_mat;
        U    = (U  - U_mean)/U_glb_std .* S_mat;
        V    = (V  - V_mean)/V_glb_std .* S_mat;
   
        if(year1 == 2009)
            T_2009 = T(:,:,2652:2654);
            Q_2009 = Q(:,:,2652:2654);
            U_2009 = U(:,:,2652:2654);
            V_2009 = Q(:,:,2652:2654);
        end     
        T_1 = T(:,:,hr);
        clear T;
        Q_1 = Q(:,:,hr);
        clear Q; 
        U_1 = U(:,:,hr);
        clear U;
        V_1 = V(:,:,hr);
        clear V;
       
        T_mean_hr = T_mean_hr + T_1; 
        Q_mean_hr = Q_mean_hr + T_1; 
        U_mean_hr = U_mean_hr + T_1; 
        V_mean_hr = V_mean_hr + T_1; 
    end
    T_mean_hr = T_mean_hr / n_years;
    Q_mean_hr = Q_mean_hr / n_years;
    U_mean_hr = U_mean_hr / n_years;
    V_mean_hr = V_mean_hr / n_years;

    save('verify_nullspace.mat','T_mean_hr','Q_mean_hr','U_mean_hr','V_mean_hr',...
         'T_2009','Q_2009','U_2009','V_2009');

    
end
