clear;
close all;

% get the name of the currently running script
currentFile = mfilename;
fileIdx = str2num(currentFile(end-1:end));
disp(fileIdx);

folder = '/net/fs06/d3/CMIP6/CNRM-CM6-1-HR/';
scenario = 'ssp126';

%% path to CMIP6 data
startYear = 2015;
endYear = 2100;
skipstep = 1;
n_years = endYear - startYear + 1;
%n_days =  n_years * 365;

nsteps = 365;

% load coordinates
load('clim_grid.mat');
n_lon = length(lon);
n_lat = length(lat);

folder_clim = 'pca_global/';
file_clim = strcat(folder_clim,'CNRM_SSP585_Level71_Clim_Mean_Year_1950_2100_240x120_k4.nc');
folder_output = folder_clim;

file_mode = strcat('pca_global/modes_tquv_365skip1_global_ssp585.mat');
load(file_mode,...
    'lambda','w_hat_U','w_hat_V','w_hat_T','w_hat_Q','n_eig');

% read climatological mean and global standar deviation
U_mean = ncread(file_clim,'U_mean');
V_mean = ncread(file_clim,'V_mean');
T_mean = ncread(file_clim,'T_mean');
Q_mean = ncread(file_clim,'Q_mean');
U_glb_std = ncread(file_clim,'U_glb_std');
V_glb_std = ncread(file_clim,'V_glb_std');
T_glb_std = ncread(file_clim,'T_glb_std');
Q_glb_std = ncread(file_clim,'Q_glb_std');

% range of mode indices
offset = 0;
startMode = (fileIdx-offset-1)*50+1;
endMode = (fileIdx-offset)*50;

coeff = zeros(nsteps*n_years,endMode - startMode + 1);

S_vec = sqrt(sin((90 - lat)/180*pi));
S_mat = repmat(reshape(S_vec,[1,n_lat]),[n_lon,1]);
disp('multiply mode shapes by S_mat');
w_hat_U = w_hat_U .* S_mat;
w_hat_V = w_hat_V .* S_mat;
w_hat_T = w_hat_T .* S_mat;
w_hat_Q = w_hat_Q .* S_mat;
disp('start projection');
%% projection CMIP6 data onto PCA modes
for k = 1:n_years
    currentYear = startYear + k - 1;
    disp(currentYear);
    currentDate = datetime(currentYear,1,1);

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
    
    % subtract the mean field
    % 2D matrix S_mat will be multiplied by each slice of 3D Tmx
    U    = (U  - U_mean)/U_glb_std .* S_mat;
    V    = (V  - V_mean)/V_glb_std .* S_mat;
    T    = (T  - T_mean)/T_glb_std .* S_mat;
    Q    = (Q  - Q_mean)/Q_glb_std .* S_mat;

   % remove cproject onto PCA modes
   for j = startMode:endMode
       jndx = j - startMode + 1;
       for i = 1:nsteps
           indx = nsteps*(k-1)+i;
           proj_U = sum(U(:,:,i) .* w_hat_U(:,:,j),'all');
           proj_V = sum(V(:,:,i) .* w_hat_V(:,:,j),'all');
           proj_T = sum(T(:,:,i) .* w_hat_T(:,:,j),'all');
           proj_Q = sum(Q(:,:,i) .* w_hat_Q(:,:,j),'all');
           coeff(indx,jndx) = proj_U + proj_V + proj_T + proj_Q;
       end
   end

end

file_output = strcat(folder_output,'tquv_365_global_',scenario,'_coeff_',num2str(fileIdx,'%02d'),'.mat');
save(file_output,'startYear','endYear','startMode','endMode','coeff');
