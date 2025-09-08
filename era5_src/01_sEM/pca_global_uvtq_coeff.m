clear;
close all;

% get the name of the currently running script
currentFile = mfilename;
fileIdx = str2num(currentFile(end-1:end));
disp(fileIdx);

%% path to CMIP6 data
startYear = 1979;
endYear = 2018;
skipstep = 1;
n_years = endYear - startYear + 1;
%n_days =  n_years * 365;

nsteps = 365*8;

% load coordinates
load('clim_grid.mat');
[n_lon,n_lat] = size(lon_struct);

folder = '/home/x-mwang8/data_proj_mth24/MW_nudging/ERA5/ERA5_Struct_Level71/';
folder_clim = '/home/x-mwang8/data_proj_mth24/MW_nudging/ERA5/PCA_UVTQ_3hr/79_18/';
file_clim = strcat(folder_clim,'ERA5_Level71_Clim_Mean_Year_1979',...
    '_2018_240x120_k4.nc');
folder_output = folder_clim;

file_mode = strcat(folder_output,'modes_tquv_3hr_79_18.mat');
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

S_vec = sqrt(sin((90 - lat_struct(1,:))/180*pi));
S_mat = repmat(reshape(S_vec,[1,n_lat]),[n_lon,1]);
disp('multiply mode shapes by S_mat');
w_hat_T = w_hat_T .* S_mat;
w_hat_Q = w_hat_Q .* S_mat;
w_hat_U = w_hat_U .* S_mat;
w_hat_V = w_hat_V .* S_mat;
disp('start projection');
%% projection CMIP6 data onto PCA modes
for k = 1:n_years
    currentYear = startYear + k - 1;
    disp(currentYear);
    currentDate = datetime(currentYear,1,1);

    tic;
    file_input = strcat(folder,'ERA5_Level71_Year',num2str(currentYear,'%d'),'_240x120_k4.nc');
    T = ncread(file_input,'T');
    Q = ncread(file_input,'Q');
    U = ncread(file_input,'U');
    V = ncread(file_input,'V');
    toc;
    % fix bug
    %[U,V,T,Q] = fixbug_level71(U,V,T,Q,currentYear);

    % subtract the mean field
    % 2D matrix S_mat will be multiplied by each slice of 3D Tmx
    T    = (T  - T_mean)/T_glb_std .* S_mat;
    Q    = (Q  - Q_mean)/Q_glb_std .* S_mat;
    U    = (U  - U_mean)/U_glb_std .* S_mat;
    V    = (V  - V_mean)/V_glb_std .* S_mat;
    %U    = U / U_glb_std .* S_mat;
    %V    = V / V_glb_std .* S_mat;
    %T    = T / T_glb_std .* S_mat;
    %Q    = Q / Q_glb_std .* S_mat;

   % project onto PCA modes
   for j = startMode:endMode
       jndx = j - startMode + 1;
       for i = 1:nsteps
           indx = nsteps*(k-1)+i;
           proj_T = sum(T(:,:,i) .* w_hat_T(:,:,j),'all');
           proj_Q = sum(Q(:,:,i) .* w_hat_Q(:,:,j),'all');
           proj_U = sum(U(:,:,i) .* w_hat_U(:,:,j),'all');
           proj_V = sum(V(:,:,i) .* w_hat_V(:,:,j),'all');
           coeff(indx,jndx) = proj_U + proj_V + proj_T + proj_Q;
       end
   end

end

file_output = strcat(folder_output,'tquv_3hr_pca_79_18_coeff_',num2str(fileIdx,'%02d'),'.mat');
save(file_output,'startYear','endYear','startMode','endMode','coeff');
