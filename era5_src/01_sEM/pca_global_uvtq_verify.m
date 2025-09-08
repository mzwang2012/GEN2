%% Verify if the PCA modes have unit length and if they are orthogonal
clear;
close all;

flag = 1;  % 1 for verifying orthogonality
           % 2 for verifying the null space of mat_xtx should be 365*8
           % 3 for verifying if the mat_xxt * w_hat = \lambda * w_hat           
startYear = 1979;
endYear = 2018;
skipstep = 1;
n_years = endYear - startYear + 1;
%n_days =  n_years * 365;

nsteps = 365*8;

% load coordinates
load('clim_grid.mat');
[n_lon,n_lat] = size(lon_struct);
S_vec = sqrt(sin((90 - lat_struct(1,:))/180*pi));
S_mat = repmat(reshape(S_vec,[1,n_lat]),[n_lon,1]);

folder = '/home/x-mwang8/data_proj_mth24/MW_nudging/ERA5/PCA_UVTQ_3hr/79_18/';
% file_clim = strcat(folder_clim,'ERA5_Level71_Clim_Mean_Year_',num2str(startYear,'%d'),...
%     '_',num2str(endYear,'%d'),'_240x120_k4.nc');

if(flag == 1)
    %%
    load(strcat(folder,'modes_tquv_3hr_79_18.mat'),'lambda');
    lambda = lambda / (nsteps*n_years);
    file_mode = strcat(folder,'modes_tquv_3hr_79_18.mat');
    load(file_mode,'w_hat_U','w_hat_V','w_hat_T','w_hat_Q','n_eig');
    %% compute inner product
    error = zeros(n_eig);
    for j=1:n_eig
        disp(j);
        for i=1:j
            const_U = sum(w_hat_U(:,:,i).*w_hat_U(:,:,j).*S_mat.^2,'all');
            const_V = sum(w_hat_V(:,:,i).*w_hat_V(:,:,j).*S_mat.^2,'all');
            const_T = sum(w_hat_T(:,:,i).*w_hat_T(:,:,j).*S_mat.^2,'all');
            const_Q = sum(w_hat_Q(:,:,i).*w_hat_Q(:,:,j).*S_mat.^2,'all');
            error(i,j) = const_U + const_V + const_T + const_Q;
        end
    end
    save('pca_error.mat','error');
elseif(flag == 2)
    %%
    load('PCA/matxtx_tquv_3hr_07_14.mat','mat_xtx');
    disp('Finish loading mat_xtx!!!');
    error = zeros(nsteps,1);
    for j=1:1 %nsteps
        vec = zeros(n_years*nsteps,1);
        vec(j:nsteps:end) = 1;
        b = mat_xtx * vec;
        error(j) = max(abs(b));
    end
end