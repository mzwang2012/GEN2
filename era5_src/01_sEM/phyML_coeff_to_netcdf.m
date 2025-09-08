clear;
close all;

% get the name of the currently running script
currentFile = mfilename;
fileIdx = str2num(currentFile(end-1:end));
disp(fileIdx);

opt = 'Qnu'; % choose cr, nu, or rd
n_eig = 500;
n_year_training = 8;
tau = 6; % hours
tau_hrs = tau;

startYear = 1979;
endYear = 2018;
skipstep = 1;
n_years = endYear - startYear + 1;

nsteps = 365*8;


write_prim = false; % true for writing primitive variable
write_fluc = true; % true for writing fluctuations
if(~write_prim && ~write_fluc)
    disp('ARE YOU SURE????????');
end

folder = '/home/x-mwang8/data_proj_mth24/MW_nudging/ERA5/PCA_UVTQ_3hr/train_07_14/';
folder_output = '/home/x-mwang8/data_proj_mth24/MW_nudging/ERA5/nudging_data_UVTQ_3hr/train_07_14_lag008/';
file_clim = strcat('/home/x-mwang8/data_proj_mth24/MW_nudging/ERA5/PCA_UVTQ_3hr/train_07_14/',...
    'ERA5_Level71_Clim_Mean_Year_2007_2014_240x120_k4.nc');

% load modes
disp('loading modes!!!');
load('/home/x-mwang8/data_proj_mth24/MW_nudging/ERA5/PCA_UVTQ_3hr/train_07_14/modes_tquv_3hr_07_14.mat',...
    'w_hat_U','w_hat_V','w_hat_T','w_hat_Q');

% load coefficients
disp('loading coefficients!!!');
if(strcmp(opt,'cr'))
    file_coeff = strcat(folder,'coeff_cr_lag008_',num2str(n_eig,'%d'),'modes_01.mat');
    load(file_coeff,'coeff_cr');
    coeff = coeff_cr;
    filehead_p = strcat('sEM',num2str(n_eig,'%d'),'_Free_');
    filehead_f = strcat('sEM',num2str(n_eig,'%d'),'F_Free_');
elseif(strcmp(opt,'nu'))
    file_coeff = strcat(folder,'coeff_nu_lag008_',num2str(n_eig,'%d'),'modes_tau',num2str(tau_hrs,'%d'),'_01.mat');
    % file_coeff = strcat(folder,'coeff_nu_',num2str(n_eig,'%d'),'modes_adptau.mat');
    load(file_coeff,'coeff_nu');
    coeff = coeff_nu;
    filehead_p = strcat('sEM',num2str(n_eig,'%d'),'_Nudged_Tau',num2str(tau,'%02d'),'_');
    filehead_f = strcat('sEM',num2str(n_eig,'%d'),'F_Nudged_Tau',num2str(tau,'%02d'),'_');
elseif(strcmp(opt,'Qnu'))
    file_coeff = strcat(folder,'coeff_Qnu_lag008_',num2str(n_eig,'%d'),'modes_tau',num2str(tau_hrs,'%d'),'_01.mat');
    % file_coeff = strcat(folder,'coeff_nu_',num2str(n_eig,'%d'),'modes_adptau.mat');
    load(file_coeff,'coeff_nu');
    coeff = coeff_nu;
    filehead_p = strcat('sEM',num2str(n_eig,'%d'),'_QNudged_Tau',num2str(tau,'%02d'),'_');
    filehead_f = strcat('sEM',num2str(n_eig,'%d'),'F_QNudged_Tau',num2str(tau,'%02d'),'_');
elseif(strcmp(opt,'rd'))
    file_coeff = strcat(folder,'coeff_rd_',num2str(n_eig,'%d'),'modes.mat');
    load(file_coeff,'coeff_rd');
    coeff = coeff_rd;
    % filehead_p = strcat('TrueCoeff',num2str(n_eig,'%d'),'_');
    % filehead_f = strcat('TrueCoeff',num2str(n_eig,'%d'),'F_');
    filehead_p = strcat('sEM',num2str(n_eig,'%d'),'_Nudged_Tau00_');
    filehead_f = strcat('sEM',num2str(n_eig,'%d'),'F_Nudged_Tau00_');
end

% load mode shapes & clim mean

U_glb_std = ncread(file_clim,'U_glb_std');
V_glb_std = ncread(file_clim,'V_glb_std');
T_glb_std = ncread(file_clim,'T_glb_std');
Q_glb_std = ncread(file_clim,'Q_glb_std');
if(write_prim)
    U_mean = ncread(file_clim,'U_mean');
    V_mean = ncread(file_clim,'V_mean');
    T_mean = ncread(file_clim,'T_mean');
    Q_mean = ncread(file_clim,'Q_mean');
end

% Note: the mode shapes have been adjusted to be consistent with the
% clim_grid.mat

load('clim_grid.mat');
[n_lon,n_lat] = size(lon_struct);


%%
disp('BANG!!!');
year_start = 1979;
for k = fileIdx
    currentYear = startYear + k - 1;
    disp(currentYear);
    currentDate = datetime(currentYear,1,1);

    % combine PCA coefficients with mode shapes
    U = zeros(n_lon,n_lat,nsteps);
    V = zeros(n_lon,n_lat,nsteps);
    T = zeros(n_lon,n_lat,nsteps);
    Q = zeros(n_lon,n_lat,nsteps);
    for n=1:nsteps
        if(mod(n,365) == 0)
            disp(n);
        end
        for i_mode = 1:n_eig
            indx = nsteps*(currentYear - year_start) + n;
            U(:,:,n) = U(:,:,n) + coeff(indx,i_mode) * w_hat_U(:,:,i_mode);
            V(:,:,n) = V(:,:,n) + coeff(indx,i_mode) * w_hat_V(:,:,i_mode);
            T(:,:,n) = T(:,:,n) + coeff(indx,i_mode) * w_hat_T(:,:,i_mode);
            Q(:,:,n) = Q(:,:,n) + coeff(indx,i_mode) * w_hat_Q(:,:,i_mode);
        end
    end
    %if(opt_clim_mean == 1)
    %    U = U*U_glb_std + U_mean;
    %    V = V*V_glb_std + V_mean;
    %    T = T*T_glb_std + T_mean;
    %    Q = Q*Q_glb_std + Q_mean;
    %end
    % Recover the unscaled fluctuations
    U = U*U_glb_std;
    V = V*V_glb_std;
    T = T*T_glb_std;
    Q = Q*Q_glb_std;

    %% output fluctuations as netcdf file
    if(write_fluc)
        file_output = strcat(folder_output,filehead_f,'Level71_Year',num2str(currentYear,'%d'),'_240x120_k4.nc');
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
        if(opt == 'nu')
	    nccreate(file_output,'tau');
            ncwrite(file_output,'tau',tau_hrs);
	    nccreate(file_output,'tau_units','DataType','char');
            ncwrite(file_output,'tau_units','h');
        end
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
