clear;
close all;

% get the name of the currently running script
currentFile = mfilename;
fileIdx = str2num(currentFile(end-2:end));
disp(fileIdx);

mem = 1;

n_eig = 500;
tau = 0.25;
tau_hrs = tau*24;
maxlag = 5; % days

scenario = 'SSP585';
startYear = 1950;
endYear = 2100;
skipstep = 1;
n_years = endYear - startYear + 1;

nsteps = 365;

opt = 'nu'; % choose cr, nu, or rd

write_prim = false; % true for writing primitive variable
write_fluc = true; % true for writing fluctuations
if(~write_prim && ~write_fluc)
    disp('ARE YOU SURE????????');
end

folder_output = strcat('/net/fs06/d3/mzwang/MPI_uvtq/nudging_data_UVTQ/',scenario,'/');
folder_input = strcat('/net/fs06/d3/mzwang/MPI_uvtq/rom_output/');

% load modes
disp('loading modes!!!');
load('pca_global_ens01/modes_tquv_1950_2100.mat',...
    'w_hat_U','w_hat_V','w_hat_T','w_hat_Q');

% load coefficients
disp('loading coefficients!!!');

coeff_full = zeros((2100-1950+1)*365,n_eig);

l = mem;
if(strcmp(opt,'cr'))
    filename = strcat(folder_input,'coeff_cr_lag',num2str(maxlag,'%03d'),'_',num2str(n_eig,'%d'),'modes_',lower(scenario),'_mem',num2str(l,'%02d'),'.mat');
    load(filename,'coeff_cr');
    coeff_full = coeff_cr;
elseif(strcmp(opt,'nu'))
    filename = strcat(folder_input,'coeff_nu_lag',num2str(maxlag,'%03d'),'_tau',num2str(tau,'%.2f'),'_',num2str(n_eig,'%d'),'modes_',lower(scenario),'_mem',num2str(l,'%02d'),'.mat');
    load(filename,'coeff_nu');
    coeff_full = coeff_nu;
end
% for k = 1:(n_eig/50)
%     disp(k);
%     istart = (k-1)*50+1;
%     iend = k*50;
%     elseif(strcmp(opt,'rd'))
%         filename = strcat(folder_input,'tquv_365_global_historical_coeff_',num2str(k,'%02d'),'.mat');
%         load(filename,'coeff');
%         coeff_historical = coeff;

%         filename = strcat(folder_input,'tquv_365_global_',lower(scenario),'_coeff_',num2str(k,'%02d'),'.mat');
%         load(filename,'coeff');
%         coeff_ssp585 = coeff;

%         % combine historical and ssp585 into one array
%         coeff_full(:,istart:iend) = [coeff_historical; coeff_ssp585];
%     elseif(strcmp(opt,'Pnu'))
%         filename = strcat(folder_input,'coeff_Pnu_tau',num2str(tau,'%.2f'),'_',lower(scenario),'_',num2str(k,'%02d'),'.mat');
%         load(filename,'coeff_nu');
%         coeff_full(:,istart:iend) = coeff_nu;
%     end
% end

if(strcmp(opt,'cr'))
    %filehead_p = strcat('sEM',num2str(n_eig,'%d'),'_Free_');
    %filehead_f = strcat('sEM',num2str(n_eig,'%d'),'F_Free_');
    filehead_p = strcat(scenario,'_Free_');
    filehead_f = strcat(scenario,'F_Free_');
elseif(strcmp(opt,'nu'))
    %filehead_p = strcat('sEM',num2str(n_eig,'%d'),'_Nudged_Tau',num2str(tau,'%d'),'_');
    %filehead_f = strcat('sEM',num2str(n_eig,'%d'),'F_Nudged_Tau',num2str(tau,'%d'),'_');
    filehead_p = strcat(scenario,'_Nudged_Tau',num2str(tau_hrs,'%d'),'_');
    filehead_f = strcat(scenario,'F_Nudged_Tau',num2str(tau_hrs,'%d'),'_');
elseif(strcmp(opt,'rd'))
    filehead_p = strcat(scenario,'_TrueCoeff_');
    filehead_f = strcat(scenario,'F_TrueCoeff_');
elseif(strcmp(opt,'Pnu'))
    filehead_p = strcat(scenario,'_Pnudged_Tau',num2str(tau_hrs,'%d'),'_');
    filehead_f = strcat(scenario,'F_Pnudged_Tau',num2str(tau_hrs,'%d'),'_');
end

% load mode shapes & clim mean
file_clim = strcat('pca_global_ens01/MPI_Level71_Clim_Mean_Year_1950_2100_240x120_k4.nc');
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
n_lon = length(lon);
n_lat = length(lat);

[lat_struct,lon_struct] = meshgrid(lat,lon);
%%
disp('BANG!!!');
year_start = 1950;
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
            U(:,:,n) = U(:,:,n) + coeff_full(indx,i_mode) * w_hat_U(:,:,i_mode);
            V(:,:,n) = V(:,:,n) + coeff_full(indx,i_mode) * w_hat_V(:,:,i_mode);
            T(:,:,n) = T(:,:,n) + coeff_full(indx,i_mode) * w_hat_T(:,:,i_mode);
            Q(:,:,n) = Q(:,:,n) + coeff_full(indx,i_mode) * w_hat_Q(:,:,i_mode);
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
        %file_output = strcat(folder_output,filehead_f,'Level71_Year',num2str(currentYear,'%d'),'_',num2str(n_lon,'%d'),'x',num2str(n_lat,'%d'),'_k4_r',num2str(l,'%02d'),'.nc');
        file_output = strcat(folder_output,filehead_f,'Level71_Year',num2str(currentYear,'%d'),'_240x120_k4_r',num2str(l,'%02d'),'.nc');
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
        if(strcmp(opt,'nu'))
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
        file_output = strcat(folder_output,filehead_p,'Level71_Year',num2str(currentYear,'%d'),'_',num2str(n_lon,'%d'),'x',num2str(n_lat,'%d'),'_k4_r',num2str(l,'%02d'),'.nc');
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
