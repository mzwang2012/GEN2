%% Convert PCA coefficients to full spatial fields
% Reconstructs U, V, T, Q fields from PCA coefficients and mode shapes
%
% Dependencies:
% - input_params.m for shared parameters
% - PCA modes from emulation step
% - Climatological mean/std fields

clear;
close all;

%% Load parameters from input_params.m first
run('input_params.m');

% Script-specific parameters
currentFile = mfilename;
fileIdx = str2num(currentFile(end-2:end));
disp(fileIdx);

mem_start = 2;
mem_end = 10;
tau = 0.25;                                     % Nudging time scale. Unit: day
tau_hrs = tau * 24;
maxlag = 5;                                  % Maximum lag. Unit: days

opt = 'cr';                                  % choose cr, nu, or rd

write_prim = false;                          % true for writing primitive variable
write_fluc = true;                           % true for writing fluctuations
if(~write_prim && ~write_fluc)
    disp('ARE YOU SURE????????');
end

% Script-specific file paths (uses folder_clim, folder_sEM_output from input_params)
scenario_upper = upper(scenario);
folder_nc_output = strcat('/net/fs06/d3/mzwang/MPI_pr_50modes/nudging_data_R/',scenario_upper,'/');

%% Derived values
n_years = endYear - startYear + 1;

% load modes
disp('loading modes!!!');
load(file_mode,...
    'mode_R');

if(strcmp(opt,'cr'))
    filehead_p = strcat(scenario_upper,'_Free_');
    filehead_f = strcat(scenario_upper,'F_Free_');
elseif(strcmp(opt,'nu'))
    filehead_p = strcat(scenario_upper,'_Nudged_Tau',num2str(tau_hrs,'%d'),'_');
    filehead_f = strcat(scenario_upper,'F_Nudged_Tau',num2str(tau_hrs,'%d'),'_');
elseif(strcmp(opt,'rd'))
    filehead_p = strcat(scenario_upper,'_TrueCoeff_');
    filehead_f = strcat(scenario_upper,'F_TrueCoeff_');
elseif(strcmp(opt,'Pnu'))
    filehead_p = strcat(scenario_upper,'_Pnudged_Tau',num2str(tau_hrs,'%d'),'_');
    filehead_f = strcat(scenario_upper,'F_Pnudged_Tau',num2str(tau_hrs,'%d'),'_');
end

% load mode shapes & clim mean
R_glb_std = ncread(file_clim_mean,'R_glb_std');
if(write_prim)
    R_mean = ncread(file_clim_mean,'R_mean');
end

% Note: the mode shapes have been adjusted to be consistent with the
% clim_grid.mat

load(grid_file);
n_lon = length(lon);
n_lat = length(lat);

[lat_struct,lon_struct] = meshgrid(lat,lon);

%% Loop over ensemble members
for l = mem_start:mem_end
    disp(['Ensemble member: ', num2str(l)]);

    % load coefficients
    disp('loading coefficients!!!');
    coeff_full = zeros(n_years*nsteps,n_mode);

    if(strcmp(opt,'cr'))
        filename = strcat(folder_sEM_output,'coeff_cr_lag',num2str(maxlag,'%03d'),'_',num2str(n_mode,'%d'),'modes_',scenario,'_mem',num2str(l,'%03d'),'.mat');
        load(filename,'coeff_cr');
        coeff_full = coeff_cr;
    elseif(strcmp(opt,'nu'))
        filename = strcat(folder_sEM_output,'coeff_nu_lag',num2str(maxlag,'%03d'),'_tau',num2str(tau,'%.2f'),'_',num2str(n_mode,'%d'),'modes_',scenario,'_mem',num2str(l,'%03d'),'.mat');
        load(filename,'coeff_nu');
        coeff_full = coeff_nu;
    end
    % for k = 1:(n_mode/50)
    %     disp(k);
    %     istart = (k-1)*50+1;
    %     iend = k*50;
    %     elseif(strcmp(opt,'rd'))
    %         filename = strcat(folder_sEM_output,'tquv_365_global_historical_coeff_',num2str(k,'%02d'),'.mat');
    %         load(filename,'coeff');
    %         coeff_historical = coeff;

    %         filename = strcat(folder_sEM_output,'tquv_365_global_',scenario,'_coeff_',num2str(k,'%02d'),'.mat');
    %         load(filename,'coeff');
    %         coeff_ssp585 = coeff;

    %         % combine historical and ssp585 into one array
    %         coeff_full(:,istart:iend) = [coeff_historical; coeff_ssp585];
    %     elseif(strcmp(opt,'Pnu'))
    %         filename = strcat(folder_sEM_output,'coeff_Pnu_tau',num2str(tau,'%.2f'),'_',scenario,'_',num2str(k,'%02d'),'.mat');
    %         load(filename,'coeff_nu');
    %         coeff_full(:,istart:iend) = coeff_nu;
    %     end
    % end

    disp('BANG!!!');
    for k = fileIdx
        currentYear = startYear + k - 1;
        disp(currentYear);
        currentDate = datetime(currentYear,1,1);

        % combine PCA coefficients with mode shapes
        R = zeros(n_lon,n_lat,nsteps);
        for n=1:nsteps
            if(mod(n,365) == 0)
                disp(n);
            end
            for i_mode = 1:n_mode
                indx = nsteps*(currentYear - startYear) + n;
                R(:,:,n) = R(:,:,n) + coeff_full(indx,i_mode) * mode_R(:,:,i_mode);
            end
        end
        %if(opt_clim_mean == 1)
        %    U = U*U_glb_std + U_mean;
        %    V = V*V_glb_std + V_mean;
        %    T = T*T_glb_std + T_mean;
        %    Q = Q*Q_glb_std + Q_mean;
        %end
        % Recover the unscaled fluctuations
        R = R*R_glb_std;

        %% output fluctuations as netcdf file
        if(write_fluc)
            file_output = strcat(folder_nc_output,filehead_f,'Level71_Year',num2str(currentYear,'%d'),'_240x120_k4_r',num2str(l,'%02d'),'.nc');
            nccreate(file_output,'lat_struct','Dimensions',{"Nlon",n_lon,"Nlat",n_lat},'format','netcdf4');
            ncwrite(file_output,'lat_struct',lat_struct);
            nccreate(file_output,'lon_struct','Dimensions',{"Nlon",n_lon,"Nlat",n_lat});
            ncwrite(file_output,'lon_struct',lon_struct);
            nccreate(file_output,'R','Dimensions',{"Nlon",n_lon,"Nlat",n_lat,"time",nsteps});
            ncwrite(file_output,'R',R);
            if(strcmp(opt,'nu'))
            nccreate(file_output,'tau');
                ncwrite(file_output,'tau',tau_hrs);
            nccreate(file_output,'tau_units','DataType','char');
                ncwrite(file_output,'tau_units','h');
            end
        end

        %% output primitive variable as netcdf file
        if(write_prim)
            R = R + R_mean;
            file_output = strcat(folder_nc_output,filehead_p,'Level71_Year',num2str(currentYear,'%d'),'_',num2str(n_lon,'%d'),'x',num2str(n_lat,'%d'),'_k4_r',num2str(l,'%02d'),'.nc');
            nccreate(file_output,'lat_struct','Dimensions',{"Nlon",n_lon,"Nlat",n_lat});
            ncwrite(file_output,'lat_struct',lat_struct);
            nccreate(file_output,'lon_struct','Dimensions',{"Nlon",n_lon,"Nlat",n_lat});
            ncwrite(file_output,'lon_struct',lon_struct);
            nccreate(file_output,'R','Dimensions',{"Nlon",n_lon,"Nlat",n_lat,"time",nsteps});
            ncwrite(file_output,'R',R);
        end
    end

end % for l = mem_start:mem_end

%
