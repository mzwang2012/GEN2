%% Read (1) ERA5 data and (2) Free-running / nudged E3SM data or emulator data
% store as a single hdf5 file
clear;
close all;

flag_correct = 1; % 1 for correcting mean & std
                  % 2 for quantile matching
tau = 0.25;
tau_hrs = tau * 24;
n_mode = 500;
folder_output = strcat('/net/fs06/d3/mzwang/MPI_pr_50modes/DM_Results/');
% read data from startYear to endYear
startYear = 1950;
endYear = 2100;
scenario = 'SSP585';
mem = 1;

var_list = 'R';

folder_cr = strcat('/net/fs06/d3/mzwang/MPI_pr_50modes/nudging_data_R/',scenario,'/');
load('../../mpi_pr_data/clim_grid.mat');

n_years = endYear - startYear + 1;
n_var = length(var_list);

nsteps = 365;

if(flag_correct == 1)
    % Local standard deviation matching
    % create folder if it doesn't exist
    folder_f = strcat(scenario,'F_LSnudged_Tau',num2str(tau_hrs,'%02d'),'_Struct/');
    if(~exist(strcat(folder_output,folder_f),'dir'))
        mkdir(strcat(folder_output,folder_f));
    end
    filehead_f = strcat(folder_f,scenario,'F_LSnudged_Tau',num2str(tau_hrs,'%02d'),'_');
elseif(flag_correct == 2)
    % local quantile matching
    folder_f = strcat(scenario,'F_LQnudged_Tau',num2str(tau_hrs,'%02d'),'_Struct/');
    if(~exist(strcat(folder_output,folder_f),'dir'))
        mkdir(strcat(folder_output,folder_f));
    end
    filehead_f = strcat(folder_f,scenario,'F_LQnudged_Tau',num2str(tau_hrs,'%02d'),'_');
else
    disp('flag_correct must be 1 or 2!!!');
    return;
end

n_lon = length(lon);
n_lat = length(lat);
[lat_struct,lon_struct] = meshgrid(lat,lon);

%%
l = mem;
for currentYear = startYear:endYear
    disp(currentYear);
    currentDate = datetime(currentYear,1,1);

    % read data
    file_cr = strcat(folder_cr,scenario,'F_Free_Level71_Year',...
        num2str(currentYear,'%d'),'_240x120_k4_r',num2str(l,'%02d'),'.nc');
    file_nu = strcat(folder_cr,scenario,'F_Nudged_Tau',...
        num2str(tau_hrs,'%d'),'_Level71_Year',...
        num2str(currentYear,'%d'),'_240x120_k4_r',num2str(l,'%02d'),'.nc');
    data_rnu = zeros(n_lon,n_lat,nsteps,n_var);
    for m = 1:n_var
        data_cr = ncread(file_cr,var_list(m));
        data_nu = ncread(file_nu,var_list(m));
        if(flag_correct == 1)
            % Compute mean and std
            mean_cr = mean(data_cr,3);
            mean_nu = mean(data_nu,3);
            std_cr = std(data_cr,[],3);
            std_nu = std(data_nu,[],3);
            data_rnu(:,:,:,m) = ((data_nu - mean_nu)./std_nu .* std_cr) + mean_cr;
        elseif(flag_correct == 2)
            for j = 1:n_lat
                for i = 1:n_lon
                    rnu_tmp = quantileMatch(squeeze(data_nu(i,j,:)),squeeze(data_cr(i,j,:)));
                    data_rnu(i,j,:,m) = reshape(rnu_tmp,[1,1,nsteps,1]);
                end
            end
        end
    end
    
    
    file_output = strcat(folder_output,filehead_f,'Level71_Year',num2str(currentYear,'%d'),'_240x120_k4_r',...
                         num2str(l,'%02d'),'.nc');
    if(~exist(file_output))
        disp('writing netcdf file...');
        nccreate(file_output,'lat_struct','Dimensions',{"Nlon",n_lon,"Nlat",n_lat},'format','netcdf4');
        ncwrite(file_output,'lat_struct',lat_struct);
        nccreate(file_output,'lon_struct','Dimensions',{"Nlon",n_lon,"Nlat",n_lat});
        ncwrite(file_output,'lon_struct',lon_struct);
        nccreate(file_output,'R','Dimensions',{"Nlon",n_lon,"Nlat",n_lat,"time",nsteps});
        ncwrite(file_output,'R',data_rnu(:,:,:,1));
    
        nccreate(file_output,'tau');
        ncwrite(file_output,'tau',tau_hrs);
        nccreate(file_output,'tau_units','DataType','char');
        ncwrite(file_output,'tau_units','h');
    end
end

%% make a contour plot to compare a snapshot of data_cr, data_nu, and data_rnu
pr_min = min(data_nu(:));
pr_max = max(data_nu(:));
levels = linspace(pr_min,pr_max,20);
figure;
subplot(3,1,1);
contourf(lon,lat,squeeze(data_cr(:,:,1))',levels,'linestyle','none');
colorbar;
colormap(jet);
clim([pr_min,pr_max]);
title('sEM');
subplot(3,1,2);
contourf(lon,lat,squeeze(data_nu(:,:,1))',levels,'linestyle','none');
colorbar;
colormap(jet);
clim([pr_min,pr_max]);
title('Nudged');
subplot(3,1,3);
contourf(lon,lat,squeeze(data_rnu(:,:,1,m))',levels,'linestyle','none');
colorbar;
colormap(jet);
clim([pr_min,pr_max]);
title('LSnudged');
% print figure to jpeg under current folder
print(strcat('Lnudge_fullyear_',num2str(currentYear,'%d'),'.jpeg'),'-djpeg','-r200');
close;