clear;
close all;

opt = 'cr';
var_list = 'UVTQ';

startYear = 2015;
endYear = 2018;
skipstep = 1;
n_years = endYear - startYear + 1;
n_var = length(var_list);

nsteps = 365*8;
tau = 6;
n_mode = 500;

file_input = '../CliMAgen.jl/79_18_lag040_500modes_UVTQ/data/data_1.2_2.0_1.5_0.0_context_analysis.hdf5';

file_stats = 'output_1.2_2.0_0.0_0.0/mean_std_scale.mat';
load(file_stats,'glb_std','glb_mean');
% Note: the mode shapes have been adjusted to be consistent with the
% clim_grid.mat

load('clim_grid.mat');
[n_lon,n_lat] = size(lon_struct);

n_channel_noise = n_var; % daily max temp + daily mean precip
n_channel_context = n_var; % monthly mean temp
n_channel = n_channel_noise + n_channel_context;
disp([n_channel_noise,n_channel_context,n_channel]);


%%
disp('BANG!!!');
n_snap = 1;
for currentYear = startYear:endYear
    disp(currentYear);
    currentDate = datetime(currentYear,1,1);

    data_ml = h5read(file_input,'/samples with various conditionals',[1 1 1 n_snap],[n_lon n_lat n_channel_noise nsteps]);

    % WARNING!!! danger zone!!! should be removed later!!!
    % data_ml = circshift(data_ml,-n_lon/2,1);


    disp(size(data_ml));
    U = squeeze(data_ml(:,:,1,:));
    V = squeeze(data_ml(:,:,2,:));
    T = squeeze(data_ml(:,:,3,:));
    Q = squeeze(data_ml(:,:,4,:));
    U = U*(2*glb_std(1)) + glb_mean(1);
    V = V*(2*glb_std(2)) + glb_mean(2);
    T = T*(2*glb_std(3)) + glb_mean(3);
    Q = Q*(2*glb_std(4)) + glb_mean(4);


    if(strcmp(opt,'cr'))
        folder_output = '/home/x-mwang8/data_proj_mth24/MW_nudging/ERA5/DM_Results/train_79_18_lag040/sEM500F_LSnudged_FreeML_Struct/';
        file_output = strcat(folder_output,'sEM',num2str(n_mode,'%d'),'F_FreeML_Level71_Year',num2str(currentYear,'%d'),...
                        '_240x120_k4_DM_epochs200_Train_Tau',num2str(tau,'%02d'),'.nc');
    elseif(strcmp(opt,'nu'))
        folder_output = strcat('/home/x-mwang8/data_proj_mth24/MW_nudging/ERA5/DM_Results/sEM500F_nudged_Tau',...
                        num2str(tau,'%02d'),'ML_Struct/');
        file_output = strcat(folder_output,'sEM',num2str(n_mode,'%d'),'F_nudged_Tau',num2str(tau,'%02d'),...
                        'ML_Level71_Year',num2str(currentYear,'%d'),...
                        '_240x120_k4_DM_epochs200.nc');
    elseif(strcmp(opt,'train_cr'))
        folder_output = 'results_train_cr/';
        file_output = strcat(folder_output,'sEM',num2str(n_mode,'%d'),'F_FreeML_Level71_Year',num2str(currentYear,'%d'),...
                        '_240x120_k4_DM_epochs200_Train_Tau',num2str(tau,'%02d'),'.nc');
    end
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

    n_snap = n_snap + nsteps;
        
end
