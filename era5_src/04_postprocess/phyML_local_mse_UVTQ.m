clear;
close all;

opt = 'rnu'; % choose cr, nu, rd, ml for proessing different types of files
epoch = 1000;

path = '/anvil/projects/x-mth240010/MW_nudging/ERA5/';
path_output = 'stats/rsBBNet0/tau6/';
opt_clim_mean = 1; % 1 for adding back climatological mean, 0 for not adding mean

n_modes = 500;
tau = 6;

n_year_training = 8;
year_start = 2007;
year_end = 2014;
n_year_stats = year_end - year_start + 1;

% set [day_start,day_end] = [1,365] for full-year stats
% set [day_start,day_end] = [152,243] for summer stats
day_start = 1;
day_end = 365;
n_day = day_end - day_start + 1;
n_step_per_day = 8; % # of time steps per day


n_lon = 240;
n_lat = 120;


%% initialization 
local_mse = zeros(n_lon,n_lat,4);

ntime_start = (day_start - 1)*n_step_per_day + 1;
ntime_end = day_end * n_step_per_day;
var_list = ['U','V','T','Q'];

%% compute local statistics
for m = 1:4
    variable = var_list(m);
    % load climatological  mean
    if(opt_clim_mean == 1)
        file_clim = strcat(path,'PCA_UVTQ_3hr/',...
        'ERA5_Level71_Clim_Mean_Year_2007_2014_240x120_k4.nc');
        clim_mean = ncread(file_clim,strcat(variable,'_mean'));
    end
    nn = 0;
    nlength = n_day*n_step_per_day;
    for year_read = year_start:year_end
        disp(year_read);
        % read netcdf file
        % read netcdf file
        if(strcmp(opt,'cr'))
            file_input = strcat(path,'nudging_data_UVTQ_3hr/',...
                'sEM',num2str(n_modes,'%d'),'F_Free_Level71_Year',...
                num2str(year_read,'%d'),'_240x120_k4.nc');
        elseif(strcmp(opt,'tcf'))
            file_input = strcat(path,'nudging_data_UVTQ_3hr/',...
                'TrueCoeff',num2str(n_modes,'%d'),'F_Level71_Year',...
                num2str(year_read,'%d'),'_240x120_k4.nc');
        elseif(strcmp(opt,'nu'))
            file_input = strcat(path,'nudging_data_UVTQ_3hr/',...
                'sEM',num2str(n_modes,'%d'),'F_Nudged_Tau',num2str(tau,'%02d'),'_Level71_Year',...
                num2str(year_read,'%d'),'_240x120_k4.nc');
        elseif(strcmp(opt,'rnu'))
            file_input = strcat(path,'ML_Results/sEM',num2str(n_modes,'%d'),'F_Rnudged_Tau',num2str(tau,'%02d'),'_Struct/',...
                'sEM',num2str(n_modes,'%d'),'F_Rnudged_Tau',num2str(tau,'%02d'),'_Level71_Year',...
                num2str(year_read,'%d'),'_240x120_k4.nc');
        elseif(strcmp(opt,'rd'))
            file_input = strcat(path,'nudging_data_UVTQ_3hr/',...
                'ERA5F_Level71_Year',...
                num2str(year_read,'%d'),'_240x120_k4.nc');
        elseif(strcmp(opt,'mlf'))
            file_input = strcat(path,'ML_Results/sEM',num2str(n_modes,'%d'),'F_FreeML_Struct/',...
                'sEM',num2str(n_modes,'%d'),'F_FreeML_Level71_Year',...
                num2str(year_read,'%d'),'_240x120',...
                '_k4_BBNet55_epochs',num2str(epoch,'%d'),'_Train_Tau',num2str(tau,'%02d'),'.nc');
        elseif(strcmp(opt,'mlf_rnu'))
            %file_input = strcat(path,'ML_Results/sEM',num2str(n_modes,'%d'),'F_Rnudged_Tau',num2str(tau,'%02d'),'ML_Struct/',...
            %    'sEM',num2str(n_modes,'%d'),'F_Rnudged_Tau',num2str(tau,'%02d'),'ML_Level71_Year',...
            %    num2str(year_read,'%d'),'_240x120',...
            %    '_k4_BBNet55_epochs',num2str(epoch,'%d'),'.nc');
            file_input = strcat(path,'New_ML_Results/sEM',num2str(n_modes,'%d'),'F_Rnudged_Tau',num2str(tau,'%02d'),'ML_Struct/',...
                'sEM',num2str(n_modes,'%d'),'F_Rnudged_Tau',num2str(tau,'%02d'),'ML_Level71_Year',...
                num2str(year_read,'%d'),'_240x120',...
                '_k4_rsBBNet0_epochs',num2str(epoch,'%d'),'_Train_Tau',num2str(tau,'%02d'),'.nc');
        end
        file_rd = strcat(path,'nudging_data_UVTQ_3hr/',...
            'ERA5F_Level71_Year',...
            num2str(year_read,'%d'),'_240x120_k4.nc');

        data_fullyear = ncread(file_input,variable,[1,1,ntime_start],[n_lon,n_lat,n_day*n_step_per_day]);
        data_rd       = ncread(file_rd   ,variable,[1,1,ntime_start],[n_lon,n_lat,n_day*n_step_per_day]);

        local_mse(:,:,m) = local_mse(:,:,m) + mean((data_fullyear - data_rd).^2,3);
        nn = nn + 1;
    end
    clear data_fullyear;
    clear data_rd;
    
    local_mse(:,:,m) = local_mse(:,:,m)/nn; 
    
    
end
%% store stats
if(strcmp(opt,'cr') || strcmp(opt,'rd') || strcmp(opt,'nu') || strcmp(opt,'rnu'))
    outname = strcat(path_output,'mse_UVTQ_',num2str(n_modes,'%d'),'modes_',opt,'_',...
        num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
        num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
else
    outname = strcat(path_output,'mse_UVTQ_',num2str(n_modes,'%d'),'modes_',opt,'_epoch',num2str(epoch,'%d'),'_',...
        num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
        num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
end
save(outname,'local_mse',...
    'day_start','day_end','year_start','year_end','var_list');


