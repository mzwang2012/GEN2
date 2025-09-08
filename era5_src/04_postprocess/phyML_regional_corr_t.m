clear;
close all;

opt = 'mlf'; % choose cr, nu, rd, tcf, ml for proessing different types of files
epoch = 900;

path = '/anvil/projects/x-mth240010/MW_nudging/ERA5/';
opt_clim_mean = 0; % 1 for adding back climatological mean, 0 for not adding mean

n_modes = 500;
tau = 6;
path_output = 'stats/BBNet55/tau6/';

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

nsub_lon = n_lon/5;
nsub_lat = n_lat/5;

%% initialization 
local_mean = zeros(n_lon,n_lat,4);
local_std = zeros(n_lon,n_lat,4);
qntl_025 = zeros(n_lon,n_lat,4); % 2.5% quantile
qntl_975 = zeros(n_lon,n_lat,4); % 97.5% quantile

ntime_start = (day_start - 1)*n_step_per_day + 1;
ntime_end = day_end * n_step_per_day;
var_list = ['U','V','T','Q'];

%% compute local statistics
uvtq_corr = zeros(8*15,5,5,4);
for m = 1:4
    variable = var_list(m);
    % load climatological  mean
    if(opt_clim_mean == 1)
        file_clim = strcat(path,'PCA_UVTQ_3hr/',...
        'ERA5_Level71_Clim_Mean_Year_2007_2014_240x120_k4.nc');
        clim_mean = ncread(file_clim,strcat(variable,'_mean'));
    end
    data_extract = zeros(n_lon,n_lat,n_day*n_step_per_day*n_year_stats);
    nn = 0;
    nlength = n_day*n_step_per_day;
    for year_read = year_start:year_end
        disp(year_read);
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
                'sEM',num2str(n_modes,'%d'),'F_Nudged_Tau',num2str(tau,'%d'),'_Level71_Year',...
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
            file_input = strcat(path,'ML_Results/sEM',num2str(n_modes,'%d'),'F_Rnudged_Tau',num2str(tau,'%02d'),'ML_Struct/',...
                'sEM',num2str(n_modes,'%d'),'F_Rnudged_Tau',num2str(tau,'%02d'),'ML_Level71_Year',...
                num2str(year_read,'%d'),'_240x120',...
                '_k4_BBNet55_epochs',num2str(epoch,'%d'),'.nc');
        end
        data_fullyear = ncread(file_input,variable,[1,1,ntime_start],[n_lon,n_lat,n_day*n_step_per_day]);
        if(opt_clim_mean == 1)
            data_fullyear = data_fullyear + clim_mean(:,:,ntime_start:ntime_end);
        end
        for j=1:5
            jstart = (j-1)*nsub_lat + 1;
            jend = j*nsub_lat;
            for i=1:5
                istart = (i-1)*nsub_lon + 1;
                iend = i*nsub_lon;
                for jj=jstart:jend
                    for ii=istart:iend
                        corr_tmp = xcorr(squeeze(data_fullyear(ii,jj,:)),'coeff');
                        mid = floor(length(corr_tmp)/2) + 1;
                        uvtq_corr(:,i,j,m) = uvtq_corr(:,i,j,m) + corr_tmp(mid:mid+8*15-1);
                    end
                end
            end
        end
        nn = nn + 1;
    end
    clear data_fullyear;
end
uvtq_corr = uvtq_corr / nsub_lon / nsub_lat / n_year_stats;

%% store stats
if(strcmp(opt,'cr') || strcmp(opt,'rd') || strcmp(opt,'nu') || strcmp(opt,'rnu') || strcmp(opt,'tcf'))
    outname = strcat(path_output,'corrt_UVTQ_',num2str(n_modes,'%d'),'modes_',opt,'_',...
        num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
        num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
else
    outname = strcat(path_output,'corrt_UVTQ_',num2str(n_modes,'%d'),'modes_',opt,'_epoch',num2str(epoch,'%d'),'_',...
        num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
        num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
end
save(outname,'uvtq_corr',...
    'day_start','day_end','year_start','year_end','var_list');
