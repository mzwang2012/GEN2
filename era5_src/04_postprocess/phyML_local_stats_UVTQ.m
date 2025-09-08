clear;
close all;

opt = 'lsdm'; % choose cr, nu, rd, tcf, ml for proessing different types of files
%opt = 'rd'; % choose cr, nu, rd, tcf, ml for proessing different types of files
epoch = 200;

path = '/anvil/projects/x-mth240010/MW_nudging/ERA5/';

if(strcmp(opt,'rd'))
    folder_train = 'train_79_18/';
elseif(strcmp(opt,'cr'))
    folder_train = 'train_79_18_lag040/';
elseif(strcmp(opt,'lsdm'))
    folder_train = 'train_79_18_lag040/sEM500F_LSnudged_FreeML_Struct/';
end

opt_clim_mean = 1; % 1 for adding back climatological mean, 0 for not adding mean
if(opt_clim_mean == 0)
    path_output = 'stats_train_79_18_lag040_fluct/';
elseif(opt_clim_mean == 1)
    path_output = 'stats_train_79_18_lag040/';
else
    disp('opt_clim_mean must be 0 or 1!!!');
    return;
end
file_clim = strcat(path,'PCA_UVTQ_3hr/train_79_18/',...
        'ERA5_Level71_Clim_Mean_Year_1979_2018_240x120_k4.nc');
%file_clim = strcat(path,'PCA_UVTQ_3hr/train_07_14/',...
%        'ERA5_Level71_Clim_Mean_Year_2007_2014_240x120_k4.nc');

n_modes = 500;
tau = 6;
net = 'DM';

n_year_training = 8;
year_start = 1979;
year_end = 2018;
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
local_mean = zeros(n_lon,n_lat,4);
local_std = zeros(n_lon,n_lat,4);
local_skew = zeros(n_lon,n_lat,4);
local_kurt = zeros(n_lon,n_lat,4);
qntl_025 = zeros(n_lon,n_lat,4); % 2.5% quantile
qntl_975 = zeros(n_lon,n_lat,4); % 97.5% quantile

ntime_start = (day_start - 1)*n_step_per_day + 1;
ntime_end = day_end * n_step_per_day;
var_list = ['U','V','T','Q'];

%% compute local statistics
for m = 1:4
    variable = var_list(m);
    % load climatological  mean
    if(opt_clim_mean == 1)
        clim_mean = ncread(file_clim,strcat(variable,'_mean'));
    end
    data_extract = zeros(n_lon,n_lat,n_day*n_step_per_day*n_year_stats);
    nn = 0;
    nlength = n_day*n_step_per_day;
    for year_read = year_start:year_end
        disp(year_read);
        % read netcdf file
        file_input = filename_sEM(opt,path,folder_train,year_read,n_modes,tau,net,epoch);
        data_fullyear = ncread(file_input,variable,[1,1,ntime_start],[n_lon,n_lat,n_day*n_step_per_day]);
        if(opt_clim_mean == 1)
            data_fullyear = data_fullyear + clim_mean(:,:,ntime_start:ntime_end);
        end
        data_extract(:,:,nlength*nn+1:nlength*(nn+1)) = data_fullyear;
        nn = nn + 1;
    end
    clear data_fullyear;
    
    local_mean(:,:,m) = mean(data_extract,3);
    local_std(:,:,m) = std(data_extract,1,3);
    local_skew(:,:,m) = skewness(data_extract,1,3);
    local_kurt(:,:,m) = kurtosis(data_extract,1,3);
    
    %% compute quantiles
    disp('computing quantiles');
    
    for j=1:n_lat
        for i=1:n_lon
            tmp = squeeze(data_extract(i,j,:));
            qntl_025(i,j,m) = quantile(tmp,0.025);
            qntl_975(i,j,m) = quantile(tmp,0.975);
        end
    end
    
end
%% store stats
% if(strcmp(opt,'cr') || strcmp(opt,'rd') || strcmp(opt,'nu') || strcmp(opt,'rnu') || strcmp(opt,'tcf'))
    outname = strcat(path_output,'stats_UVTQ_',num2str(n_modes,'%d'),'modes_',opt,'_',...
        num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
        num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
% else
%     outname = strcat(path_output,'stats_UVTQ_',num2str(n_modes,'%d'),'modes_',opt,'_epoch',num2str(epoch,'%d'),'_',...
%         num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
%         num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
% end
save(outname,'local_mean','local_std','local_skew','local_kurt','qntl_025','qntl_975',...
    'day_start','day_end','year_start','year_end','var_list');


