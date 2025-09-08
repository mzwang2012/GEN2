clear;
close all;

opt = 'lsdm'; % choose cr, nu, rd, ml for proessing different types of files
flag_zero_mean = 0;
path = '/anvil/projects/x-mth240010/MW_nudging/ERA5/';

if(strcmp(opt,'rd'))
    folder_train = 'train_79_18/';
elseif(strcmp(opt,'cr'))
    folder_train = 'train_79_18_lag040/';
elseif(strcmp(opt,'lsdm'))
    folder_train = 'train_79_18_lag040/sEM500F_LSnudged_FreeML_Struct/';
end

opt_clim_mean = 0; % 1 for adding back climatological mean, 0 for not adding mean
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

opt_compute_bins = 1; % 1 for computing adaptive bins, 0 for loading bins of RD
net = 'test';

n_modes = 500;
epoch = 200;
n_bins = 300;
tau = 6;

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
if(opt_compute_bins == 1)
    local_edges = zeros(n_bins+1,n_lon,n_lat,4);
else
    load('stats/localpdf_UVTQ_500modes_rd_2007_2014_1_365.mat','local_edges');
end
local_hist = zeros(n_bins,n_lon,n_lat,4);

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
    nn = 0;
    nlength = n_day*n_step_per_day;
    for year_read = year_start:year_end
        disp(year_read);
        % read netcdf file
        file_input = filename_sEM(opt,path,folder_train,year_read,n_modes,tau,net,epoch);
        data_fullyear = ncread(file_input,variable,[1,1,ntime_start],[n_lon,n_lat,n_day*n_step_per_day]);
        if(flag_zero_mean == 1)
            data_fullyear = data_fullyear - mean(data_fullyear,3);
        end
        if(opt_clim_mean == 1)
            data_fullyear = data_fullyear + clim_mean(:,:,ntime_start:ntime_end);
        end
        % initialize bins
        if(year_read == year_start && opt_compute_bins == 1)
            local_min = min(data_fullyear,[],3);
            local_max = max(data_fullyear,[],3);
            local_range = local_max - local_min;
            local_min = local_min - 0.1*local_range;
            local_max = local_max + 0.2*local_range;
            for j=1:n_lat
                for i=1:n_lon
		            %local_edges(:,i,j,m) = linspace(local_mean(i,j)-5*local_std(i,j),local_mean(i,j)+5*local_std(i,j),n_bins+1)';
		            local_edges(:,i,j,m) = linspace(local_min(i,j),local_max(i,j),n_bins+1)';
                end
            end
        end
        for j=1:n_lat
            for i=1:n_lon
	        tmp = histcounts(squeeze(data_fullyear(i,j,:)),local_edges(:,i,j,m),'normalization','pdf');
                local_hist(:,i,j,m) = local_hist(:,i,j,m) + tmp';
            end
        end
        nn = nn + 1;
    end
    clear data_fullyear;
    
end

local_hist = local_hist / n_year_stats;
%% store stats
% if(strcmp(opt,'cr') || strcmp(opt,'rd') || strcmp(opt,'nu') || strcmp(opt,'rnu'))
    outname = strcat(path_output,'localpdf_UVTQ_',num2str(n_modes,'%d'),'modes_',opt,'_',...
        num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
        num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
% else
%     outname = strcat(path_output,'localpdf_UVTQ_',num2str(n_modes,'%d'),'modes_',opt,'_epoch',num2str(epoch,'%d'),'_',...
%         num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
%         num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
% end
if(opt_compute_bins == 1)
    save(outname,'local_edges','local_hist',...
        'day_start','day_end','year_start','year_end','var_list');
else
    save(outname,'local_hist',...
        'day_start','day_end','year_start','year_end','var_list');
end


