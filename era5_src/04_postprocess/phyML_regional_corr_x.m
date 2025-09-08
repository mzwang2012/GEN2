clear;
close all;

opt = 'lsdm'; % choose cr, nu, rd, tcf, ml for proessing different types of files
epoch = 200;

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

% location where we compute two-point correlation
n_lon = 240;
n_lat = 120;
load('city_coordinates.mat');
city_lon = cell2mat(cities(:, 1));
city_lat = cell2mat(cities(:, 2));
n_idx = length(city_lon);
idx_lon = zeros(n_idx,1);
idx_lat = zeros(n_idx,1);
load('clim_grid.mat');
lon = lon_struct(:,1);
lat = lat_struct(1,:)';
for k=1:n_idx
    idx_lon(k) = find(abs(lon - city_lon(k)) < 0.750);
    idx_lat(k) = find(abs(lat - city_lat(k)) < 0.750);
end

% idx_lon = 24:48:240;
% idx_lat = 12:24:120;
% n_idx = length(idx_lon)*length(idx_lat);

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
uvtq_corr_x = zeros(n_lon,n_lat,n_idx,4);
uvtq_var_x = zeros(n_lon,n_lat,4);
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
        % ii = 1;
        % for j=1:length(idx_lat)
        %     for i=1:length(idx_lon)
        %         uvtq_corr_x(:,:,ii,m) = uvtq_corr_x(:,:,ii,m) + ...
        %                            mean(data_fullyear.* data_fullyear(idx_lon(i),idx_lat(j),:),3);
        %         ii = ii + 1;
        %     end
        % end
        for ii = 1:n_idx
            uvtq_corr_x(:,:,ii,m) = uvtq_corr_x(:,:,ii,m) + ...
                                    mean(data_fullyear.* data_fullyear(idx_lon(ii),idx_lat(ii),:),3);
        end
        uvtq_var_x(:,:,m) = uvtq_var_x(:,:,m) + mean(data_fullyear.^2,3);
        nn = nn + 1;
    end
    clear data_fullyear;
end
uvtq_corr_x = uvtq_corr_x / n_year_stats;
uvtq_var_x = uvtq_var_x / n_year_stats;

%% store stats
% if(strcmp(opt,'cr') || strcmp(opt,'rd') || strcmp(opt,'nu') || strcmp(opt,'rnu') || strcmp(opt,'tcf'))
    outname = strcat(path_output,'corrx_city_UVTQ_',num2str(n_modes,'%d'),'modes_',opt,'_',...
        num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
        num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
% else
%     outname = strcat(path_output,'corrx_city_UVTQ_',num2str(n_modes,'%d'),'modes_',opt,'_epoch',num2str(epoch,'%d'),'_',...
%         num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
%         num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
% end
save(outname,'uvtq_corr_x','uvtq_var_x',...
    'day_start','day_end','year_start','year_end','var_list','idx_lon','idx_lat','cities');
