%% compute joint PDF at selected locations
clear;
close all;

opt = 'rd'; % choose cr, nu, rd, ml for proessing different types of files
epoch = 200;

n_bins = 300;
opt_compute_bins = 1;

if(strcmp(opt,'lsdm'))
    folder_train = 'sEM500F_LSnudged_FreeML_Struct/';
else
    folder_train = '';
end

mem_start = 1;
mem_end = 10;
n_ens = mem_end - mem_start + 1;

path_input = '/anvil/projects/x-mth240010/MW_nudging/CMIP6_MPI/';


opt_clim_mean = 0; % 1 for adding back climatological mean, 0 for not adding mean
if(opt_clim_mean == 0)
    path_output = 'stats_fluct/';
elseif(opt_clim_mean == 1)
    path_output = 'stats/';
else
    disp('opt_clim_mean must be 0 or 1!!!');
    return;
end
scenario = 'ssp585';
% average the statistics over every 30 years, from 1950 to 2099
year_start = 2080;
year_end = 2099;
n_year_stats = 20;

 % set to 'historical' if opt == 'rd'

%folder_train = '';
param.n_modes = 500;
param.epoch = 200;
param.tau = 6;
param.net = 'test';

% set [day_start,day_end] = [1,365] for full-year stats
% set [day_start,day_end] = [152,243] for summer stats
day_start = 1;
day_end = 365;
n_day = day_end - day_start + 1;
n_step_per_day = 1; % # of time steps per day


n_lon = 192;
n_lat = 96;
param.n_lon = n_lon;
param.n_lat = n_lat;
load('clim_grid.mat');

var_list = ['U','V','T','Q'];
ntime_start = (day_start - 1)*n_step_per_day + 1;
ntime_end = day_end * n_step_per_day;

load('city_coordinates.mat');
city_lon = cell2mat(cities(:, 1));
city_lat = cell2mat(cities(:, 2));
n_idx = length(city_lon);
idx_lon = zeros(n_idx,1);
idx_lat = zeros(n_idx,1);
dlat = abs(lat(2) - lat(1));
dlon = abs(lon(2) - lon(1));
lon(n_lon/2+1:n_lon) = lon(n_lon/2+1:n_lon) - 360;
for k=1:n_idx
    idx_lon(k) = find(abs(lon - city_lon(k)) < dlon/2);
    idx_lat(k) = find(abs(lat - city_lat(k)) < dlat/2);
end



file_clim = strcat('pca_global_ens01/MPI_Level71_Clim_Mean_Year_1950_2100_240x120_k4.nc');

%% initialization 
for year_stats = year_start:n_year_stats:year_end
    disp(year_stats);
    local_hist_UV = zeros(n_bins,n_bins,n_idx);
    local_hist_TQ = zeros(n_bins,n_bins,n_idx);
    local_edges_U = zeros(n_bins+1,n_idx);
    local_edges_V = zeros(n_bins+1,n_idx);
    local_edges_T = zeros(n_bins+1,n_idx);
    local_edges_Q = zeros(n_bins+1,n_idx);
    
    
    %% compute local statistics
    for l = mem_start:mem_end
    for year_read = year_stats:year_stats+n_year_stats-1
        nlength = n_day*n_step_per_day;
        data_uvtq = zeros(n_lon,n_lat,nlength,4);

        for m = 1:4
            variable = var_list(m);
            disp([variable,'   ',num2str(year_read,'%d')]);
            % set scenario string
            if(year_read < 2015)
                param.scenario = upper('ssp585');
            else
                param.scenario = upper(scenario);
            end
            % set member string
            param.member = l;
            % read netcdf file
            data_uvtq(:,:,:,m) = loaddata_sEM(opt,path_input,folder_train,year_read,variable,param);
            data_uvtq(:,:,:,m) = data_uvtq(:,:,ntime_start:ntime_end,m);
            if(opt_clim_mean == 1)
                clim_mean = ncread(file_clim,strcat(variable,'_mean'));
                data_uvtq(:,:,:,m) = data_uvtq(:,:,:,m) + clim_mean(:,:,ntime_start:ntime_end);
            end
        end
        % initialize bins
        if(year_read == year_stats && l == mem_start && opt_compute_bins == 1)
            disp('initializing bins!!!');
            local_min = squeeze(min(data_uvtq,[],3));
            local_max = squeeze(max(data_uvtq,[],3));
            local_range = local_max - local_min;
            local_min = local_min - 0.1*local_range;
            local_max = local_max + 0.2*local_range;

            for ii = 1:n_idx
                local_edges_U(:,ii) = linspace(local_min(idx_lon(ii),idx_lat(ii),1),local_max(idx_lon(ii),idx_lat(ii),1),n_bins+1)';
                local_edges_V(:,ii) = linspace(local_min(idx_lon(ii),idx_lat(ii),2),local_max(idx_lon(ii),idx_lat(ii),2),n_bins+1)';
                local_edges_T(:,ii) = linspace(local_min(idx_lon(ii),idx_lat(ii),3),local_max(idx_lon(ii),idx_lat(ii),3),n_bins+1)';
                local_edges_Q(:,ii) = linspace(local_min(idx_lon(ii),idx_lat(ii),4),local_max(idx_lon(ii),idx_lat(ii),4),n_bins+1)';
            end

        end

        % compute covariance between different variables
        for ii = 1:n_idx
            data_slice = squeeze(data_uvtq(idx_lon(ii),idx_lat(ii),:,:));
            tmp = histcounts2(data_slice(:,1),data_slice(:,2),local_edges_U(:,ii),local_edges_V(:,ii),'normalization','pdf');
            local_hist_UV(:,:,ii) = local_hist_UV(:,:,ii) + tmp;
            tmp = histcounts2(data_slice(:,3),data_slice(:,4),local_edges_T(:,ii),local_edges_Q(:,ii),'normalization','pdf');
            local_hist_TQ(:,:,ii) = local_hist_UV(:,:,ii) + tmp;
        end
    end
    end
    % average over years
    local_hist_UV = local_hist_UV / n_year_stats / n_ens;
    local_hist_TQ = local_hist_TQ / n_year_stats / n_ens;

    %% store stats
    % if(strcmp(opt,'cr') || strcmp(opt,'rd') || strcmp(opt,'nu') || strcmp(opt,'rnu') || strcmp(opt,'dm'))
    outname = strcat(path_output,'jointpdf_',scenario,'_',opt,'_',...
        'mem_',num2str(mem_start,'%02d'),'_',num2str(mem_end,'%02d'),'_',...
        num2str(year_stats,'%d'),'_',num2str(year_stats+n_year_stats-1,'%d'),'_',...
        num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
    % else
    %     outname = strcat(path_output,'stats_UVTQ_',scenario,'_',opt,'_epoch',num2str(epoch,'%d'),'_',...
    %         num2str(year_stats,'%d'),'_',num2str(year_stats+n_year_stats-1,'%d'),'_',...
    %         num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
    % end
    save(outname,'local_hist_UV','local_hist_TQ',...
    'local_edges_U','local_edges_V','local_edges_T','local_edges_Q',...
    'day_start','day_end','year_start','year_end','var_list','idx_lon','idx_lat','cities');
    
end
