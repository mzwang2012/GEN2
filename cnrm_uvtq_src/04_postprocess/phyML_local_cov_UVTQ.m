clear;
close all;

opt = 'lsdm'; % choose cr, nu, rd, ml for proessing different types of files
epoch = 200;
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
scenario = 'ssp126';
% average the statistics over every 30 years, from 1950 to 2099
year_start = 2090;
year_end = 2099;
n_year_stats = 10;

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

var_list = ['U','V','T','Q'];
ntime_start = (day_start - 1)*n_step_per_day + 1;
ntime_end = day_end * n_step_per_day;

file_clim = strcat('pca_global_ens01/MPI_Level71_Clim_Mean_Year_1950_2100_240x120_k4.nc');

%% initialization 
for year_stats = year_start:n_year_stats:year_end
    disp(year_stats);
    local_cov = zeros(n_lon,n_lat,4,4);
    local_mean = zeros(n_lon,n_lat,4);
    
    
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
        % compute covariance between different variables
        for j=1:n_lat
            for i=1:n_lon
                cov_tmp = squeeze(data_uvtq(i,j,:,:))' * squeeze(data_uvtq(i,j,:,:));
                local_cov(i,j,:,:) = local_cov(i,j,:,:) + reshape(cov_tmp,[1,1,4,4]);
            end
        end
        local_mean = local_mean + squeeze(mean(data_uvtq,3));
    end
    end
    % average over years
    local_mean = local_mean / n_year_stats / n_ens;
    local_cov = local_cov / n_year_stats / n_ens;
    % subtract mean
    for j=1:n_lat
        for i=1:n_lon
            mean_1d = squeeze(local_mean(i,j,:));
            mean_4x4 = mean_1d * mean_1d';
            local_cov(i,j,:,:) = local_cov(i,j,:,:) - reshape(mean_4x4,[1,1,4,4]);
        end
    end
    %% store stats
    % if(strcmp(opt,'cr') || strcmp(opt,'rd') || strcmp(opt,'nu') || strcmp(opt,'rnu') || strcmp(opt,'dm'))
    outname = strcat(path_output,'local_cov_',scenario,'_',opt,'_',...
        'mem_',num2str(mem_start,'%02d'),'_',num2str(mem_end,'%02d'),'_',...
        num2str(year_stats,'%d'),'_',num2str(year_stats+n_year_stats-1,'%d'),'_',...
        num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
    % else
    %     outname = strcat(path_output,'stats_UVTQ_',scenario,'_',opt,'_epoch',num2str(epoch,'%d'),'_',...
    %         num2str(year_stats,'%d'),'_',num2str(year_stats+n_year_stats-1,'%d'),'_',...
    %         num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
    % end
    save(outname,'local_cov',...
    'day_start','day_end','year_start','year_end','var_list');
    
end
