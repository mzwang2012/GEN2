clear;
close all;

opt_compute_bins = 1; % 1 for computing adaptive bins, 0 for loading bins of RD
n_bins = 300;

opt = 'lsdm'; % choose cr, nu, rd, ml for proessing different types of files
epoch = 200;
folder_train = 'sEM500F_LSnudged_FreeML_Struct/';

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
flag_zero_mean = 0; 

scenario = 'ssp370';
% average the statistics over every 30 years, from 1950 to 2099
year_start = 2090;
year_end = 2099;
n_year_stats = 10;
% parameters for bins

% set to 'historical' if opt == 'rd'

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
    	    file_clim = strcat('pca_global_ens01/MPI_Level71_Clim_Mean_Year_1950_2100_240x120_k4.nc');
        clim_mean = ncread(file_clim,strcat(variable,'_mean'));
    end
    nlength = n_day*n_step_per_day;
    for l = mem_start:mem_end
    for year_read = year_start:year_end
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
        data_fullyear = loaddata_sEM(opt,path_input,folder_train,year_read,variable,param);
        data_fullyear = data_fullyear(:,:,ntime_start:ntime_end);
        if(flag_zero_mean == 1)
            data_fullyear = data_fullyear - mean(data_fullyear,3);
        end
        if(opt_clim_mean == 1)
            data_fullyear = data_fullyear + clim_mean(:,:,ntime_start:ntime_end);
        end
        % initialize bins
        if(year_read == year_start && l == mem_start && opt_compute_bins == 1)
            disp('initializing bins!!!');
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
    end
    end
    clear data_fullyear;
    
end

local_hist = local_hist / n_year_stats / n_ens;
%% store stats
%if(strcmp(opt,'cr') || strcmp(opt,'rd') || strcmp(opt,'nu') || strcmp(opt,'rnu') || strcmp(opt,'dm'))
    outname = strcat(path_output,'localpdf_UVTQ_',scenario,'_',opt,'_',...
        'mem_',num2str(mem_start,'%02d'),'_',num2str(mem_end,'%02d'),'_',...
        num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
        num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
%else
%    outname = strcat(path_output,'localpdf_UVTQ_',num2str(n_modes,'%d'),'modes_',opt,'_epoch',num2str(epoch,'%d'),'_',...
%        'mem_',num2str(mem_start,'%02d'),'_',num2str(mem_end,'%02d'),'_',...
%        num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
%        num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
%end
if(opt_compute_bins == 1)
    save(outname,'local_edges','local_hist',...
        'day_start','day_end','year_start','year_end','var_list');
else
    save(outname,'local_hist',...
        'day_start','day_end','year_start','year_end','var_list');
end


