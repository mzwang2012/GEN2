clear;
close all;

opt = 'rd'; % choose cr, nu, rd, ml for proessing different types of files
epoch = 200;
% folder_train = 'sEM500F_LSnudged_FreeML_Struct/';
folder_train = '';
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
year_start = 1950;
year_end = 2099;
n_year_stats = 150;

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

%% initialization 
for year_stats = year_start:n_year_stats:year_end
    disp(year_stats);


    spectra_cities = zeros(n_day,n_idx,4);
    
    %% compute local statistics
    for m = 1:4
        variable = var_list(m);
        % load climatological  mean
        if(opt_clim_mean == 1)
    	    file_clim = strcat('pca_global_ens01/MPI_Level71_Clim_Mean_Year_1950_2100_240x120_k4.nc');
            clim_mean = ncread(file_clim,strcat(variable,'_mean'));
        end
        data_extract = zeros(n_lon,n_lat,n_day*n_step_per_day*n_year_stats*n_ens);
        
        nlength = n_day*n_step_per_day;
        for l = mem_start:mem_end
            nn = 0;
            for year_read = year_stats:year_stats+n_year_stats-1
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
                if(opt_clim_mean == 1)
                    data_fullyear = data_fullyear + clim_mean(:,:,ntime_start:ntime_end);
                end
                for ii = 1:n_idx
                    spectrum_tmp = abs(fft(squeeze(data_fullyear(idx_lon(ii),idx_lat(ii),:)))).^2;
                    spectra_cities(:,ii,m) = spectra_cities(:,ii,m) + spectrum_tmp;
                end
                nn = nn + 1;
            end
        end
        clear data_fullyear;
    end
    spectra_cities = sqrt(spectra_cities / n_year_stats / n_ens) / n_day;
    frequency = ((1:n_day) - 1)/n_day;
    freq_unit = '1/day';
    
    %% store stats
    % if(strcmp(opt,'cr') || strcmp(opt,'rd') || strcmp(opt,'nu') || strcmp(opt,'rnu') || strcmp(opt,'dm'))
    outname = strcat(path_output,'spectra_cities_',scenario,'_',opt,'_',...
        'mem_',num2str(mem_start,'%02d'),'_',num2str(mem_end,'%02d'),'_',...
        num2str(year_stats,'%d'),'_',num2str(year_stats+n_year_stats-1,'%d'),'_',...
        num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
    % else
    %     outname = strcat(path_output,'stats_UVTQ_',scenario,'_',opt,'_epoch',num2str(epoch,'%d'),'_',...
    %         num2str(year_stats,'%d'),'_',num2str(year_stats+n_year_stats-1,'%d'),'_',...
    %         num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
    % end
    save(outname,'spectra_cities','frequency','freq_unit',...
        'day_start','day_end','year_start','year_end','var_list','idx_lon','idx_lat','cities');
    
end
