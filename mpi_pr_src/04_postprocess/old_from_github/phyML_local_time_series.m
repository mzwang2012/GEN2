clear;
close all;

mem_start = 1;
mem_end = 1;
n_ens = mem_end - mem_start + 1;

path_input = '/anvil/scratch/x-mwang8/CMIP6_MPI/';
path_output = 'stats_fluct/';
opt_clim_mean = 0; % 1 for adding back climatological mean, 0 for not adding mean

scenario = 'ssp585';
% average the statistics over every 30 years, from 1950 to 2099
year_start = 2090;
year_end = 2099;
n_years = 10;
nsteps = 365;

 % set to 'historical' if opt == 'rd'
% folder_train = 'sEM500F_FreeML_Struct/';
folder_train = '';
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

i = 179;
j = 21;

data_rd = zeros(n_years*nsteps,4);
data_cr = zeros(n_years*nsteps,4);
data_nu = zeros(n_years*nsteps,4);
data_Rnu = zeros(n_years*nsteps,4);
data_LSnu = zeros(n_years*nsteps,4);
data_dm = zeros(n_years*nsteps,4);
%%

l = mem_start;
for year_read = year_start:year_end
    disp(year_read);
    istart = (year_read - year_start)*nsteps + 1;
    iend   = (year_read - year_start + 1)*nsteps;

 
    for m = 1:4
        variable = var_list(m);
        if(opt_clim_mean == 1)
            file_clim = strcat('pca_global_ens01/MPI_Level71_Clim_Mean_Year_1950_2100_240x120_k4.nc');
            clim_mean = ncread(file_clim,strcat(variable,'_mean'));
        end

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
        opt = 'rd';
        folder_train = '';
        data_fullyear = loaddata_sEM(opt,path_input,folder_train,year_read,variable,param);
        data_fullyear = data_fullyear(:,:,ntime_start:ntime_end);
        if(opt_clim_mean == 1)
            data_fullyear = data_fullyear + clim_mean(:,:,ntime_start:ntime_end);
        end
        data_rd(istart:iend,m) = squeeze(data_fullyear(i,j,:));

        opt = 'cr';
        data_fullyear = loaddata_sEM(opt,path_input,folder_train,year_read,variable,param);
        data_fullyear = data_fullyear(:,:,ntime_start:ntime_end);
        if(opt_clim_mean == 1)
            data_fullyear = data_fullyear + clim_mean(:,:,ntime_start:ntime_end);
        end
        data_cr(istart:iend,m) = squeeze(data_fullyear(i,j,:));

        % opt = 'nu';
        % data_fullyear = loaddata_sEM(opt,path_input,folder_train,year_read,variable,param);
        % data_fullyear = data_fullyear(:,:,ntime_start:ntime_end);
        % if(opt_clim_mean == 1)
        %     data_fullyear = data_fullyear + clim_mean(:,:,ntime_start:ntime_end);
        % end
        % data_nu(istart:iend,m) = squeeze(data_fullyear(i,j,:));

        % opt = 'rnu';
        % data_fullyear = loaddata_sEM(opt,path_input,folder_train,year_read,variable,param);
        % data_fullyear = data_fullyear(:,:,ntime_start:ntime_end);
        % if(opt_clim_mean == 1)
        %     data_fullyear = data_fullyear + clim_mean(:,:,ntime_start:ntime_end);
        % end
        % data_Rnu(istart:iend,m) = squeeze(data_fullyear(i,j,:));

        opt = 'lsnu';
        data_fullyear = loaddata_sEM(opt,path_input,folder_train,year_read,variable,param);
        data_fullyear = data_fullyear(:,:,ntime_start:ntime_end);
        if(opt_clim_mean == 1)
            data_fullyear = data_fullyear + clim_mean(:,:,ntime_start:ntime_end);
        end
        data_LSnu(istart:iend,m) = squeeze(data_fullyear(i,j,:));

        opt = 'dm';
        folder_train = 'sEM500F_LSnudged_FreeML_Struct/';
        data_fullyear = loaddata_sEM(opt,path_input,folder_train,year_read,variable,param);
        data_fullyear = data_fullyear(:,:,ntime_start:ntime_end);
        if(opt_clim_mean == 1)
            data_fullyear = data_fullyear + clim_mean(:,:,ntime_start:ntime_end);
        end
        data_dm(istart:iend,m) = squeeze(data_fullyear(i,j,:));
    end
end
save(strcat('local_time_series_i',num2str(i,'%d'),'_j',num2str(j,'%d'),'.mat'),...
     'data_cr','data_rd','data_LSnu','data_dm','year_start','year_end');
%% plot
%figure;
%plot(data_rd,'b','linewidth',1.2);
%hold on;
%plot(data_cr,'k','linewidth',1.2);
%plot(data_ml,'g','linewidth',1.2);
