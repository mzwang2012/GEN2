%% Compute local statistics (mean, std, skewness, kurtosis, quantiles)
% for U, V, T, Q variables
clearvars -except opt scenario;
close all;

% Load shared parameters
run('input_params.m');

% Data type to process:
%   'rd'   - reference (reanalysis-driven) data
%   'cr'   - free-running data
%   'rnu'  - spectrally-corrected nudged data
%   'lsnu' - local mean-scale nudged data
%   'lqnu' - local mean-scale + Q nudged data
%   'lsdm' - large-scale diffusion model data (ML-generated)
if ~exist('opt','var'); opt = 'cr'; end

%% Derived quantities
n_ens = mem_end - mem_start + 1;
n_var = length(var_list);
n_day = day_end - day_start + 1;
n_step_per_day = 1;

% Grid dimensions from grid file
load(grid_file);
n_lon = length(lon);
n_lat = length(lat);

ntime_start = (day_start - 1)*n_step_per_day + 1;
ntime_end = day_end * n_step_per_day;

if ~exist(path_output, 'dir')
    mkdir(path_output);
end

% Pack param struct for loaddata_sEM
param.tau = tau;

%% Compute statistics
for year_stats = year_start:n_year_stats:year_end
    disp(year_stats);
    local_mean = zeros(n_lon, n_lat, n_var);
    local_std  = zeros(n_lon, n_lat, n_var);
    local_skew = zeros(n_lon, n_lat, n_var);
    local_kurt = zeros(n_lon, n_lat, n_var);
    qntl_025   = zeros(n_lon, n_lat, n_var);
    qntl_900   = zeros(n_lon, n_lat, n_var);
    qntl_975   = zeros(n_lon, n_lat, n_var);

    for m = 1:n_var
        variable = var_list(m);

        if(opt_clim_mean == 1)
            clim_mean = ncread(file_clim, strcat(variable, '_mean'));
        end

        data_extract = zeros(n_lon, n_lat, n_day*n_step_per_day*n_year_stats*n_ens);
        nn = 0;
        nlength = n_day * n_step_per_day;

        for l = mem_start:mem_end
            for year_read = year_stats:year_stats+n_year_stats-1
                disp([variable, '   ', num2str(year_read,'%d')]);

                if(year_read < 2015)
                    param.scenario = upper('ssp585');
                else
                    param.scenario = upper(scenario);
                end
                param.member = l;

                data_fullyear = loaddata_sEM(opt, folder_parent, folder_dm, year_read, variable, param);
                data_fullyear = data_fullyear(:,:,ntime_start:ntime_end);

                if(opt_clim_mean == 1)
                    data_fullyear = data_fullyear + clim_mean(:,:,ntime_start:ntime_end);
                end

                data_extract(:,:,nlength*nn+1:nlength*(nn+1)) = data_fullyear;
                nn = nn + 1;
            end
        end
        clear data_fullyear;

        local_mean(:,:,m) = mean(data_extract, 3);
        local_std(:,:,m)  = std(data_extract, 1, 3);
        local_skew(:,:,m) = skewness(data_extract, 1, 3);
        local_kurt(:,:,m) = kurtosis(data_extract, 1, 3);

        disp('computing quantiles');
        for j = 1:n_lat
            for i = 1:n_lon
                tmp = squeeze(data_extract(i,j,:));
                qntl_025(i,j,m) = quantile(tmp, 0.025);
                qntl_900(i,j,m) = quantile(tmp, 0.900);
                qntl_975(i,j,m) = quantile(tmp, 0.975);
            end
        end

    end

    %% Save statistics
    outname = strcat(path_output, 'stats_UVTQ_', scenario, '_', opt, '_', ...
        'mem_', num2str(mem_start,'%02d'), '_', num2str(mem_end,'%02d'), '_', ...
        num2str(year_stats,'%d'), '_', num2str(year_stats+n_year_stats-1,'%d'), '_', ...
        num2str(day_start,'%d'), '_', num2str(day_end), '.mat');
    save(outname, 'local_mean', 'local_std', 'local_skew', 'local_kurt', ...
        'qntl_025', 'qntl_975', ...
        'day_start', 'day_end', 'year_start', 'year_end', 'var_list');

end
