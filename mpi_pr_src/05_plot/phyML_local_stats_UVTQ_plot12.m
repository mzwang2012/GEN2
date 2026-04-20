clear;
close all;

path_output = '../../mpi_pr_data/stats_fluct/500modes/';
file_grid = '../../mpi_pr_data/clim_grid.mat';

% opt = 'pnu';
opt = 'lsdm';
scenario = 'ssp585';
flag_zeromean = 0; % set = 1 to enforce mean = 0 for ML results
flag_print = 1; % set = 1 to save figure as jpg files
flag_load_cmax = 0; % set = 1 to read saved color ranges

mem_start = 1;
mem_end = 5;

n_modes = 500;

year_start = 2090;
n_year_stats = 10;
year_end = year_start + n_year_stats - 1;

% set [day_start,day_end] = [1,365] for full-year stats
% set [day_start,day_end] = [152,243] for summer stats
day_start = 1;
day_end = 365;
n_day = day_end - day_start + 1;
n_step_per_day = 1; % # of time steps per day


load(file_grid);

n_lon = length(lon);
n_lat = length(lat);


load('coastlines.mat');

%% load stats
% RD
filename = strcat(path_output,'stats_UVTQ_',scenario,'_rd_',...
        'mem_',num2str(mem_start,'%02d'),'_',num2str(mem_end,'%02d'),'_',...
        num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
        num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
load(filename,'local_mean','local_std','qntl_975','qntl_025');
local_mean = circshift(local_mean,n_lon/2,1);
local_std = circshift(local_std,n_lon/2,1);
qntl_975 = circshift(qntl_975,n_lon/2,1);
qntl_025 = circshift(qntl_025,n_lon/2,1);
mean_rd = local_mean;
std_rd = local_std;
qntl_975_rd = qntl_975;
qntl_025_rd = qntl_025;

% E
filename = strcat(path_output,'stats_UVTQ_',scenario,'_cr_',...
            'mem_',num2str(mem_start,'%02d'),'_',num2str(mem_end,'%02d'),'_',...
           num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
           num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
load(filename,'local_mean','local_std','qntl_975','qntl_025');
local_mean = circshift(local_mean,n_lon/2,1);
local_std = circshift(local_std,n_lon/2,1);
qntl_975 = circshift(qntl_975,n_lon/2,1);
qntl_025 = circshift(qntl_025,n_lon/2,1);
mean_cr = local_mean;
std_cr = local_std;
qntl_975_cr = qntl_975;
qntl_025_cr = qntl_025;

% ML
% mem_start = 2;
% mem_end = mem_start;
filename = strcat(path_output,'stats_UVTQ_',scenario,'_',opt,'_',...
    'mem_',num2str(mem_start,'%02d'),'_',num2str(mem_end,'%02d'),'_',...
    num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
    num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
load(filename,'local_mean','local_std','qntl_975','qntl_025');
local_mean = circshift(local_mean,n_lon/2,1);
local_std = circshift(local_std,n_lon/2,1);
qntl_975 = circshift(qntl_975,n_lon/2,1);
qntl_025 = circshift(qntl_025,n_lon/2,1);
mean_ml = local_mean;
if(flag_zeromean == 1)
    load('stats/mean_clim.mat');
    mean_ml = mean_clim;
end
std_ml = local_std;
qntl_975_ml = qntl_975;
qntl_025_ml = qntl_025;

%% compute error
S2_vec = sin((90 - lat)/180*pi);
S2_mat = repmat(reshape(S2_vec,[1,n_lat]),[n_lon,1]);
err_mean_cr = sqrt(mean((mean_cr - mean_rd).^2.*S2_mat,[1,2]));
err_mean_ml = sqrt(mean((mean_ml - mean_rd).^2.*S2_mat,[1,2]));
err_std_cr = sqrt(mean((std_cr - std_rd).^2.*S2_mat,[1,2]));
err_std_ml = sqrt(mean((std_ml - std_rd).^2.*S2_mat,[1,2]));
err_qntl_975_cr = sqrt(mean((qntl_975_cr - qntl_975_rd).^2.*S2_mat,[1,2]));
err_qntl_975_ml = sqrt(mean((qntl_975_ml - qntl_975_rd).^2.*S2_mat,[1,2]));

max_mean_rd = max(mean_rd,[],[1,2]);
max_std_rd = max(std_rd,[],[1,2]);
max_qntl_rd = max(qntl_975_rd,[],[1,2]);
min_mean_rd = min(mean_rd,[],[1,2]);
min_std_rd = min(std_rd,[],[1,2]);
min_qntl_rd = min(qntl_975_rd,[],[1,2]);
max_err_mean_cr = max(abs(mean_cr - mean_rd),[],[1,2]);
max_err_std_cr = max(abs(std_cr - std_rd),[],[1,2]);
max_err_qntl_cr = max(abs(qntl_975_ml - qntl_975_rd),[],[1,2]);
if(flag_load_cmax == 1)
    load('cmax_tmp.mat');
else
    save('cmax_tmp.mat',...
        'max_err_mean_cr','max_err_std_cr','max_err_qntl_cr',...
        'max_mean_rd','max_std_rd','max_qntl_rd',...
        'min_mean_rd','min_std_rd','min_qntl_rd');
end

%% local mean, R (precipitation)
units = 'mm/day';
lon_plot = [lon(n_lon/2+1:n_lon)-360;lon(1:n_lon/2)];
formattedDate = datestr(datetime('today'), 'yymmdd');
figure;

h1 = subplot(3,1,1);
contourf(lon_plot,lat,mean_rd',20,'linestyle','none');
hold on;
plot(coastlon,coastlat,'color','k');
colorbar;
colormap(h1,jet);
caxis([min_mean_rd,max_mean_rd])
axis([-180 180 -90 90]);
set(gca,'fontsize',10,'TickLabelInterpreter', 'latex');
title('RD, R');

h2 = subplot(3,1,2);
error_cr = mean_cr - mean_rd;
contourf(lon_plot,lat,error_cr',20,'linestyle','none');
hold on;
plot(coastlon,coastlat,'color','k');
colorbar;
colormap(h2,redblue);
caxis(h2,[-max_err_mean_cr,max_err_mean_cr]);
axis([-180 180 -90 90]);
set(gca,'fontsize',10,'TickLabelInterpreter', 'latex');
title(['sEM - RD, RMSE:',num2str(err_mean_cr,'%.2f'),units]);

h3 = subplot(3,1,3);
error_ml = mean_ml - mean_rd;
contourf(lon_plot,lat,error_ml',20,'linestyle','none');
hold on;
plot(coastlon,coastlat,'color','k');
colorbar;
colormap(h3,redblue);
caxis(h3,[-max_err_mean_cr,max_err_mean_cr]);
axis([-180 180 -90 90]);
set(gca,'fontsize',10,'TickLabelInterpreter', 'latex');
title(['ML(sEM) - RD, RMSE:',num2str(err_mean_ml,'%.2f'),units]);

set(gcf,'Units','inches',...
    'Position',[1 1 10 8]);
sgtitle(['mean,  ',num2str(year_start,'%d'),'-',num2str(year_end,'%d')]);
% save as jpg
if(flag_print == 1)
    outname = strcat('mean_',opt,'_',scenario,'_',...
    'mem_',num2str(mem_start,'%02d'),'_',num2str(mem_end,'%02d'),'_',...
    num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
    num2str(day_start,'%d'),'_',num2str(day_end));
    print(outname,'-djpeg','-r300');
    close;
end

%% local std, R (precipitation)
figure;

h1 = subplot(3,1,1);
contourf(lon_plot,lat,std_rd',20,'linestyle','none');
hold on;
plot(coastlon,coastlat,'color','k');
colorbar;
colormap(h1,jet);
axis([-180 180 -90 90]);
caxis([min_std_rd,max_std_rd])
set(gca,'fontsize',10,'TickLabelInterpreter', 'latex');
title('RD, R');

h2 = subplot(3,1,2);
error_cr = std_cr - std_rd;
contourf(lon_plot,lat,error_cr',20,'linestyle','none');
hold on;
plot(coastlon,coastlat,'color','k');
colorbar;
colormap(h2,redblue);
caxis(h2,[-max_err_std_cr,max_err_std_cr]);
axis([-180 180 -90 90]);
set(gca,'fontsize',10,'TickLabelInterpreter', 'latex');
title(['sEM - RD, RMSE:',num2str(err_std_cr,'%.2f'),units]);

h3 = subplot(3,1,3);
error_ml = std_ml - std_rd;
contourf(lon_plot,lat,error_ml',20,'linestyle','none');
hold on;
plot(coastlon,coastlat,'color','k');
colorbar;
colormap(h3,redblue);
caxis(h3,[-max_err_std_cr,max_err_std_cr]);
axis([-180 180 -90 90]);
set(gca,'fontsize',10,'TickLabelInterpreter', 'latex');
title(['ML(sEM) - RD, RMSE:',num2str(err_std_ml,'%.2f'),units]);

set(gcf,'Units','inches',...
    'Position',[1 1 10 8]);
sgtitle(['std,  ',num2str(year_start,'%d'),'-',num2str(year_end,'%d')]);
% save as jpg
if(flag_print == 1)
    outname = strcat('std_',opt,'_',scenario,'_',...
    'mem_',num2str(mem_start,'%02d'),'_',num2str(mem_end,'%02d'),'_',...
    num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
    num2str(day_start,'%d'),'_',num2str(day_end));
    print(outname,'-djpeg','-r300');
    close;
end


%% local 97.5% quantile, R (precipitation)
figure;

h1 = subplot(3,1,1);
contourf(lon_plot,lat,qntl_975_rd',20,'linestyle','none');
hold on;
plot(coastlon,coastlat,'color','k');
colorbar;
colormap(h1,jet);
caxis([min_qntl_rd,max_qntl_rd])
axis([-180 180 -90 90]);
set(gca,'fontsize',10,'TickLabelInterpreter', 'latex');
title('RD, R');

h2 = subplot(3,1,2);
error_cr = qntl_975_cr - qntl_975_rd;
contourf(lon_plot,lat,error_cr',20,'linestyle','none');
hold on;
plot(coastlon,coastlat,'color','k');
colorbar;
colormap(h2,redblue);
caxis(h2,[-max_err_qntl_cr,max_err_qntl_cr]);
axis([-180 180 -90 90]);
set(gca,'fontsize',10,'TickLabelInterpreter', 'latex');
title(['sEM - RD, RMSE:',num2str(err_qntl_975_cr,'%.2f'),units]);

h3 = subplot(3,1,3);
error_ml = qntl_975_ml - qntl_975_rd;
contourf(lon_plot,lat,error_ml',20,'linestyle','none');
hold on;
plot(coastlon,coastlat,'color','k');
colorbar;
colormap(h3,redblue);
caxis(h3,[-max_err_qntl_cr,max_err_qntl_cr]);
axis([-180 180 -90 90]);
set(gca,'fontsize',10,'TickLabelInterpreter', 'latex');
title(['ML(sEM) - RD, RMSE:',num2str(err_qntl_975_ml,'%.2f'),units]);

set(gcf,'Units','inches',...
    'Position',[1 1 10 8]);
sgtitle(['97.5% quantile, ',num2str(year_start,'%d'),'-',num2str(year_end,'%d')]);
% save as jpg
if(flag_print == 1)
    outname = strcat('qntl975_',opt,'_',scenario,'_',...
    'mem_',num2str(mem_start,'%02d'),'_',num2str(mem_end,'%02d'),'_',...
    num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
    num2str(day_start,'%d'),'_',num2str(day_end));
    print(outname,'-djpeg','-r300');
    close;
end
