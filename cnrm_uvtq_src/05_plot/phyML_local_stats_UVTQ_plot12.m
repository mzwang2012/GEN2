clear;
close all;

path_output = '../../mpi_uvtq_data/stats_fluct/';
file_grid = '../../mpi_uvtq_data/clim_grid.mat';
path_figs = '../../mpi_uvtq_figs/';

% opt = 'pnu';
opt = 'lsdm';
scenario = 'ssp126';
tau = 6;  % nudging timescale (hours): 6, 24, or 96
flag_zeromean = 0; % set = 1 to enforce mean = 0 for ML results
flag_print = 1; % set = 1 to save figure as jpg files
flag_load_cmax = 0; % set = 1 to read saved color ranges

mem_start = 1;
mem_end = 1;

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

% lsdm files live in tauXX/ subfolders when tau != 6
if tau == 6
    path_lsdm = path_output;
else
    path_lsdm = strcat(path_output, 'tau', num2str(tau,'%02d'), '/');
end

if ~exist(path_figs, 'dir')
    mkdir(path_figs);
end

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
filename = strcat(path_lsdm,'stats_UVTQ_',scenario,'_',opt,'_',...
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

% ML with Rnudged as input
% filename = strcat(path_output,'stats_UVTQ_',num2str(n_modes,'%d'),'modes_nu_',...
%     num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
%     num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
% load(filename,'local_mean','local_std','qntl_975','qntl_025');
% mean_mlRnu = local_mean;
% std_mlRnu = local_std;
% qntl_975_mlRnu = qntl_975;
% qntl_025_mlRnu = qntl_025;

%% change the unit of humidity to g/kg
mean_rd(:,:,4) = mean_rd(:,:,4)*1e3;
mean_cr(:,:,4) = mean_cr(:,:,4)*1e3;
mean_ml(:,:,4) = mean_ml(:,:,4)*1e3;

std_rd(:,:,4) = std_rd(:,:,4)*1e3;
std_cr(:,:,4) = std_cr(:,:,4)*1e3;
std_ml(:,:,4) = std_ml(:,:,4)*1e3;

qntl_025_rd(:,:,4) = qntl_025_rd(:,:,4)*1e3;
qntl_025_cr(:,:,4) = qntl_025_cr(:,:,4)*1e3;
qntl_025_ml(:,:,4) = qntl_025_ml(:,:,4)*1e3;

qntl_975_rd(:,:,4) = qntl_975_rd(:,:,4)*1e3;
qntl_975_cr(:,:,4) = qntl_975_cr(:,:,4)*1e3;
qntl_975_ml(:,:,4) = qntl_975_ml(:,:,4)*1e3;

% mean_mlRnu(:,:,4) = mean_mlRnu(:,:,4)*1e3;
% std_mlRnu(:,:,4) = std_mlRnu(:,:,4)*1e3;
% qntl_025_mlRnu(:,:,4) = qntl_025_mlRnu(:,:,4)*1e3;
% qntl_975_mlRnu(:,:,4) = qntl_975_mlRnu(:,:,4)*1e3;

%% compute error
S2_vec = sin((90 - lat)/180*pi);
S2_mat = repmat(reshape(S2_vec,[1,n_lat]),[n_lon,1]);
err_mean_cr = squeeze(sqrt(mean((mean_cr - mean_rd).^2.*S2_mat,[1,2])));
err_mean_ml = squeeze(sqrt(mean((mean_ml - mean_rd).^2.*S2_mat,[1,2])));
err_std_cr = squeeze(sqrt(mean((std_cr - std_rd).^2.*S2_mat,[1,2])));
err_std_ml = squeeze(sqrt(mean((std_ml - std_rd).^2.*S2_mat,[1,2])));
err_qntl_975_cr = squeeze(sqrt(mean((qntl_975_cr - qntl_975_rd).^2.*S2_mat,[1,2])));
err_qntl_975_ml = squeeze(sqrt(mean((qntl_975_ml - qntl_975_rd).^2.*S2_mat,[1,2])));

max_mean_rd = squeeze(max(mean_rd,[],[1,2]));
max_std_rd = squeeze(max(std_rd,[],[1,2]));
max_qntl_rd = squeeze(max(qntl_975_rd,[],[1,2]));
min_mean_rd = squeeze(min(mean_rd,[],[1,2]));
min_std_rd = squeeze(min(std_rd,[],[1,2]));
min_qntl_rd = squeeze(min(qntl_975_rd,[],[1,2]));
max_err_mean_cr = squeeze(max(abs(mean_cr - mean_rd),[],[1,2]));
max_err_std_cr = squeeze(max(abs(std_cr - std_rd),[],[1,2]));
max_err_qntl_cr = squeeze(max(abs(qntl_975_ml - qntl_975_rd),[],[1,2]));
if(flag_load_cmax == 1)
    load('cmax_tmp.mat');
else
    save('cmax_tmp.mat',...
        'max_err_mean_cr','max_err_std_cr','max_err_qntl_cr',...
        'max_mean_rd','max_std_rd','max_qntl_rd',...
        'min_mean_rd','min_std_rd','min_qntl_rd');
end
%% local mean, U, V, T, Q
var_list = ['U','V','T','Q'];
lon_plot = [lon(n_lon/2+1:n_lon)-360;lon(1:n_lon/2)];
formattedDate = datestr(datetime('today'), 'yymmdd');
figure;
for m = 1:4
    switch m
        case 1
            units = 'm/s';
        case 2
            units = 'm/s';
        case 3
            units = 'K';
        case 4
            units = 'g/kg';
    end
    h1 = subplot(3,4,m);
    contourf(lon_plot,lat,mean_rd(:,:,m)',20,'linestyle','none');
    hold on;
    plot(coastlon,coastlat,'color','k');
    colorbar;
    colormap(h1,jet);
    caxis([min_mean_rd(m),max_mean_rd(m)])
    axis([-180 180 -90 90]);
    set(gca,'fontsize',10,'TickLabelInterpreter', 'latex');
    title(['RD, ',var_list(m)]);

    h2 = subplot(3,4,m+4);
    error_cr = mean_cr(:,:,m) - mean_rd(:,:,m);
    contourf(lon_plot,lat,error_cr',20,'linestyle','none');
    hold on;
    plot(coastlon,coastlat,'color','k');
    colorbar;
    colormap(h2,redblue);
    caxis(h2,[-max_err_mean_cr(m),max_err_mean_cr(m)]);
    axis([-180 180 -90 90]);
    set(gca,'fontsize',10,'TickLabelInterpreter', 'latex');
    title(['sEM - RD, RMSE:',num2str(err_mean_cr(m),'%.2f'),units]);

    h3 = subplot(3,4,m+8);
    error_ml = mean_ml(:,:,m) - mean_rd(:,:,m);
    contourf(lon_plot,lat,error_ml',20,'linestyle','none');
    hold on;
    plot(coastlon,coastlat,'color','k');
    colorbar;
    colormap(h3,redblue);
    caxis(h3,[-max_err_mean_cr(m),max_err_mean_cr(m)]);
    axis([-180 180 -90 90]);
    set(gca,'fontsize',10,'TickLabelInterpreter', 'latex');
    title(['ML(sEM) - RD, RMSE:',num2str(err_mean_ml(m),'%.2f'),units]);

end
set(gcf,'Units','inches',...
    'Position',[1 1 19 8]);
sgtitle(['mean,  ',num2str(year_start,'%d'),'-',num2str(year_end,'%d')]);
% save as jpg
if(flag_print == 1)
    outname = strcat(path_figs,'mean_',opt,'_tau',num2str(tau,'%02d'),'_',scenario,'_',...
    'mem_',num2str(mem_start,'%02d'),'_',num2str(mem_end,'%02d'),'_',...
    num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
    num2str(day_start,'%d'),'_',num2str(day_end));
    print(outname,'-djpeg','-r300');
    close;
end
%% local std, U, V, T, Q
var_list = ['U','V','T','Q'];
figure;

for m = 1:4
    switch m
        case 1
            units = 'm/s';
        case 2
            units = 'm/s';
        case 3
            units = 'K';
        case 4
            units = 'g/kg';
    end

    h1 = subplot(3,4,m);
    contourf(lon_plot,lat,std_rd(:,:,m)',20,'linestyle','none');
    hold on;
    plot(coastlon,coastlat,'color','k');
    colorbar;
    colormap(h1,jet);
    axis([-180 180 -90 90]);
    caxis([min_std_rd(m),max_std_rd(m)])
    set(gca,'fontsize',10,'TickLabelInterpreter', 'latex');
    title(['RD, ',var_list(m)]);

    h2 = subplot(3,4,m+4);
    error_cr = std_cr(:,:,m) - std_rd(:,:,m);
    contourf(lon_plot,lat,error_cr',20,'linestyle','none');
    hold on;
    plot(coastlon,coastlat,'color','k');
    colorbar;
    colormap(h2,redblue);
    caxis(h2,[-max_err_std_cr(m),max_err_std_cr(m)]);
    axis([-180 180 -90 90]);
    set(gca,'fontsize',10,'TickLabelInterpreter', 'latex');
    title(['sEM - RD, RMSE:',num2str(err_std_cr(m),'%.2f'),units]);

    h3 = subplot(3,4,m+8);
    error_ml = std_ml(:,:,m) - std_rd(:,:,m);
    contourf(lon_plot,lat,error_ml',20,'linestyle','none');
    hold on;
    plot(coastlon,coastlat,'color','k');
    colorbar;
    colormap(h3,redblue);
    caxis(h3,[-max_err_std_cr(m),max_err_std_cr(m)]);
    axis([-180 180 -90 90]);
    set(gca,'fontsize',10,'TickLabelInterpreter', 'latex');
    title(['ML(sEM) - RD, RMSE:',num2str(err_std_ml(m),'%.2f'),units]);
end
set(gcf,'Units','inches',...
    'Position',[1 1 19 8]);
sgtitle(['std,  ',num2str(year_start,'%d'),'-',num2str(year_end,'%d')]);
% save as jpg
if(flag_print == 1)
    outname = strcat(path_figs,'std_',opt,'_tau',num2str(tau,'%02d'),'_',scenario,'_',...
    'mem_',num2str(mem_start,'%02d'),'_',num2str(mem_end,'%02d'),'_',...
    num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
    num2str(day_start,'%d'),'_',num2str(day_end));
    print(outname,'-djpeg','-r300');
    close;
end


%% local 97.5% quantile, U, V, T, Q
figure;
for m = 1:4
    switch m
        case 1
            units = 'm/s';
        case 2
            units = 'm/s';
        case 3
            units = 'K';
        case 4
            units = 'g/kg';
    end

    h1 = subplot(3,4,m);
    contourf(lon_plot,lat,qntl_975_rd(:,:,m)',20,'linestyle','none');
    hold on;
    plot(coastlon,coastlat,'color','k');
    colorbar;
    colormap(h1,jet);
    caxis([min_qntl_rd(m),max_qntl_rd(m)])
    axis([-180 180 -90 90]);
    set(gca,'fontsize',10,'TickLabelInterpreter', 'latex');
    title(['RD, ',var_list(m)]);

    h2 = subplot(3,4,m+4);
    error_cr = qntl_975_cr(:,:,m) - qntl_975_rd(:,:,m);
    contourf(lon_plot,lat,error_cr',20,'linestyle','none');
    hold on;
    plot(coastlon,coastlat,'color','k');
    colorbar;
    colormap(h2,redblue);
    caxis(h2,[-max_err_qntl_cr(m),max_err_qntl_cr(m)]);
    axis([-180 180 -90 90]);
    set(gca,'fontsize',10,'TickLabelInterpreter', 'latex');
    title(['sEM - RD, RMSE:',num2str(err_qntl_975_cr(m),'%.2f'),units]);

    h3 = subplot(3,4,m+8);
    error_ml = qntl_975_ml(:,:,m) - qntl_975_rd(:,:,m);
    contourf(lon_plot,lat,error_ml',20,'linestyle','none');
    hold on;
    plot(coastlon,coastlat,'color','k');
    colorbar;
    colormap(h3,redblue);
    caxis(h3,[-max_err_qntl_cr(m),max_err_qntl_cr(m)]);
    axis([-180 180 -90 90]);
    set(gca,'fontsize',10,'TickLabelInterpreter', 'latex');
    title(['ML(sEM) - RD, RMSE:',num2str(err_qntl_975_ml(m),'%.2f'),units]);
end
set(gcf,'Units','inches',...
    'Position',[1 1 19 8]);
sgtitle(['97.5% quantile, ',num2str(year_start,'%d'),'-',num2str(year_end,'%d')]);
% save as jpg
if(flag_print == 1)
    outname = strcat(path_figs,'qntl975_',opt,'_tau',num2str(tau,'%02d'),'_',scenario,'_',...
    'mem_',num2str(mem_start,'%02d'),'_',num2str(mem_end,'%02d'),'_',...
    num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
    num2str(day_start,'%d'),'_',num2str(day_end));
    print(outname,'-djpeg','-r300');
    close;
end

