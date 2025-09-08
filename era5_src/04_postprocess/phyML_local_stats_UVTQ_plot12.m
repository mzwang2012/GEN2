clear;
% close all;

path_output = 'stats_train_79_18/';

% opt = 'rnu';
% opt = 'mlf_epoch200';
opt = 'dm_epoch200';
flag_zeromean = 0; % set as 1 to enforce mean = 0 for ML results
flag_print = 1;

n_modes = 500;

n_year_training = 8;
year_start = 2007;
year_end = 2014;
n_year_stats = year_end - year_start + 1;

% set [day_start,day_end] = [1,365] for full-year stats
% set [day_start,day_end] = [152,243] for summer stats
day_start = 1;
day_end = 365;
n_day = day_end - day_start + 1;
n_step_per_day = 8; % # of time steps per day


load('clim_grid.mat');

[n_lon,n_lat] = size(lon_struct);

lon = lon_struct(:,1);
lat = lat_struct(1,:)';


load('coastlines.mat');

%% load stats
% RD
filename = strcat(path_output,'stats_UVTQ_500modes_rd_',...
    num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
    num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
load(filename,'local_mean','local_std','qntl_975','qntl_025');
mean_rd = local_mean;
std_rd = local_std;
qntl_975_rd = qntl_975;
qntl_025_rd = qntl_025;

% CR
% filename = strcat(path_output,'BBNet/tau6/stats_UVTQ_',num2str(n_modes,'%d'),'modes_nu_',...
% filename = strcat(path_output,'BBNet/tau6/stats_UVTQ_',num2str(n_modes,'%d'),'modes_rnu_',...
filename = strcat(path_output,'stats_UVTQ_',num2str(n_modes,'%d'),'modes_cr_',...
    num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
    num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
load(filename,'local_mean','local_std','qntl_975','qntl_025');
mean_cr = local_mean;
std_cr = local_std;
qntl_975_cr = qntl_975;
qntl_025_cr = qntl_025;

% ML
% n_modes = 50;
filename = strcat(path_output,'DM/tau6/stats_UVTQ_',num2str(n_modes,'%d'),'modes_',opt,'_',...
    num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
    num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
load(filename,'local_mean','local_std','qntl_975','qntl_025');
mean_ml = local_mean;
if(flag_zeromean == 1)
    load('stats/mean_clim.mat');
    qntl_025 = qntl_025 - mean_ml + mean_clim;
    qntl_975 = qntl_975 - mean_ml + mean_clim;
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
load('clim_grid.mat');
S2_vec = sin((90 - lat)/180*pi);
S2_mat = repmat(reshape(S2_vec,[1,n_lat]),[n_lon,1]);
err_mean_cr = squeeze(sqrt(mean((mean_cr - mean_rd).^2.*S2_mat,[1,2])));
err_mean_ml = squeeze(sqrt(mean((mean_ml - mean_rd).^2.*S2_mat,[1,2])));
err_std_cr = squeeze(sqrt(mean((std_cr - std_rd).^2.*S2_mat,[1,2])));
err_std_ml = squeeze(sqrt(mean((std_ml - std_rd).^2.*S2_mat,[1,2])));
err_qntl_975_cr = squeeze(sqrt(mean((qntl_975_cr - qntl_975_rd).^2.*S2_mat,[1,2])));
err_qntl_975_ml = squeeze(sqrt(mean((qntl_975_ml - qntl_975_rd).^2.*S2_mat,[1,2])));

%% local mean, U, V, T, Q
var_list = ['U','V','T','Q'];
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
    contourf(lon,lat,mean_rd(:,:,m)',20,'linestyle','none');
    hold on;
    plot(coastlon,coastlat,'color','k');
    colorbar;
    colormap(h1,jet);
    axis([-180 180 -90 90]);
    set(gca,'fontsize',10,'TickLabelInterpreter', 'latex');
    title(['RD, ',var_list(m)]);

    h2 = subplot(3,4,m+4);
    error_cr = mean_cr(:,:,m) - mean_rd(:,:,m);
    contourf(lon,lat,error_cr',20,'linestyle','none');
    hold on;
    plot(coastlon,coastlat,'color','k');
    colorbar;
    colormap(h2,redblue);
    max_error = max(abs(error_cr(:)));
    caxis(h2,[-max_error,max_error]);
    axis([-180 180 -90 90]);
    set(gca,'fontsize',10,'TickLabelInterpreter', 'latex');
    title(['sEM_{500} - RD, RMSE:',num2str(err_mean_cr(m),'%.2f'),units]);
%     title(['Nu - RD, RMSE:',num2str(err_mean_cr(m),'%.2f'),units]);


    h3 = subplot(3,4,m+8);
    error_ml = mean_ml(:,:,m) - mean_rd(:,:,m);
    contourf(lon,lat,error_ml',20,'linestyle','none');
    hold on;
    plot(coastlon,coastlat,'color','k');
    colorbar;
    colormap(h3,redblue);
    caxis(h3,[-max_error,max_error]);
    axis([-180 180 -90 90]);
    set(gca,'fontsize',10,'TickLabelInterpreter', 'latex');
    title(['ML(sEM) - RD, RMSE:',num2str(err_mean_ml(m),'%.2f'),units]);
%     title(['ML(Rnu) - RD, RMSE:',num2str(err_mean_ml(m),'%.2f'),units]);
%     title(['Rnu - RD, RMSE:',num2str(err_mean_ml(m),'%.2f'),units]);


%     h4 = subplot('Position',[0.55 0.05 0.4 0.37]);
%     error_mlRnu = mean_mlRnu(:,:,m) - mean_rd(:,:,m);
%     contourf(lon,lat,error_mlRnu',20,'linestyle','none');
%     hold on;
%     plot(coastlon,coastlat,'color','k');
%     colorbar;
%     colormap(h4,redblue);
%     caxis(h4,[-max_error,max_error]);
%     axis([-180 180 -90 90]);
%     set(gca,'fontsize',10,'TickLabelInterpreter', 'latex');
%     title('Nu - RD');


end
set(gcf,'Units','inches',...
    'Position',[1 1 19 8]);
sgtitle(['mean,  ',num2str(year_start,'%d'),'-',num2str(year_end,'%d')]);
% save as jpg
outname = strcat('figs/',opt,'_',num2str(n_modes,'%d'),'modes_',...
    num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
    num2str(day_start,'%d'),'_',num2str(day_end),'_mean');
if(flag_print == 1)
    print(outname,'-djpeg','-r200');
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
    contourf(lon,lat,std_rd(:,:,m)',20,'linestyle','none');
    hold on;
    plot(coastlon,coastlat,'color','k');
    colorbar;
    colormap(h1,jet);
    axis([-180 180 -90 90]);
    set(gca,'fontsize',10,'TickLabelInterpreter', 'latex');
    title(['RD, ',var_list(m)]);

    h2 = subplot(3,4,m+4);
    error_cr = std_cr(:,:,m) - std_rd(:,:,m);
    contourf(lon,lat,error_cr',20,'linestyle','none');
    hold on;
    plot(coastlon,coastlat,'color','k');
    colorbar;
    colormap(h2,redblue);
    max_error = max(abs(error_cr(:)));
    caxis(h2,[-max_error,max_error]);
    axis([-180 180 -90 90]);
    set(gca,'fontsize',10,'TickLabelInterpreter', 'latex');
    title(['sEM_{500} - RD, RMSE:',num2str(err_std_cr(m),'%.2f'),units]);
%     title(['nu - RD, RMSE:',num2str(err_std_cr(m),'%.2f'),units]);

    h3 = subplot(3,4,m+8);
    error_ml = std_ml(:,:,m) - std_rd(:,:,m);
    contourf(lon,lat,error_ml',20,'linestyle','none');
    hold on;
    plot(coastlon,coastlat,'color','k');
    colorbar;
    colormap(h3,redblue);
    caxis(h3,[-max_error,max_error]);
    axis([-180 180 -90 90]);
    set(gca,'fontsize',10,'TickLabelInterpreter', 'latex');
    title(['ML(sEM) - RD, RMSE:',num2str(err_std_ml(m),'%.2f'),units]);
%     title(['ML(Rnu) - RD, RMSE:',num2str(err_std_ml(m),'%.2f'),units]);
%     title(['Rnu - RD, RMSE:',num2str(err_std_ml(m),'%.2f'),units]);

%     h4 = subplot('Position',[0.55 0.05 0.4 0.37]);
%     error_mlRnu = std_mlRnu(:,:,m) - std_rd(:,:,m);
%     contourf(lon,lat,error_mlRnu',20,'linestyle','none');
%     hold on;
%     plot(coastlon,coastlat,'color','k');
%     colorbar;
%     colormap(h4,redblue);
%     caxis(h4,[-max_error,max_error]);
%     axis([-180 180 -90 90]);
%     set(gca,'fontsize',12,'TickLabelInterpreter', 'latex');
%     title('Nu - RD');
end
set(gcf,'Units','inches',...
    'Position',[1 1 19 8]);
sgtitle(['std,  ',num2str(year_start,'%d'),'-',num2str(year_end,'%d')]);
% save as jpg
outname = strcat('figs/',opt,'_',num2str(n_modes,'%d'),'modes_',...
    num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
    num2str(day_start,'%d'),'_',num2str(day_end),'_std');
if(flag_print == 1)
    print(outname,'-djpeg','-r200');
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
    contourf(lon,lat,qntl_975_rd(:,:,m)',20,'linestyle','none');
    hold on;
    plot(coastlon,coastlat,'color','k');
    colorbar;
    colormap(h1,jet);
    axis([-180 180 -90 90]);
    set(gca,'fontsize',10,'TickLabelInterpreter', 'latex');
    title(['RD, ',var_list(m)]);

    h2 = subplot(3,4,m+4);
    error_cr = qntl_975_cr(:,:,m) - qntl_975_rd(:,:,m);
    contourf(lon,lat,error_cr',20,'linestyle','none');
    hold on;
    plot(coastlon,coastlat,'color','k');
    colorbar;
    colormap(h2,redblue);
    max_error = max(abs(error_cr(:)));
    caxis(h2,[-max_error,max_error]);
    axis([-180 180 -90 90]);
    set(gca,'fontsize',10,'TickLabelInterpreter', 'latex');
    title(['sEM_{500} - RD, RMSE:',num2str(err_qntl_975_cr(m),'%.2f'),units]);
%     title(['Nu - RD, RMSE:',num2str(err_qntl_975_cr(m),'%.2f'),units]);

    h3 = subplot(3,4,m+8);
    error_ml = qntl_975_ml(:,:,m) - qntl_975_rd(:,:,m);
    contourf(lon,lat,error_ml',20,'linestyle','none');
    hold on;
    plot(coastlon,coastlat,'color','k');
    colorbar;
    colormap(h3,redblue);
    caxis(h3,[-max_error,max_error]);
    axis([-180 180 -90 90]);
    set(gca,'fontsize',10,'TickLabelInterpreter', 'latex');
    title(['ML(sEM) - RD, RMSE:',num2str(err_qntl_975_ml(m),'%.2f'),units]);
%     title(['ML(Rnu) - RD, RMSE:',num2str(err_qntl_975_ml(m),'%.2f'),units]);
%     title(['Rnu - RD, RMSE:',num2str(err_std_ml(m),'%.2f'),units]);


%     h4 = subplot('Position',[0.55 0.05 0.4 0.37]);
%     error_mlRnu = qntl_975_mlRnu(:,:,m) - qntl_975_rd(:,:,m);
%     contourf(lon,lat,error_mlRnu',20,'linestyle','none');
%     hold on;
%     plot(coastlon,coastlat,'color','k');
%     colorbar;
%     colormap(h4,redblue);
%     caxis(h4,[-max_error,max_error]);
%     axis([-180 180 -90 90]);
%     set(gca,'fontsize',12,'TickLabelInterpreter', 'latex');
%     title('Nu - RD');

end
set(gcf,'Units','inches',...
    'Position',[1 1 19 8]);
sgtitle(['97.5% quantile, ',num2str(year_start,'%d'),'-',num2str(year_end,'%d')]);
% save as jpg
outname = strcat('figs/',opt,'_',num2str(n_modes,'%d'),'modes_',...
    num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
    num2str(day_start,'%d'),'_',num2str(day_end),'_qntl975');
if(flag_print == 1)
    print(outname,'-djpeg','-r200');
    close;
end

