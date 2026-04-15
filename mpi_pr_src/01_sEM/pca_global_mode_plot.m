%% After running pca_global_mode_compute.m, plot the leading PCA modes
clear;
close all;

%% User-specified parameters
run('input_params.m');

% load coordinates
load(grid_file);
lon = double(lon);
lat = double(lat);
n_lon = length(lon);
n_lat = length(lat);

load(file_mode,'lambda','lambda_sum');
% lambda = lambda(1,:);

%% plot the ratio of variance explained by the modes
ratio = cumsum(lambda);
figure;
% semilogy(lambda/lambda(1),'k','linewidth',2);
plot(ratio / lambda_sum,'k','linewidth',2);
% hold on;
% plot([500 500],[0,1],'k--')
xlim([0 n_mode]);
% ylim([0.8 1]);
xlabel('# of modes','fontsize',15);
% ylabel('$\lambda / \lambda_1$','interpreter','latex','fontsize',15);
ylabel('ratio of variance','fontsize',15);
set(gca,'TickLabelInterpreter', 'latex','fontsize',12);
set(gcf,'Units','inches',...
    'Position',[1 1 4.5 2.5]);
% check if folder_plot exists
if ~exist(folder_plot,'dir')
    mkdir(folder_plot);
end
% save as jpeg
print(strcat(folder_plot,'pca_eig_ratio'),'-djpeg','-r200');

%% plot the leading PCA modes
load(file_mode,'mode_R','n_mode');
mode_R = double(mode_R);
%% plot
i_mode = 1;
load coastlines;
levels = linspace(-5e-3,5e-3,20);
figure;
h1 = subplot(2,2,1);
worldmap('world');
contourfm(lat,lon,mode_R(:,:,i_mode)',20,'linestyle','none');
hold on;
geoshow(coastlat,coastlon,'color','k');
colorbar;
colormap(h1,redblue);
mlabel('off');
% caxis([-5e-3 5e-3]);
cmax = max(abs(mode_R(:,:,i_mode)),[],'all');
caxis([-0.5*cmax,0.5*cmax]);
set(gca,'fontsize',12);
set(gca,'TickLabelInterpreter', 'latex');

i_mode = 2;
h2 = subplot(2,2,2);
worldmap('world');
contourfm(lat,lon,mode_R(:,:,i_mode)',20,'linestyle','none');
hold on;
geoshow(coastlat,coastlon,'color','k');
colorbar;
colormap(h2,redblue);
mlabel('off');
% caxis([-5e-3 5e-3]);
cmax = max(abs(mode_R(:,:,i_mode)),[],'all');
caxis([-0.5*cmax,0.5*cmax]);
set(gca,'fontsize',12);
set(gca,'TickLabelInterpreter', 'latex');

i_mode = 3;
h3 = subplot(2,2,3);
worldmap('world');
contourfm(lat,lon,mode_R(:,:,i_mode)',20,'linestyle','none');
hold on;
geoshow(coastlat,coastlon,'color','k');
colorbar;
colormap(h3,redblue);
mlabel('off');
% caxis([-5e-3 5e-3]);
cmax = max(abs(mode_R(:,:,i_mode)),[],'all');
caxis([-0.5*cmax,0.5*cmax]);
set(gca,'fontsize',12);
set(gca,'TickLabelInterpreter', 'latex');

i_mode = 4;
h4 = subplot(2,2,4);
worldmap('world');
contourfm(lat,lon,mode_R(:,:,i_mode)',20,'linestyle','none');
hold on;
geoshow(coastlat,coastlon,'color','k');
colorbar;
colormap(h4,redblue);
mlabel('off');
% caxis([-5e-3 5e-3]);
cmax = max(abs(mode_R(:,:,i_mode)),[],'all');
caxis([-0.5*cmax,0.5*cmax]);
set(gca,'fontsize',12);
set(gca,'TickLabelInterpreter', 'latex');

set(gcf,'Units','inches',...
    'Position',[1 1 16 8],'PaperPosition',[0 0 18 9]);
% save as jpeg
print(strcat(folder_plot,'pca_mode_shape_',num2str(i_mode,'%03d')),'-djpeg','-r200');
close;