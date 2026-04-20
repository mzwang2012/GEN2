%% Contour maps of the 97.5% quantile of precipitation (mm/day):
%  Panel 1: Ref.       (rd)
%  Panel 2: GEN^2      (lsdm)
%  Panel 3: GEN^2-Ref. (lsdm - rd)
%
%  Panels 1 and 2 share a colormap read from prec_div.txt.
%  Panel 3 uses the reversed "RdBu" brewermap colormap.
clear;
close all;

addpath('~/MATLAB/brewermap');

%% User settings
path_output = '../../mpi_pr_data/stats_fluct/50modes/';
file_grid   = '../../mpi_pr_data/clim_grid.mat';

scenario    = 'ssp585';
flag_print  = 1;

mem_start   = 1;
mem_end     = 10;

n_modes     = 50;

year_start    = 2090;
n_year_stats  = 10;
year_end      = year_start + n_year_stats - 1;

day_start = 1;
day_end   = 365;

%% Grid
load(file_grid);
n_lon = length(lon);
n_lat = length(lat);
lon = double(lon);

load('coastlines.mat');

%% Load quantile statistics (convert kg/m^2/s -> mm/day)
kg_to_mmday = 86400;

% Ref. (rd)
filename = strcat(path_output,'stats_UVTQ_',scenario,'_rd_',...
    'mem_',num2str(mem_start,'%02d'),'_',num2str(mem_end,'%02d'),'_',...
    num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
    num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
load(filename,'qntl_975');
qntl_975 = circshift(qntl_975,n_lon/2,1);
qntl_975_rd = qntl_975 * kg_to_mmday;

% GEN^2 (lsdm)
opt = 'lsdm';
filename = strcat(path_output,'stats_UVTQ_',scenario,'_',opt,'_',...
    'mem_',num2str(mem_start,'%02d'),'_',num2str(mem_end,'%02d'),'_',...
    num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
    num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
load(filename,'qntl_975');
qntl_975 = circshift(qntl_975,n_lon/2,1);
qntl_975_ml = qntl_975 * kg_to_mmday;

bias = qntl_975_ml - qntl_975_rd;

%% Colormaps
cmap_prec = load('prec_div.txt') / 255;  % [0,1] RGB triplets
cmap_bias = flipud(brewermap(256,'RdBu'));

%% Color ranges
cmin_qntl = 0;
cmax_qntl = max([qntl_975_rd(:); qntl_975_ml(:)]);
cmax_bias = max(abs(bias(:)));

%% Plot
lon_plot = [lon(n_lon/2+1:n_lon) - 360; lon(1:n_lon/2)];
units    = 'mm/day';

figure;
tl = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

panel_data   = {qntl_975_rd, qntl_975_ml, bias};
panel_titles = {'Ref.', 'GEN$^2$', 'GEN$^2$ - Ref.'};
panel_cmaps  = {cmap_prec, cmap_prec, cmap_bias};
panel_clim   = {[cmin_qntl cmax_qntl], [cmin_qntl cmax_qntl], [-cmax_bias cmax_bias]};

for k = 1:3
    ax = nexttile;
    axesm('MapProjection','mollweid',...
          'Frame','on','Grid','off',...
          'MeridianLabel','off','ParallelLabel','off');
    contourfm(lat, lon_plot, panel_data{k}', 20, 'linestyle','none');
    hold on;
    plotm(coastlat, coastlon, 'color', 'k');
    colormap(ax, panel_cmaps{k});
    caxis(ax, panel_clim{k});
    cb = colorbar(ax, 'southoutside');
    cb.Label.String = units;
    cb.Label.Interpreter = 'latex';
    title(panel_titles{k}, 'Interpreter', 'latex', 'FontSize', 14);
    set(ax, 'fontsize', 12, 'TickLabelInterpreter', 'latex');
    axis off;
    tightmap;
end

set(gcf, 'Units', 'inches',...
    'Position', [1 1 16 5], 'PaperPosition', [0 0 16 5]);

%% Save
if flag_print == 1
    outname = strcat('R_qntl975_map_rd_lsdm_',scenario,'_',...
        'mem_',num2str(mem_start,'%02d'),'_',num2str(mem_end,'%02d'),'_',...
        num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
        num2str(day_start,'%d'),'_',num2str(day_end));
    print(outname,'-djpeg','-r300');
end
