%% Contour maps of a local statistic (mean, std, or 97.5% quantile) of U/V/T/Q:
%  Panel 1: Ref.       (rd)
%  Panel 2: GEN^2      (lsdm)
%  Panel 3: GEN^2-Ref. (lsdm - rd)
%
%  Panels 1 and 2 share the "coolwarm" diverging colormap.
%  Panel 3 uses the reversed "RdBu" brewermap colormap.
%
%  This script can be run standalone (defaults below) or called from
%  submit_mollweid_map_all.sh, which sets var_name, metric_name, and
%  scenario in the base workspace before invoking this file.
clearvars -except var_name metric_name scenario;
close all;

addpath('~/MATLAB/brewermap');

%% User settings
path_output = '../../cnrm_uvtq_data/stats_fluct/';
file_grid   = '../../cnrm_uvtq_data/clim_grid.mat';

% Variable to plot: 'U', 'V', 'T', or 'Q'
if ~exist('var_name','var');    var_name    = 'U';         end
% Metric to plot: 'local_mean', 'local_std', or 'qntl_975'
if ~exist('metric_name','var'); metric_name = 'qntl_975';  end
% Scenario: 'ssp585' or 'ssp126'
if ~exist('scenario','var');    scenario    = 'ssp585';    end

tau         = 6;     % nudging timescale (hours): 6, 24, or 96
flag_print  = 1;
% Shift longitudes so the map is centered on the prime meridian (0 deg).
% Set to true only when the loaded lon runs 0:360; leave false when lon
% already runs -180:180.
flag_circshift = false;

mem_start   = 1;
mem_end     = 1;

n_modes     = 500;

year_start    = 2090;
n_year_stats  = 10;
year_end      = year_start + n_year_stats - 1;

day_start = 1;
day_end   = 365;

%% Map variable name to index, units, and scaling
switch upper(var_name)
    case 'U'
        var_idx = 1;
        units   = 'm/s';
        scale   = 1;
    case 'V'
        var_idx = 2;
        units   = 'm/s';
        scale   = 1;
    case 'T'
        var_idx = 3;
        units   = 'K';
        scale   = 1;
    case 'Q'
        var_idx = 4;
        units   = 'g/kg';
        scale   = 1e3;
    otherwise
        error('var_name must be one of ''U'', ''V'', ''T'', ''Q''.');
end

%% Map metric name to readable label
switch metric_name
    case 'local_mean'
        metric_label = 'mean';
    case 'local_std'
        metric_label = 'std';
    case 'qntl_975'
        metric_label = '97.5\% quantile';
    otherwise
        error('metric_name must be ''local_mean'', ''local_std'', or ''qntl_975''.');
end

% lsdm files live in tauXX/ subfolders when tau != 6
if tau == 6
    path_lsdm = path_output;
else
    path_lsdm = strcat(path_output, 'tau', num2str(tau,'%02d'), '/');
end

%% Grid
load(file_grid);
n_lon = length(lon);
n_lat = length(lat);
lon = double(lon);
lat = double(lat);

% Verify that lon is monotonic (required for contourfm/axesm)
assert(all(diff(lon) > 0) || all(diff(lon) < 0), 'lon must be monotonic.');

load('coastlines.mat');

%% Load selected metric for the selected variable
% Ref. (rd)
filename = strcat(path_output,'stats_UVTQ_',scenario,'_rd_',...
    'mem_',num2str(mem_start,'%02d'),'_',num2str(mem_end,'%02d'),'_',...
    num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
    num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
S = load(filename, metric_name);
data_rd = S.(metric_name);
if flag_circshift
    data_rd = circshift(data_rd, n_lon/2, 1);
end
data_rd = data_rd(:,:,var_idx) * scale;

% GEN^2 (lsdm)
opt = 'lsdm';
filename = strcat(path_lsdm,'stats_UVTQ_',scenario,'_',opt,'_',...
    'mem_',num2str(mem_start,'%02d'),'_',num2str(mem_end,'%02d'),'_',...
    num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
    num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
S = load(filename, metric_name);
data_ml = S.(metric_name);
if flag_circshift
    data_ml = circshift(data_ml, n_lon/2, 1);
end
data_ml = data_ml(:,:,var_idx) * scale;

bias = data_ml - data_rd;

%% Colormaps
cmap_main = coolwarm(256);
cmap_bias = flipud(brewermap(256,'RdBu'));

%% Color ranges
cmin_main = min([data_rd(:); data_ml(:)]);
cmax_main = max([data_rd(:); data_ml(:)]) * 0.8;
cmax_bias = max(abs(bias(:))) * 0.8;
if cmax_bias == 0
    cmax_bias = eps;
end

%% Plot
if flag_circshift
    lon_plot = [lon(n_lon/2+1:n_lon) - 360; lon(1:n_lon/2)];
else
    lon_plot = lon;
end

figure;
tl = tiledlayout(1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

panel_data   = {data_rd, data_ml, bias};
panel_titles = {'Ref.', 'GEN$^2$', 'GEN$^2$ - Ref.'};
panel_cmaps  = {cmap_main, cmap_main, cmap_bias};
panel_clim   = {[cmin_main cmax_main], [cmin_main cmax_main], [-cmax_bias cmax_bias]};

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

sgtitle([metric_label,', ',var_name,' (',units,'), ',...
        upper(scenario),', ',...
        num2str(year_start,'%d'),'-',num2str(year_end,'%d')],...
        'Interpreter','latex');

set(gcf, 'Units', 'inches',...
    'Position', [1 1 16 5], 'PaperPosition', [0 0 16 5]);

%% Save
if flag_print == 1
    outname = strcat(var_name,'_',metric_name,'_map_rd_lsdm_',...
        'tau',num2str(tau,'%02d'),'_',scenario,'_',...
        'mem_',num2str(mem_start,'%02d'),'_',num2str(mem_end,'%02d'),'_',...
        num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
        num2str(day_start,'%d'),'_',num2str(day_end));
    print(outname,'-dpng','-r300');
end
