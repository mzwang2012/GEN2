%% Plot local PDFs of precipitation at selected locations (manuscript style)
%  Three panels (one row), each with three curves:
%    Red   circles       : Ref (n = 1)
%    Black squares       : Ref (n = 10)
%    Blue  left-triangles: GEN^2 (n = 10)
clear;
close all;

addpath('../04_postprocess');
run('../04_postprocess/input_params.m');

load(grid_file);
n_lon = length(lon);
n_lat = length(lat);

%% Target locations
% loc_names = {'42N, 71W', '22N, 114E', '38N, 24E'}; % Boston, HK, Athens
% loc_names = {'42N, 88W', '34N, 118W', '52N, 0.1W'}; % Chicago, LA, London
loc_names = {'29N, 77W', '36N, 51E', '34S, 151E'}; % New Delhi, Tehran, Sydney
n_loc = length(loc_names);

% Parse "<lat><N|S>, <lon><E|W>" strings into signed numeric lat/lon
loc_lat = zeros(1, n_loc);
loc_lon = zeros(1, n_loc);
for k = 1:n_loc
    tok = regexp(loc_names{k}, ...
        '([\d\.]+)\s*([NS])\s*,\s*([\d\.]+)\s*([EW])', 'tokens', 'once');
    assert(~isempty(tok), ...
        ['Could not parse location string: ', loc_names{k}]);
    lat_val = str2double(tok{1}); if strcmpi(tok{2}, 'S'), lat_val = -lat_val; end
    lon_val = str2double(tok{3}); if strcmpi(tok{4}, 'W'), lon_val = -lon_val; end
    loc_lat(k) = lat_val;
    loc_lon(k) = lon_val;
end

idx_lon = zeros(1, n_loc);
idx_lat = zeros(1, n_loc);
for k = 1:n_loc
    target_lon = mod(loc_lon(k), 360);
    [~, idx_lon(k)] = min(abs(lon - target_lon));
    [~, idx_lat(k)] = min(abs(lat - loc_lat(k)));
end

%% Derived quantities
variable = 'R';
n_day = day_end - day_start + 1;
ntime_start = (day_start - 1) + 1;
ntime_end = day_end;
n_ens = mem_end - mem_start + 1;
n_total_m1  = n_day * n_year_stats;
n_total_all = n_day * n_year_stats * n_ens;

param.tau = tau;

%% Load time series at selected locations for rd and lsdm (mm/day)
kg_to_mmday = 86400;

data_rd = zeros(n_total_all, n_loc);
data_ml = zeros(n_total_all, n_loc);

opts = {'rd', 'lsdm'};
for opt_idx = 1:2
    opt_load = opts{opt_idx};
    nn = 0;

    for l = mem_start:mem_end
        for year_read = year_start:year_end
            disp([opt_load, '  mem ', num2str(l), '  year ', num2str(year_read)]);
            if(year_read < 2015)
                param.scenario = upper('ssp585');
            else
                param.scenario = upper(scenario);
            end
            param.member = l;

            data_fy = loaddata_sEM(opt_load, folder_parent, folder_dm, year_read, variable, param);
            data_fy = data_fy(:,:,ntime_start:ntime_end) * kg_to_mmday;

            for k = 1:n_loc
                ts = squeeze(data_fy(idx_lon(k), idx_lat(k), :));
                if opt_idx == 1
                    data_rd(n_day*nn+1:n_day*(nn+1), k) = ts;
                else
                    data_ml(n_day*nn+1:n_day*(nn+1), k) = ts;
                end
            end
            nn = nn + 1;
        end
    end
end

% Member-1 subset (first member is loaded first in the member loop)
data_rd_m1 = data_rd(1:n_total_m1, :);

%% Plot PDFs -- one row of n_loc panels
n_bins = 80;
fsp = 18;
fst = 20;
fname = 'times';

line_specs  = {'-or', '-sk', '-<b'};
line_labels = {'Ref(n=1)', 'Ref(n=10)', 'GEN$^2$(n=10)'};

figure;
tiledlayout(1, n_loc, 'TileSpacing', 'compact', 'Padding', 'compact');

for k = 1:n_loc
    % Shared bin edges for this location (across all three curves)
    all_data_loc = [data_rd(:,k); data_ml(:,k)];
    edges = linspace(min(all_data_loc), max(all_data_loc), n_bins+1);
    bin_centers = (edges(1:end-1) + edges(2:end)) / 2;

    c_rd_m1 = histcounts(data_rd_m1(:,k), edges, 'Normalization', 'pdf');
    c_rd    = histcounts(data_rd(:,k),    edges, 'Normalization', 'pdf');
    c_ml    = histcounts(data_ml(:,k),    edges, 'Normalization', 'pdf');

    c_rd_m1(c_rd_m1 == 0) = NaN;
    c_rd(c_rd == 0)       = NaN;
    c_ml(c_ml == 0)       = NaN;

    curves = {c_rd_m1, c_rd, c_ml};

    nexttile(k);
    mk_idx = 1:6:length(bin_centers);
    for jd = 1:3
        plot(bin_centers, curves{jd}, line_specs{jd}, ...
             'LineWidth', 2, ...
             'MarkerIndices', mk_idx, ...
             'MarkerSize', 10); hold on;
    end
    xlabel('pr (mm/day)');
    ylabel('p');
    title(loc_names{k}, 'FontWeight', 'normal');
    set(gca, 'FontSize', fsp, 'FontName', fname, 'YScale', 'log', ...
             'TickLabelInterpreter', 'latex', ...
             'GridColor', [0 0 0], 'GridAlpha', 0.2, ...
             'MinorGridColor', [0 0 0], 'MinorGridAlpha', 0.3);
    grid on;

    if k == 1
        legend(line_labels, 'Interpreter', 'latex', ...
               'Location', 'northeast', ...
               'FontSize', fsp, 'FontName', fname);
    end
end

set(gcf, 'Units', 'inches', 'Position', [1 1 18 6]);

print('-dpng', '-r300', ['R_pdf_loc2_', 'lsdm', '_', ...
      num2str(n_mode), 'modes_', ...
      num2str(year_start), '-', num2str(year_end), '.png']);
