%% Plot local PDFs of precipitation at selected locations
%  Row 1: single member (mem 1)
%  Row 2: all 10 members
%  Gray = Ref (rd), Blue = ML (lsdm)
clear;
close all;

addpath('../04_postprocess');
run('../04_postprocess/input_params.m');

load(grid_file);
n_lon = length(lon);
n_lat = length(lat);

%% Target locations
% loc_names = {'42N, 71W', '31N, 122E', '18N, 88E'};
% loc_lat = [42, 31, 18];
% loc_lon = [-71, 122, 88];
loc_names = {'42N, 71W', '22N, 114E', '38N, 24E'};
loc_lat = [42, 22, 38];
loc_lon = [-71, 114, 24];
n_loc = 3;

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

%% Load time series at selected locations for rd and lsdm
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
            data_fy = data_fy(:,:,ntime_start:ntime_end);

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
data_ml_m1 = data_ml(1:n_total_m1, :);

%% Plot PDFs
n_bins = 80;
figure;
ax = gobjects(2, n_loc);

for k = 1:n_loc
    % Shared bin edges for this location (across both rows)
    all_data_loc = [data_rd(:,k); data_ml(:,k)];
    edges = linspace(min(all_data_loc), max(all_data_loc), n_bins+1);
    bin_centers = (edges(1:end-1) + edges(2:end)) / 2;

    % Row 1: single member
    ax(1,k) = subplot(2, 3, k);
    [c_rd, ~] = histcounts(data_rd_m1(:,k), edges, 'Normalization', 'pdf');
    [c_ml, ~] = histcounts(data_ml_m1(:,k), edges, 'Normalization', 'pdf');
    c_rd(c_rd == 0) = NaN;
    c_ml(c_ml == 0) = NaN;
    semilogy(bin_centers, c_rd, 'Color', [0.5 0.5 0.5], 'LineWidth', 1.5); hold on;
    semilogy(bin_centers, c_ml, 'Color', [0.2 0.4 0.8], 'LineWidth', 1.5);
    xlabel('R (mm/day)');
    ylabel('PDF');
    title([loc_names{k}, ', mem 1']);
    legend('Ref', 'ML', 'Location', 'northeast');
    set(gca, 'fontsize', 10, 'TickLabelInterpreter', 'latex');
    grid on;

    % Row 2: all members
    ax(2,k) = subplot(2, 3, k + 3);
    [c_rd, ~] = histcounts(data_rd(:,k), edges, 'Normalization', 'pdf');
    [c_ml, ~] = histcounts(data_ml(:,k), edges, 'Normalization', 'pdf');
    c_rd(c_rd == 0) = NaN;
    c_ml(c_ml == 0) = NaN;
    semilogy(bin_centers, c_rd, 'Color', [0.5 0.5 0.5], 'LineWidth', 1.5); hold on;
    semilogy(bin_centers, c_ml, 'Color', [0.2 0.4 0.8], 'LineWidth', 1.5);
    xlabel('R (mm/day)');
    ylabel('PDF');
    title([loc_names{k}, ', all mem']);
    legend('Ref', 'ML', 'Location', 'northeast');
    set(gca, 'fontsize', 10, 'TickLabelInterpreter', 'latex');
    grid on;

    % Match axis limits within each column
    yl = [min(ax(1,k).YLim(1), ax(2,k).YLim(1)), ...
          max(ax(1,k).YLim(2), ax(2,k).YLim(2))];
    xl = [min(ax(1,k).XLim(1), ax(2,k).XLim(1)), ...
          max(ax(1,k).XLim(2), ax(2,k).XLim(2))];
    set(ax(1,k), 'XLim', xl, 'YLim', yl);
    set(ax(2,k), 'XLim', xl, 'YLim', yl);
end

set(gcf, 'Units', 'inches', 'Position', [1 1 16 8]);
sgtitle(['Precipitation PDF,  ', num2str(year_start,'%d'), '-', num2str(year_end,'%d')]);
print('-dpng', '-r300', ['pdf_local_R_', 'lsdm', '_', num2str(n_mode), 'modes_', num2str(year_start), '-', num2str(year_end), '.png']);