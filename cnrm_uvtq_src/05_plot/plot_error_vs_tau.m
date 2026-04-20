%% Plot global-averaged qntl_975 error vs nudging timescale tau
%  Compares free-running (cr) and ML-generated (lsdm) at tau = 6, 24, 96
%  against reanalysis-driven (rd) reference.
clear;
close all;

%% Parameters
scenario = 'ssp585';
mem_start = 1;
mem_end = 10;
year_start = 2090;
year_end = 2099;
day_start = 1;
day_end = 365;

path_base = '../../mpi_uvtq_data/stats_fluct/';
file_grid = '../../mpi_uvtq_data/clim_grid.mat';

tau_list = [6, 24, 96];
n_tau = length(tau_list);

flag_print = 1;

%% Build file-name helper
fname = @(dir, opt) strcat(dir, 'stats_UVTQ_', scenario, '_', opt, '_', ...
    'mem_', num2str(mem_start,'%02d'), '_', num2str(mem_end,'%02d'), '_', ...
    num2str(year_start,'%d'), '_', num2str(year_end,'%d'), '_', ...
    num2str(day_start,'%d'), '_', num2str(day_end), '.mat');

%% Load grid and compute area weights
load(file_grid);  % lon (192x1), lat (96x1)
n_lon = length(lon);
n_lat = length(lat);
cos_lat = cosd(lat);
W = repmat(reshape(cos_lat, [1, n_lat]), [n_lon, 1]);  % 192 x 96

%% Load reference (rd) and free-running (cr) statistics
S_rd = load(fname(path_base, 'rd'), 'qntl_975');
S_cr = load(fname(path_base, 'cr'), 'qntl_975');

qntl_975_rd = S_rd.qntl_975;   % 192 x 96 x 4
qntl_975_cr = S_cr.qntl_975;

% Convert Q (variable 4) from kg/kg to g/kg
qntl_975_rd(:,:,4) = qntl_975_rd(:,:,4) * 1e3;
qntl_975_cr(:,:,4) = qntl_975_cr(:,:,4) * 1e3;

%% Load lsdm statistics for each tau
% tau=6 files live in stats_fluct/; tau>6 in stats_fluct/tauXX/
qntl_975_lsdm = nan(n_lon, n_lat, 4, n_tau);
tau_available = false(n_tau, 1);

for k = 1:n_tau
    tau = tau_list(k);
    if tau == 6
        dir_tau = path_base;
    else
        dir_tau = strcat(path_base, 'tau', num2str(tau,'%02d'), '/');
    end
    f = fname(dir_tau, 'lsdm');
    if exist(f, 'file')
        S = load(f, 'qntl_975');
        tmp = S.qntl_975;
        tmp(:,:,4) = tmp(:,:,4) * 1e3;  % Q: kg/kg -> g/kg
        qntl_975_lsdm(:,:,:,k) = tmp;
        tau_available(k) = true;
        fprintf('Loaded lsdm tau=%d: %s\n', tau, f);
    else
        fprintf('WARNING: file not found for tau=%d -- %s\n', tau, f);
    end
end

%% Compute area-weighted RMSE for each variable
weighted_rmse = @(err, W) squeeze(sqrt( ...
    sum(err.^2 .* W, [1,2]) ./ sum(W, [1,2]) ));

err_cr = weighted_rmse(qntl_975_cr - qntl_975_rd, W);  % 4x1

err_lsdm = nan(4, n_tau);
for k = 1:n_tau
    if tau_available(k)
        err_lsdm(:,k) = weighted_rmse( ...
            qntl_975_lsdm(:,:,:,k) - qntl_975_rd, W);
    end
end

%% Display table
var_names = {'U', 'V', 'T', 'Q'};
units     = {'m/s', 'm/s', 'K', 'g/kg'};
fprintf('\n--- Global-averaged RMSE of 97.5%% quantile ---\n');
fprintf('%-4s %-10s', 'Var', 'CR');
for k = 1:n_tau
    fprintf('  lsdm(tau=%2d)', tau_list(k));
end
fprintf('\n');
for m = 1:4
    fprintf('%-4s %10.4f', var_names{m}, err_cr(m));
    for k = 1:n_tau
        if tau_available(k)
            fprintf('  %13.4f', err_lsdm(m,k));
        else
            fprintf('  %13s', 'N/A');
        end
    end
    fprintf('  [%s]\n', units{m});
end

%% Plot: error vs tau for each variable (one subplot per variable)
colors = struct( ...
    'lsdm', [0.00, 0.45, 0.74; ...
             0.85, 0.33, 0.10; ...
             0.47, 0.67, 0.19; ...
             0.64, 0.08, 0.18], ...
    'cr',   [0.60, 0.60, 0.60]);

fig = figure('Units', 'inches', 'Position', [2, 2, 10, 7.5]);
set(fig, 'Color', 'w');

tau_plot = tau_list(tau_available);
x_lo = min(tau_plot) * 0.7;
x_hi = max(tau_plot) * 1.4;

for m = 1:4
    subplot(2, 2, m);
    hold on;

    % Horizontal dashed line for free-running (CR) error
    h_cr = plot([x_lo, x_hi], [err_cr(m), err_cr(m)], '--', ...
        'Color', colors.cr, 'LineWidth', 1.8);

    % LSDM error vs tau
    h_lsdm = plot(tau_plot, err_lsdm(m, tau_available), '-o', ...
        'Color', colors.lsdm(m,:), 'LineWidth', 2.2, ...
        'MarkerSize', 9, 'MarkerFaceColor', colors.lsdm(m,:));

    hold off;

    set(gca, 'XTick', tau_list, 'XScale', 'log', ...
        'FontSize', 12, 'FontName', 'Helvetica', ...
        'TickLabelInterpreter', 'latex', 'Box', 'on', 'LineWidth', 0.8);
    xlim([x_lo, x_hi]);
    grid on;
    set(gca, 'GridAlpha', 0.15);

    xlabel('$\tau$ (hours)', 'FontSize', 13, 'Interpreter', 'latex');
    ylabel(sprintf('RMSE [%s]', units{m}), 'FontSize', 13, 'Interpreter', 'latex');
    title(sprintf('%s', var_names{m}), 'FontSize', 14, 'Interpreter', 'latex');

    legend([h_lsdm, h_cr], {'GEN^2', 'Emul.'}, ...
        'Location', 'best', 'FontSize', 11, 'Interpreter', 'latex');
end

sgtitle(sprintf('Global-averaged RMSE of $q_{0.975}$,  %s,  %d--%d', ...
    upper(scenario), year_start, year_end), ...
    'FontSize', 15, 'Interpreter', 'latex');

if flag_print
    outname = sprintf('error_vs_tau_qntl975_%s_mem%02d_%02d_%d_%d', ...
        scenario, mem_start, mem_end, year_start, year_end);
    print(outname, '-djpeg', '-r300');
    fprintf('\nFigure saved: %s.jpg\n', outname);
end
