%% Time series of global RMSE (GEN^2 vs Ref.) for every combination of
%% variable ('U','V','T','Q') and statistic ('local_mean','local_std',
%% 'qntl_975'), one figure per combination with four scenario curves
%% (ssp126, ssp245, ssp370, ssp585) shaded yellow -> red.
%%
%% Input files are produced by phyML_local_stats_time.m and live at
%%   ../../cnrm_uvtq_data/stats_fluct/[tauXX/]glb_err_<scenario>_<opt>_...
clear;
close all;

%% User settings
path_output = '../../cnrm_uvtq_data/stats_fluct/';

opt         = 'lsdm';
tau         = 6;
flag_print  = 1;

mem_start   = 1;
mem_end     = 1;

year_start    = 2010;
year_end      = 2099;
n_year_stats  = 10;

day_start = 1;
day_end   = 365;

scenario_list = {'ssp126','ssp585'};

% Yellow -> red colors (matching the reference figure err_qntl_T_ssp.png)
scenario_colors = [
    1.00 0.85 0.10;  % ssp126  yellow
    1.00 0.55 0.10;  % ssp245  orange
    0.90 0.15 0.10;  % ssp370  red
    0.55 0.00 0.05]; % ssp585  dark red

var_list    = {'U','V','T','Q'};
var_units   = {'m/s','m/s','K','g/kg'};
var_scales  = [1, 1, 1, 1e3];   % Q error is stored in kg/kg; convert to g/kg

metric_list  = {'local_mean','local_std','qntl_975'};
metric_short = {'mean','std','qntl975'};
metric_label = {'Mean','Std.','97.5\% Quantile'};

%% Resolve lsdm stats folder (where phyML_local_stats_time.m writes its output)
if tau == 6
    path_lsdm = path_output;
else
    path_lsdm = strcat(path_output, 'tau', num2str(tau,'%02d'), '/');
end

%% Load every scenario once (all 12 series come from the same files)
n_scn = numel(scenario_list);
data_all = cell(n_scn, 1);
t_year_ref = [];
for s = 1:n_scn
    scenario = scenario_list{s};
    filename = strcat(path_lsdm,'glb_err_',scenario,'_',opt,'_',...
        'tau',num2str(tau,'%02d'),'_',...
        'mem_',num2str(mem_start,'%02d'),'_',num2str(mem_end,'%02d'),'_',...
        num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',...
        num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
    data_all{s} = load(filename, ...
        'glb_err_mean_ml','glb_err_std_ml','glb_err_qntl_975_ml','t_year');
    if s == 1
        t_year_ref = data_all{s}.t_year;
    end
end

%% One figure per (variable, metric) combination
for iv = 1:numel(var_list)
    var_name = var_list{iv};
    var_idx  = iv;              % 1:U, 2:V, 3:T, 4:Q
    units    = var_units{iv};
    scale    = var_scales(iv);

    for im = 1:numel(metric_list)
        metric_name  = metric_list{im};
        metric_fld   = strcat('glb_err_', ...
            regexprep(metric_name,'^local_',''), '_ml');   % e.g. glb_err_mean_ml
        metric_tag   = metric_short{im};
        metric_ttl   = metric_label{im};

        fig = figure('Visible','off');
        hold on; box on; grid on;

        for s = 1:n_scn
            series = data_all{s}.(metric_fld)(var_idx, :) * scale;
            plot(t_year_ref, series, '-s', ...
                'Color', scenario_colors(s,:), ...
                'MarkerEdgeColor', scenario_colors(s,:), ...
                'MarkerFaceColor', 'none', ...
                'LineWidth', 1.5, ...
                'MarkerSize', 7, ...
                'DisplayName', upper(scenario_list{s}));
        end

        title(['Global RMSE in ', metric_ttl, ' of ', var_name, ' vs Time'], ...
              'Interpreter', 'latex');
        ylabel(units, 'Interpreter', 'latex');
        xlabel('Year', 'Interpreter', 'latex');
        xlim([year_start, 2090]);
        set(gca, 'XTick', year_start:n_year_stats:year_end, ...
                 'FontSize', 12, ...
                 'TickLabelInterpreter', 'latex');
        legend('Interpreter','latex','Location','best');

        set(fig, 'Units', 'inches', ...
                 'Position', [1 1 10 3], ...
                 'PaperPosition', [0 0 10 3]);

        if flag_print == 1
            outname = strcat('glb_err_', metric_tag, '_', var_name, '_ssp');
            print(outname, '-dpng', '-r300');
        end
        close(fig);
    end
end
