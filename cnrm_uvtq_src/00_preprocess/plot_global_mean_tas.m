clear;
close all;

folder_output = '../../cnrm_uvtq_data/';
folder_plot = '../../cnrm_uvtq_figs/';

scenarios = {'historical','ssp126','ssp585'};
colors = {[0.3 0.3 0.3], [0.2 0.5 0.8], [0.8 0.2 0.2]};
labels = {'Historical','SSP1-2.6','SSP5-8.5'};

figure; hold on;

for s = 1:length(scenarios)
    fname = strcat(folder_output,'global_stats/',scenarios{s},'_tas_mean.mat');
    data = load(fname);

    n_years = data.endYear - data.startYear + 1;
    years = data.startYear:data.endYear;

    % Annual mean from daily data (365 days per year)
    T_daily = data.T_glb_mean(:,1);
    T_annual = zeros(n_years,1);
    for k = 1:n_years
        idx_start = (k-1)*365 + 1;
        idx_end = k*365;
        T_annual(k) = mean(T_daily(idx_start:idx_end));
    end

    % Convert from Kelvin to Celsius
    T_annual_C = T_annual - 273.15;

    plot(years, T_annual_C, 'Color', colors{s}, 'LineWidth', 1.5, ...
        'DisplayName', labels{s});
end

xlabel('Year');
ylabel('Global Mean Temperature (\circC)');
title('CNRM-CM6-1-HR Global Mean TAS');
legend('Location','northwest');
grid on;
set(gcf,'Position',[100 100 800 500]);

if ~exist(folder_plot, 'dir')
    mkdir(folder_plot);
end
print(gcf, strcat(folder_plot,'global_mean_tas.jpg'), '-djpeg', '-r300');
