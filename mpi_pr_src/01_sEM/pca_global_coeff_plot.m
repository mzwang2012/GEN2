%% After running "pca_global_coeff_compute.m", run this script to plot the time series of PCA coefficients.

clear;
close all;

run("input_params.m");

% Load historical and ssp585 coefficients
load(fullfile(folder_output,'coeff_historical_01.mat'));
coeff_historical = coeff;
load(fullfile(folder_output,'coeff_ssp585_01.mat'));
coeff_ssp585 = coeff;

% Combine the coefficients into a single matrix
coeff_combined = [coeff_historical; coeff_ssp585];

%% verify the variance of coeff_combined is correct
load(file_mode,'lambda');
n_years = endYear - startYear + 1;
lambda = lambda / (nsteps*n_years);

coeff_var = var(coeff_combined,0,1)';

error = coeff_var - lambda(1:size(coeff_var,1));
% print all the elements of error
disp(error./coeff_var);

%% Plot the time series of PCA coefficients, mode 1, 2, 10 into one plot
% set time axis: number of days since 1950
time = (1:nsteps*n_years)';
figure;
plot(time,coeff_combined(:,1),'r','linewidth',0.5);
hold on;
plot(time,coeff_combined(:,2),'b','linewidth',0.5);
plot(time,coeff_combined(:,10),'g','linewidth',0.5);
legend('mode 1','mode 2','mode 10');
xlabel('Year');
ylabel('PCA coefficient');
% set x axis to be in years
set(gca,'xtick',[1:365*10:nsteps*n_years]);
set(gca,'xticklabel',[startYear:10:endYear]);
% adjust x axis to show 2010 to 2020 
% xlim([(2010-startYear)*nsteps+1,(2020-startYear)*nsteps+1]);
% adjust the figure size to be wide and short
set(gcf,'Units','inches',...
    'Position',[1 1 12 2.5]);
% Save the plot
print(strcat(folder_plot,'pca_coeff_time_series'),'-djpeg','-r200');