%% Data Input
clear;
close all;
clc

% Data Set
data = 'sEM500F';
day_start = 1;day_end = 365;
year_start = 2007;
year_end = 2014;


fname = 'times';
% Data Sets to plot:
% First entry is the "reference" from which errors are computed
% Second entry is the "baseline" from which improvment of errors is based

opts = {'era5','ml40'};
model = {'','DM'}
epochs = [0,200];
names = {'ERA5','GEN2'};
train_tau = {0,'06','06','06'}
% Variables to plot: select 1,2,3,4 for U,V,T,Q respectivly
vars_to_plot = [1];





%% Other options
path_output = '../Statistics/';
% path_output = 'D:\E3SM_Data\30yeartrain\Statistics/';
n_rnd = [2,2,2,2];
fs = 40;
fst = 25;
lw = 3;
pc ={'b','g','r','cy'};
n_year_training = 8;

n_year_stats = year_end - year_start + 1;

load('clim_grid.mat');
[n_lon,n_lat] = size(lon_struct);
lon = lon_struct(:,1);
lat = lat_struct(1,:)';
% load('coastlines.mat');
var_list = ['U','V','T','Q'];
var_long_list = {'Zonal Wind','Meridional Wind','Temperature','Humidity'};
unit_list ={'m/s','m/s','K','g/kg'};
% var_long_list = var_long_list{vars_to_plot}



%% load stats
for j =1:length(opts)
    % if strcmp(opts{j},'cr_new')
    %     path_output = '../Statistics/Old_Emulator_Results/';
    % else
    %     path_output = '../Statistics/';
    % end
   if strcmp(opts{j},'cr_short')
       opts{j} = 'cr'
        year_start = 2007; year_end = 2014;
    else
        year_start = 1979; year_end = 2018;
    end


    if strcmp(opts{j},'ml') || strcmp(opts{j},'ml_ms') || strcmp(opts{j},'ml40')
        filename = strcat(path_output,'Kiladis_Spectrum_',data,'_',opts{j},'_',model{j},'_',num2str(epochs(j)),'_',num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',num2str(day_start,'%d'),'_',num2str(day_end),'_Train_Tau',num2str(train_tau{j}),'.mat');
    elseif strcmp(opts{j},'gcm_ml')
        filename = strcat(path_output,'Kiladis_Spectrum_',data,'_',opts{j},'_',model{j},'_',num2str(epochs(j)),'_',num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
    elseif strcmp(opts{j},'rd_train')
        filename = strcat(path_output,'Kiladis_Spectrum_',data,'_','rd','_',num2str(2007,'%d'),'_',num2str(2014,'%d'),'_',num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
    else
        filename = strcat(path_output,'Kiladis_Spectrum_',data,'_',opts{j},'_',num2str(year_start,'%d'),'_',num2str(year_end,'%d'),'_',num2str(day_start,'%d'),'_',num2str(day_end),'.mat');
    end
    load(filename,'space_time_spectrum','k','f');
    % change humidity units from kg/kg to g/kg
    f = f*24;
    T = 1./f;
    % i1 = length(T)/2 +1;
    % i2 = i1+1000;

    [~,i1] = min(abs(f - 0));
    [~,i2] = min(abs(f - 1));
    [~,j1] = min(abs(k + 20));
    [~,j2] = min(abs(k - 20));
    j1=1;j2 = length(k);
    PS{j} = (space_time_spectrum(j1:j2,i1:i2,:));

    f = f(i1:i2);
    T = T(i1:i2);
    k = k(j1:j2); k =-k;
    clear space_time_spectrum
end



%% Background
for m = vars_to_plot
    for j = 1:length(opts)
        bg = squeeze(PS{j}(:,:,m));
        for i =1:10
            bg = smoothdata2(bg,"movmean",3);
        end
        PSb{j}(:,:,m) = bg;
        PSf{j}(:,:,m) = PS{j}(:,:,m)./PSb{j}(:,:,m);
    end
end

%% Plots
T(isinf(T))= [];
T(isnan(T))= [];

close all
plot_number = [1,2,5,3,6];
% plot_number = [1,2,4];
nvec = logspace(-6,0,20);
nvec2 = logspace(-6,0,200);
% nvec =20; nvec2 =nvec;
for m = vars_to_plot
    figure(m);close;figure(m)
    tiledlayout(1,2)
    for j = 1:length(opts)
        nexttile(plot_number(j))
        cmax = max(squeeze(PS{1}(:,:,m)),[],'all');
        contourf(k,f,squeeze(PS{j}(:,:,m))'/cmax,nvec2,'LineStyle','none'); hold on
        % contour(k,f,squeeze(PS{1}(:,:,m))'/cmax,nvec,'k','LineWidth',1)
        set(gca,'ColorScale','log','FontName','times','FontSize',fs)
        set(gca,'YScale','linear')
        xlim([-15,15]);
        ylim([0,0.5]);
        xlabel('Zonal Wavenumber');
        ylabel('Temporal Frequency')
        title(names{j})

        colormap('jet')

        cmin = min(squeeze(PS{1}(:,:,m)),[],'all');
        cmax = max(squeeze(PS{1}(:,:,m)),[],'all');
        clim([10^-4,1])

        colorbar
    end
    sgtitle([var_long_list{m},' Kiladis Spectrum ',num2str(year_start,'%d'),'-',num2str(year_end,'%d')],'fontsize',fst,'fontname',fname);
end

%% Fluctuation Plots
nvec = logspace(-1,0,100);
nvec2 = logspace(-6,0,200);
for m = vars_to_plot
    figure(10+m);close;figure(10+m)
    tiledlayout(1,2)
    for j = 1:length(opts)
        nexttile(plot_number(j))
        cmax = max(squeeze(PSf{j}(:,4:75,m)),[],'all');
        plot_vals = squeeze(PSf{j}(:,4:75,m))'/cmax;
        length(isnan(plot_vals(:)))
        contourf(k,f(4:75),plot_vals,nvec,'LineStyle','none'); hold on
        % contour(k,f(4:75),1-squeeze(PSf{1}(:,4:75,m))'/cmax,nvec,'k','LineWidth',1)
        set(gca,'ColorScale','log','FontName','times','FontSize',fs)
        set(gca,'YScale','log')
        xlim([-15,15]);
        ylim([0,0.5]);
        xlabel('Zonal Wavenumber');
        ylabel('Temporal Frequency')
        title(names{j})

        colormap('jet')

        c1 = min(squeeze(PSf{1}(:,4:75,m)),[],'all');
        c2 = max(squeeze(PSf{1}(:,4:75,m)),[],'all');
        clim([0.2,0.8])

        colorbar
    end
    sgtitle([var_long_list{m},' Peak Kiladis Spectrum ',num2str(year_start,'%d'),'-',num2str(year_end,'%d')],'fontsize',fst,'fontname',fname);
end

%% Background Plots
nvec = logspace(-5,0,20);
nvec2 = logspace(-5,0,200);
for m = vars_to_plot
    figure(100+m);close;figure(100+m)
    tiledlayout(1,2)
    for j = 1:length(opts)
        nexttile(plot_number(j))
        cmax = max(squeeze(PSb{1}(:,:,m)),[],'all');
        contourf(k,f,squeeze(PSb{j}(:,:,m))'/cmax,nvec2,'LineStyle','none'); hold on
        % contour(k,f,squeeze(PSb{1}(:,:,m))'/cmax,nvec,'k','LineWidth',1)
        set(gca,'ColorScale','log','FontName','times','FontSize',fs)
        set(gca,'YScale','linear')
        xlim([-15,15]);
        ylim([0,0.5]);
        xlabel('Zonal Wavenumber');
        ylabel('Temporal Frequency')
        title(names{j})

        colormap('jet')

        cmin = min(squeeze(PSb{1}(:,:,m)),[],'all');
        cmax = max(squeeze(PSb{1}(:,:,m)),[],'all');
        % caxis([10^-3,cmax])

        colorbar
    end
    sgtitle([var_long_list{m},' Background Kiladis Spectrum ',num2str(year_start,'%d'),'-',num2str(year_end,'%d')],'fontsize',fst,'fontname',fname);
end

%% Compute Errors
for m = 1:4
    for j = 1:length(opts)
        error = abs(log(squeeze(PS{j}(:,:,m)))-log(squeeze(PS{1}(:,:,m))));
        error = mean(error,'all');
        wk_bias(j,m) = error;

    end
end

wk_bias
% clear

