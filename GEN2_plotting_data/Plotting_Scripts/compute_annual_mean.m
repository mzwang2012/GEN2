clear
close all
clc
years = [1979:1:2018];
data_folder = 'UVTQF8_Tau36_Emulator_50modes'
data_set = 'UVTQF8_Tau36_Emulator_50modes'
ext =''
model ='dsCLIMNet0c3'
lvl = 72;

%% read lat lon
source = ['../CLIM30_Struct/CLIM30_Level71_Year1979_240x120_k4.nc'];
lat =  ncread(source,'lat_struct');
lon =  ncread(source,'lon_struct');
ncdisp(source);
%%
for epochs = [200]
    disp(['epochs = ', num2str(epochs)])
    T_eval = length(years);
    Um = zeros(240,120,T_eval);Vm = zeros(240,120,T_eval);Tm = zeros(240,120,T_eval);Qm = zeros(240,120,T_eval);
    for j = 1:length(years)

        year = years(j);
        disp(num2str(year))
        if strcmp(data_set,'ERA5') || strcmp(data_set,'CLIM30') || strcmp(data_set,'Rnudged') || strcmp(data_set,'Nudged') || strcmp(data_set,'UVTQ8_Emulator_50modes') || strcmp(data_set,'UVTQ8_Emulator_500modes') || strcmp(data_set,'UVTQ8_Tau36_Emulator_50modes') || strcmp(data_set,'UVTQ8_Tau36_Emulator_500modes') || strcmp(data_set,'UVTQF8_Tau36_Emulator_50modes') || strcmp(data_set,'UVTQF8_Tau36_Emulator_500modes') || strcmp(data_set,'UVTQF_ERA5')
            source = ['../',data_folder,'_Struct',ext,'/',data_set,'_Level',num2str(lvl-1),'_Year',num2str(year),'_240x120_k4.nc'];
        else
            source = ['../',data_folder,'_Struct',ext,'/',data_set,'_Level',num2str(lvl-1),'_Year',num2str(year),'_240x120_k4_',model,'_epochs',num2str(epochs),'.nc'];
        end
        % finfo = ncinfo(source);
        % ncdisp(source);
        Uj = ncread(source,'U');
        Um(:,:,j) = squeeze(mean(Uj,3));
        clear Uj
        Vj = ncread(source,'V');
        Vm(:,:,j) = squeeze(mean(Vj,3));
        clear Vj
        Tj = ncread(source,'T');
        Tm(:,:,j) = squeeze(mean(Tj,3));
        clear Tj
        Qj = ncread(source,'Q');
        Qm(:,:,j) = squeeze(mean(Qj,3));
        clear Qj
        % figure(1)
        % contourf(lon,lat,squeeze(mean(Qm,3)),'LineStyle','none')
        % set(gca,'fontsize',25,'fontname','times')
        % colormap('REDBLUE')






    end
    %%
    if strcmp(data_set,'ERA5') || strcmp(data_set,'CLIM30') || strcmp(data_set,'Rnudged') || strcmp(data_set,'Nudged') || strcmp(data_set,'UVTQ8_Emulator_50modes') || strcmp(data_set,'UVTQ8_Emulator_500modes') || strcmp(data_set,'UVTQ8_Tau36_Emulator_50modes') || strcmp(data_set,'UVTQ8_Tau36_Emulator_500modes') || strcmp(data_set,'UVTQF8_Tau36_Emulator_50modes') || strcmp(data_set,'UVTQF8_Tau36_Emulator_500modes') || strcmp(data_set,'UVTQF_ERA5')
        file_name = ['../',data_folder,'_Struct',ext,'/mean_',num2str(T_eval),'y_',data_set,'_level',num2str(lvl),'.mat'];

    else
        file_name = ['../',data_folder,'_Struct',ext,'/mean_',num2str(T_eval),'y_',data_set,'_level',num2str(lvl),'_',model,'_epochs',num2str(epochs),'.mat'];
    end

    save(file_name,'Um','Vm','Tm','Qm','lat','lon','years')
end
%% Plots
% figure(1)
% contourf(lon,lat,squeeze(mean(Qm,3)),'LineStyle','none')
% set(gca,'fontsize',25,'fontname','times')
% colormap('REDBLUE')

%%
% lat_struct = lat; lon_struct = lon;
% save('clim_grid.mat','lat_struct','lon_struct')