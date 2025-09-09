clear
close all
%clc
%% Inputs
data_set = 'era5';
year_start = 1979;
year_end = 2018;
fname = 'times';
var_inds = [1];
fsp = 20; fst = 30;
%% Plot local Pdfs in 4 cities
load coastlines;
if strcmp(data_set,'era5')
    file_name{1} =  ['../GEN2_Results/corrx_city_UVTQ_',data_set,'_500modes_rd_',num2str(year_start),'_',num2str(year_end),'_1_365.mat'];
    file_name{2} =  ['../GEN2_Results/corrx_city_UVTQ_',data_set,'_500modes_cr_',num2str(year_start),'_',num2str(year_end),'_1_365.mat'];
    file_name{3} =  ['../GEN2_Results/corrx_city_UVTQ_',data_set,'_500modes_lsdm_',num2str(year_start),'_',num2str(year_end),'_1_365.mat'];
    line_color = {'-k','-or','-<b'};
    title_vec = {'ERA5','Gauss. Emul.','GEN^2'};
else
    % file_name{1} =  ['../GEN2_Results/corrx_city_UVTQ_',data_set,'_rd_mem_01_01_',num2str(year_start),'_',num2str(year_end),'_1_365.mat'];
    file_name{1} =  ['../GEN2_Results/corrx_city_UVTQ_',data_set,'_rd_mem_01_10_',num2str(year_start),'_',num2str(year_end),'_1_365.mat'];
    % file_name{3} =  ['../GEN2_Results/corrx_city_UVTQ_',data_set,'_cr_mem_01_10_',num2str(year_start),'_',num2str(year_end),'_1_365.mat'];
    file_name{2} =  ['../GEN2_Results/corrx_city_UVTQ_',data_set,'_lsdm_mem_01_10_',num2str(year_start),'_',num2str(year_end),'_1_365.mat'];
    line_color = {'--k','-k','-or','-<b'};
    title_vec = {'Ref.','GEN^2'};
end

load(['../GEN2_Results/clim_grid_',data_set,'.mat'])
if strcmp(data_set,'era5')
    lat  = lat_struct(1,:);
    lon  = lon_struct(:,1);
    nlon = length(lon);nlat = length(lat);
end
if min(lon)==0
    nlon = length(lon);nlat = length(lat);
    lon = lon-180;

    lat = lat.';
    % coastlon = coastlon -180;
end
units = {'m/s','m/s','K','g/kg'};
vars = {'U','V','T','Q'};
pf = [1,1,1,1000]; % Unit scaling factor - converts humidity kg/kg into g/kg
%City Cooridnates [latiude (N), longitude (E)]
%Hong Kong, Los Angeles, Boston, and Athens
coords{1} = [22.3193, 114.1694]; % Hong Kong
coords{2} = [34.0549, -118.2426]; % Los Angeles
coords{3} = [42.3555, -71.0565]; % Boston
coords{4} = [37.9838, 23.7275]; % Athens
region_names = {'Hong Kong','Los Angeles','Boston','Athens'};
cities_idx = [13,2,1,9];


% coords{1} = [6.52,3.38]; % Lagos
% coords{2} = [35.69,51.38]; % Lagos
% region_names = {'Lagos','Tehran'};
% cities_idx = [19,15];






%% Plots
% worldmap('world');
% load coastlines;

% line_color = {'r','-k','g','b'};
line_color = {'-k','-or','-<b'};
for jv = var_inds

    figure(jv);close;figure(jv)
    tiledlayout(3,4)
    sgtitle(['Two Point Correlation of ',vars{jv},': ',num2str(year_start,'%d'),'-',num2str(year_end,'%d')],'fontsize',fst,'fontname',fname);
    for jr = 1:length(coords)
        [~,jlat] = min(abs(lat - coords{jr}(1)));
        [~,jlon] = min(abs(lat - coords{jr}(2)));

        for jd = 1:length(file_name)

            nexttile(jr + 4*(jd-1))
            load(file_name{jd});



            data = squeeze(uvtq_corr_x(:,:,cities_idx(jr),jv));
            if strcmp(data_set,'era5') == 0
                data = [data(nlon/2+1:nlon,:);data(1:nlon/2,:)];
            end
            k = cities_idx(jr);
            contourf(lon,lat,data.',20,'LineStyle','none'); hold on
            % plot(lon(idx_lon(k)),lat(idx_lat(k)),'k','MarkerSize',5,'MarkerFaceColor','k','marker','diamond')
            plot(coords{jr}(2),coords{jr}(1),'k','MarkerSize',5,'MarkerFaceColor','k','marker','diamond')

            geoshow(coastlat,coastlon,'color','k');


            colorbar

            % xmin = max([-180,lon(idx_lon(k)) - 60]);
            % xmax = min([180, lon(idx_lon(k)) + 60]);
            xmin = max([-180,coords{jr}(2) - 60]);
            xmax = min([180, coords{jr}(2) + 60]);
            ymin = max([-90, lat(idx_lat(k)) - 30]);
            ymax = min([90,  lat(idx_lat(k)) + 30]);



            axis([xmin xmax ymin ymax]);
            clim([-1,1])
            xlabel('lon.')
            ylabel('lat.')
            title(title_vec{jd});
            % if jd ==1
            %     if strcmp(data_set,'era5')
            %         title('ERA5')
            %     elseif strcmp(data_set,'ssp585')
            %         title('SSP585')
            %     elseif strcmp(data_set,'ssp126')
            %         title('SSP126')
            %     end
            % elseif jd == 2 && strcmp(data_set,'era5') && length(data_set) == 3
            %     title('Gauss. Emul.')
            % else
            %     title('GEN^2')
            % end
            set(gca,"FontSize",fsp,'FontName','times','fontname',fname,'Colormap',redblue);
            set(gcf,'Units','inches',...
                'Position',[1 1 16 8],'PaperPosition',[0 0 18 9]);
            print(strcat('../../cmip6_figs/two_point_',vars{jv}),'-djpeg','-r100');
            clear pdfs xaxis
        end

    end

    % clear
end
%%
%% Plots 2
% worldmap('world');
% load coastlines;
% line_color = {'r','-k','g','b'};
line_color = {'-k','-or','-<b'};
jv = 1;
var_inds =[1,2,3,4];
title_vec = {'Gauss. Emul.','GEN^2'};
coords
length(coords)
for jr = 1:length(coords)
    [~,jlat] = min(abs(lat - coords{jr}(1)));
    [~,jlon] = min(abs(lat - coords{jr}(2)));
    figure(10+jr);close;figure(10+jr)
    tiledlayout(2,4)
    sgtitle(['Bias in Two Point Correlations in ',region_names{jr},': ',num2str(year_start,'%d'),'-',num2str(year_end,'%d')],'fontsize',fst,'fontname',fname);
    for jv = var_inds
        for jd = 1:2
            % Load Data
            nexttile(jv + 4*(jd-1))
            load(file_name{jd+1});
            data1 = squeeze(uvtq_corr_x(:,:,cities_idx(jr),jv));
            load(file_name{1});
            data0 = squeeze(uvtq_corr_x(:,:,cities_idx(jr),jv));
            % Bias
            data = (data1-data0); 
            if jd ==1
            mcb = max(abs(data(:)));
            end
            if strcmp(data_set,'era5') == 0
                data = [data(nlon/2+1:nlon,:);data(1:nlon/2,:)];
            end
            % Plot
            k = cities_idx(jr);
            contourf(lon,lat,data.',20,'LineStyle','none'); hold on
            plot(coords{jr}(2),coords{jr}(1),'k','MarkerSize',5,'MarkerFaceColor','k','marker','diamond')
            geoshow(coastlat,coastlon,'color','k');
            colorbar
            xmin = max([-180,coords{jr}(2) - 60]);
            xmax = min([180, coords{jr}(2) + 60]);
            ymin = max([-90, lat(idx_lat(k)) - 30]);
            ymax = min([90,  lat(idx_lat(k)) + 30]);



            axis([xmin xmax ymin ymax]);
            clim([-1,1]*mcb)
            xlabel('lon.')
            ylabel('lat.')
            title(title_vec{jd});
            set(gca,"FontSize",fsp,'FontName','times','fontname',fname,'Colormap',redblue);
            set(gcf,'Units','inches',...
                'Position',[1 1 16 8],'PaperPosition',[0 0 18 9]);
            clear pdfs xaxis
        end
    end
    print(strcat('../../cmip6_figs/two_point_bias_',num2str(jr,'%d')),'-djpeg','-r100');
end
%clear