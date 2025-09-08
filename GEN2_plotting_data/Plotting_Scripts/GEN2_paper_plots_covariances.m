clear
close all
clc
%% Inputs
data_set = 'ssp126';
year_start = 2090;
year_end = 2099;
fname = 'times';

fsp = 20; fst = 30;
%% Plot local Pdfs in 4 cities
load coastlines;
if strcmp(data_set,'era5')
    file_name{1} =  ['../GEN2_Results/local_cov_UVTQ_',data_set,'_500modes_rd_',num2str(year_start),'_',num2str(year_end),'_1_365.mat'];
    % file_name{2} =  ['../GEN2_Results/local_cov_UVTQ_',data_set,'_500modes_cr_',num2str(year_start),'_',num2str(year_end),'_1_365.mat'];
    file_name{2} =  ['../GEN2_Results/local_cov_UVTQ_',data_set,'_500modes_lsdm_',num2str(year_start),'_',num2str(year_end),'_1_365.mat'];
    line_color = {'-k','-or','-<b'};
else
    % file_name{1} =  ['../GEN2_Results/local_cov_UVTQ_',data_set,'_rd_mem_01_01_',num2str(year_start),'_',num2str(year_end),'_1_365.mat'];
    file_name{1} =  ['../GEN2_Results/local_cov_UVTQ_',data_set,'_rd_mem_01_10_',num2str(year_start),'_',num2str(year_end),'_1_365.mat'];
    % file_name{3} =  ['../GEN2_Results/local_cov_UVTQ_',data_set,'_cr_mem_01_10_',num2str(year_start),'_',num2str(year_end),'_1_365.mat'];
    file_name{2} =  ['../GEN2_Results/local_cov_UVTQ_',data_set,'_lsdm_mem_01_10_',num2str(year_start),'_',num2str(year_end),'_1_365.mat'];
    line_color = {'--k','-k','-or','-<b'};
end
% Load Grid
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
% City Cooridnates [latiude (N), longitude (E)]
% Hong Kong, Los Angeles, Boston, and Athens
coords{1} = [22.3193, 114.1694]; % Hong Kong
coords{2} = [34.0549, -118.2426]; % Losa Angeles
coords{3} = [42.3555, -71.0565]; % Boston
coords{4} = [37.9838, 23.7275]; % Athens
cities_idx = [13,2,1,9];

%% Plots
load coastlines;
region_names = {'Hong Kong','Los Angeles','Boston','Athens'};
% line_color = {'r','-k','g','b'};
line_color = {'-k','-or','-<b'};
for jv = 1:2

    figure(jv);close;figure(jv)
    tiledlayout(2,4)
    if jv == 1
        sgtitle(['Covariance of U and V ',': ',num2str(year_start,'%d'),'-',num2str(year_end,'%d')],'fontsize',fst,'fontname',fname);
    elseif jv ==2
        sgtitle(['Covariance of T and Q ',': ',num2str(year_start,'%d'),'-',num2str(year_end,'%d')],'fontsize',fst,'fontname',fname);
    end
    for jr = 1:4
        [~,jlat] = min(abs(lat - coords{jr}(1)));
        [~,jlon] = min(abs(lat - coords{jr}(2)));

        for jd = 1:length(file_name)

            nexttile(jr + 4*(jd-1))
            load(file_name{jd})


            if jv ==1
                % correlation coefficient between U and V, do:
                cc_UV = local_cov(:,:,1,2) ./ sqrt(local_cov(:,:,1,1)) ./ sqrt(local_cov(:,:,2,2));
                data = cc_UV;
            elseif jv ==2
                cc_TQ =local_cov(:,:,3,4) ./ sqrt(local_cov(:,:,3,3)) ./ sqrt(local_cov(:,:,4,4));
                data = cc_TQ;
            end
            if strcmp(data_set,'era5') == 0
                data = [data(nlon/2+1:nlon,:);data(1:nlon/2,:)];
            end
            contourf(lon,lat,data.',20,'LineStyle','none'); hold on
            plot(coords{jr}(2),coords{jr}(1),'k','MarkerSize',5,'MarkerFaceColor','k','marker','diamond')
            geoshow(coastlat,coastlon,'color','k');

            colorbar
            xmin = max([-180,coords{jr}(2) - 60]);
            xmax = min([180, coords{jr}(2) + 60]);
            ymin = max([-90, coords{jr}(1) - 30]);
            ymax = min([90,  coords{jr}(1) + 30]);
            axis([xmin xmax ymin ymax]);
            clim([-1,1])
            xlabel('lon.')
            ylabel('lat.')
            if jd ==1
                if strcmp(data_set,'era5')
                    title('ERA5')
                elseif strcmp(data_set,'ssp585')
                    title('SSP585')
                elseif strcmp(data_set,'ssp126')
                    title('SSP126')
                end
            else
                title('EnC')
            end
            set(gca,"FontSize",fsp,'FontName','times','fontname',fname,'Colormap',redblue)
            clear pdfs xaxis
        end

    end

    % clear
end
clear
