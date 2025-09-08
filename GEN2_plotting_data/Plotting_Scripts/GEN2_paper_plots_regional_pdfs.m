clear
close all
clc
%% Inputs
data_set = 'era5';
data_set2 = 'ssp585';
year_start = 1979;
year_end = 2018;
fname = 'times';
var_inds = [1,2,3,4];
fsp = 25; fst = 25;
plot_v = 1; % 1 plots temperature for four cities, 2 plots 4 variables for 1 city
%% Plot local Pdfs in 4 cities
if strcmp(data_set,'era5')
    file_name{1} =  ['../GEN2_Results/localpdf_UVTQ_',data_set,'_500modes_rd_',num2str(year_start),'_',num2str(year_end),'_1_365.mat'];
    file_name{2} =  ['../GEN2_Results/localpdf_UVTQ_',data_set,'_500modes_cr_',num2str(year_start),'_',num2str(year_end),'_1_365.mat'];
    file_name{3} =  ['../GEN2_Results/localpdf_UVTQ_',data_set,'_500modes_lsdm_',num2str(year_start),'_',num2str(year_end),'_1_365.mat'];
    line_color = {'-k','-or','-<b'};
else
    file_name{1} =  ['../GEN2_Results/localpdf_UVTQ_',data_set,'_rd_mem_01_10_',num2str(year_start),'_',num2str(year_end),'_1_365.mat'];
    file_name{2} =  ['../GEN2_Results/localpdf_UVTQ_',data_set,'_rd_mem_01_01_',num2str(year_start),'_',num2str(year_end),'_1_365.mat'];
    file_name{3} =  ['../GEN2_Results/localpdf_UVTQ_',data_set,'_lsdm_mem_01_10_',num2str(year_start),'_',num2str(year_end),'_1_365.mat'];

    % file_name{4} =  ['../GEN2_Results/localpdf_UVTQ_',data_set2,'_rd_mem_01_01_',num2str(year_start),'_',num2str(year_end),'_1_365.mat'];
    % file_name{5} =  ['../GEN2_Results/localpdf_UVTQ_',data_set2,'_rd_mem_01_10_',num2str(year_start),'_',num2str(year_end),'_1_365.mat'];
    % file_name{6} =  ['../GEN2_Results/localpdf_UVTQ_',data_set2,'_lsdm_mem_01_10_',num2str(year_start),'_',num2str(year_end),'_1_365.mat'];
    %

    line_color = {'-sk','-or','-<b','-sk','-or','-<b'};
end


load(['../GEN2_Results/clim_grid_',data_set,'.mat'])
if strcmp(data_set,'era5')
    lat  = lat_struct(1,:);
    lon  = lon_struct(:,1);
end
units = {'m/s','m/s','K','g/kg'};
vars = {'U','V','T','Q'};
pf = [1,1,1,1000]; % Unit scaling factor - converts humidity kg/kg into g/kg
% City Cooridnates [latiude (N), longitude (W)]
% Hong Kong, Los Angeles, Boston, and Athens
if strcmp(data_set,'era5')
    lon0 = 0;
else
    lon0 = 180;
end
coords{1} = [22.3193, lon0+114.1694]; % Hong Kong
coords{2} = [34.0549, lon0-118.2426]; % Los Angeles
coords{3} = [42.3555, lon0-71.0565]; % Boston
coords{4} = [37.9838, lon0+23.7275]; % Athens
coords{5} = [-69.9, 161.2]; % Cherry Orchard
region_names = {'Hong Kong','Los Angeles','Boston','Athens','Cherry Orchard'};

% 
% coords{1} = [6.52,lon0+3.38]; % Lagos
% coords{2} = [35.69,lon0+51.38]; % Lagos
% region_names = {'Lagos','Tehran'};



%% Plots
if plot_v == 1
    nsm =1;
    for jv = var_inds

        figure(jv);close;figure(jv)
        tiledlayout(2,2)
        % sgtitle(['Local Probability Density of ',vars{jv},': ',num2str(year_start,'%d'),'-',num2str(year_end,'%d')],'fontsize',fst,'fontname',fname);
        for jr = 1:4
            [~,jlat] = min(abs(lat - coords{jr}(1)));
            [~,jlon] = min(abs(lat - coords{jr}(2)));
            nexttile(jr)
            for jd = 1:length(file_name)
                load(file_name{jd})
                pdfs = squeeze(local_hist(:,jlon,jlat,jv));
                xaxis = pf(jv)*squeeze(local_edges(:,jlon,jlat,jv));
                dx = xaxis(2)-xaxis(1); xaxis = xaxis(1:end-1)+dx/2;
                pdfs = pdfs/trapz(xaxis,pdfs);
                [xaxis,pdfs] = trunc_smooth(xaxis,pdfs,10,1e-4);
                plot(xaxis,smooth(pdfs,nsm),line_color{jd},'linewidth',3,'MarkerIndices',[1:8:length(pdfs)],'markersize',15); hold on
                xlabel(units{jv})
                ylabel('p')
                xlim([-1,1]*max(xaxis))
                yticks([1e-4,1e-2,1])
                title(region_names{jr})
                set(gca,"FontSize",fsp,'FontName','times','YScale','log','fontname',fname)
                % set(gca,'XScale','log');
                % xlim([2,10])
                clear pdfs xaxis
                grid on
            end
            if jr ==1
                if strcmp(data_set,'era5')
                    legend('RD','CR','ML(CR)')
                else
                    legend('Ref (n = 10)','Ref (n = 1)','GEN^2 (n = 10)','fontsize',30,'fontname','times')
                end
            end
        end
    end
end

%% Plots version 2
face_color = {'red','black','blue'};
ymin = [1e-4,1e-4,1e-3,1e-3];
if plot_v == 2
    var_inds = [1,2,3,4];
    for jr = 1:4

        figure(10+jr);close;figure(10+jr)
        tiledlayout(2,2)
        sgtitle(['Distribution of Climate Variables in ',region_names{jr},': ',num2str(year_start,'%d'),'-',num2str(year_end,'%d')],'fontsize',fst,'fontname',fname);
        for jjv = 1:length(var_inds)
            jv = var_inds(jjv);
            [~,jlat] = min(abs(lat - coords{jr}(1)));
            [~,jlon] = min(abs(lat - coords{jr}(2)));
            nexttile(jjv)
            for jd = 1:length(file_name)
                load(file_name{jd})
                pdfs = squeeze(local_hist(:,jlon,jlat,jv));
                xaxis = pf(jv)*squeeze(local_edges(:,jlon,jlat,jv));
                dx = xaxis(2)-xaxis(1); xaxis = xaxis(1:end-1)+dx/2;
                pdfs = pdfs/trapz(xaxis,pdfs);
                if jd > 3
                    pdfs = pdfs*1000;
                end
                [xaxis,pdfs] = trunc_smooth(xaxis,pdfs,10,1e-4);
                plot(xaxis,smooth(pdfs,1),line_color{jd},'linewidth',2,'MarkerIndices',[1:8:length(pdfs)],'markersize',15); hold on
                
                % histogram(smooth(pdfs,1),xaxis,'FaceColor',face_color{jd},'FaceAlpha',0.5)
                xlabel(units{jv})
                ylabel('p')
                yticks([1e-4,1e-2,1,100])
                ylim([ymin(jjv),1])
                % axis square
                title(vars{jv})
                set(gca,"FontSize",fsp,'FontName','times','YScale','log','fontname',fname)
                grid on
                clear pdfs xaxis
            end
            % if jr ==1
            %     if strcmp(data_set,'era5')
            %         legend('RD','CR','ML(CR)')
            %     else
            %         legend('Ref (n = 10)','Ref (n = 1)','GEN^2 (n = 10)','fontsize',30,'fontname','times')
            %     end
            % end
        end
    end
end


%%

clear