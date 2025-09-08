
clear
close all
clc
%% Inputs
data_set = 'ssp585';
year_start = 2090;
year_end = 2099;
fname = 'times';
fsp = 30; fst = 40;
if strcmp(data_set,'era5')
    load(['../GEN2_Results/globalpdf_UVTQ_',data_set,'_500modes_cr_',num2str(year_start),'_',num2str(year_end),'_1_365.mat'])
else
    load(['../GEN2_Results/globalpdf_UVTQ_',data_set,'_rd_mem_01_01_',num2str(year_start),'_',num2str(year_end),'_1_365.mat'])
end
dx = global_edges(2,:)-global_edges(1,:);
global_edges = global_edges(1:end-1,:)+dx/2;
edges{1} = global_edges;
pdfs{1} = global_hist;
clear global_hist global_edges
if strcmp(data_set,'era5')
    load(['../GEN2_Results/globalpdf_UVTQ_',data_set,'_500modes_rd_',num2str(year_start),'_',num2str(year_end),'_1_365.mat'])
else
    load(['../GEN2_Results/globalpdf_UVTQ_',data_set,'_rd_mem_01_10_',num2str(year_start),'_',num2str(year_end),'_1_365.mat'])
end
dx = global_edges(2,:)-global_edges(1,:);
global_edges = global_edges(1:end-1,:)+dx/2;
edges{2} = global_edges;
pdfs{2} = global_hist;
clear global_hist global_edges
if strcmp(data_set,'era5')
    load(['../GEN2_Results/globalpdf_UVTQ_',data_set,'_500modes_lsdm_',num2str(year_start),'_',num2str(year_end),'_1_365.mat'])
else
    load(['../GEN2_Results/globalpdf_UVTQ_',data_set,'_lsdm_mem_01_10_',num2str(year_start),'_',num2str(year_end),'_1_365.mat'])
end
dx = global_edges(2,:)-global_edges(1,:);
global_edges = global_edges(1:end-1,:)+dx/2;
edges{3} = global_edges;
pdfs{3} = global_hist;
clear global_hist global_edges

%% Figures
units = {'m/s','m/s','K','g/kg'};
vars = {'U','V','T','Q'};
close all
line_color = {'-or','-sk','-<b'};
figure(1);close;figure(1)
tiledlayout(2,2)
for jv =1:4
    nexttile(jv)
    % figure(jv);close; figure(jv)
    for jd = 1:length(edges)
        plot(edges{jd}(:,jv),pdfs{jd}(:,jv),line_color{jd},'LineWidth',3,'MarkerIndices',[1:8:length(pdfs{jd}(:,jv))],'markersize',15); hold on
        xlabel(units{jv})
        ylabel('p')
        % title(vars{jv})
        set(gca,"FontSize",fsp,'FontName','times','YScale','log','fontname',fname)
    end
    if jv ==1
        legend('ref. 1 traj.','ref. 10 traj.','GEN^2 10 traj.')
    end
end