%% Plot Joint PDF
clear
close all
clc
data_set = 'ssp585'
city_idx = [1];
year1 = 2090;
year2 = 2099;
%% Load Data
% RD
load(['../GEN2_Results/data_cities_',data_set,'_rd_mem_01_10_2080_2099_1_365.mat'])
data{1} = data_cities;
city{1} = cities;
% ML
load(['../GEN2_Results/data_cities_',data_set,'_lsdm_mem_01_10_2080_2099_1_365.mat'])
data{2} = data_cities;
city{2} = cities;
cities{:,3}
nt = size(data_cities,1);
day1 = (year1 - 2080)*365;
day2 = (year2 - 2080)*365;
units = {'m/s','m/s','K','g/kg'};
vars = {'U','V','T','Q'};

%% Divide into Variables for ease of use
% Dimension: (time, ensemblem city)
U{1} = squeeze(data{1}(nt/2+1:nt,:,city_idx,1));
U{2} = squeeze(data{2}(nt/2+1:nt,:,city_idx,1));

V{1} = squeeze(data{1}(nt/2+1:nt,:,city_idx,2));
V{2} = squeeze(data{2}(nt/2+1:nt,:,city_idx,2));

T{1} = squeeze(data{1}(nt/2+1:nt,:,city_idx,3));
T{2} = squeeze(data{2}(nt/2+1:nt,:,city_idx,3));

Q{1} = 1000*squeeze(data{1}(nt/2+1:nt,:,city_idx,4));
Q{2} = 1000*squeeze(data{2}(nt/2+1:nt,:,city_idx,4));
% clear data
%% Figures
nbins = 30;
nconts = 40;
lw = 5;  fs = 20; fst =35;
fname = 'times';



figure(1); close; figure(1)
xmax = 15; ymax =15;
edx = linspace(-xmax-1,xmax+1,nbins+1);
edy = linspace(-ymax-1,ymax+1,nbins+1);

tiledlayout(2,4)
sgtitle(['Joint PDF of U&V and T&Q in ',cities{city_idx,3},': ',num2str(year1,'%d'),'-',num2str(year2,'%d')],'fontsize',fst,'fontname',fname);
nexttile(1)
[jPDF,Xedges,Yedges] = histcounts2(U{1},V{1},edx,edy);
dx = Xedges(2)-Xedges(1); Xedges=Xedges(1:end-1) +dx/2;
dy = Yedges(2)-Yedges(1); Yedges=Yedges(1:end-1) +dy/2;
jPDF = jPDF/sum(jPDF(:)*dx*dy);
cmax = max(abs(jPDF(:)));
contourf(Xedges,Yedges,jPDF,nconts,'LineStyle','none')
xlabel('m/s'); ylabel('m/s'); zlabel('p'); title('RD p_{u,v}')
set(gca,'FontName','times','FontSize',fs)
colormap('jet')
xlim(xmax*[-1,1]);ylim(xmax*[-1,1])
colorbar;clim([0,cmax])

nexttile(2)
[jPDF,Xedges,Yedges] = histcounts2(U{2},V{2},edx,edy);
dx = Xedges(2)-Xedges(1); Xedges=Xedges(1:end-1) +dx/2;
dy = Yedges(2)-Yedges(1); Yedges=Yedges(1:end-1) +dy/2;
jPDF = jPDF/sum(jPDF(:)*dx*dy);
contourf(Xedges,Yedges,jPDF,nconts,'LineStyle','none')
xlabel('m/s'); ylabel('m/s'); zlabel('p'); title('ML p_{u,v}')
set(gca,'FontName','times','FontSize',fs)
colormap('jet')
xlim(xmax*[-1,1]);ylim(ymax*[-1,1])
colorbar;clim([0,cmax])


% Temperature and humidity
% figure(2); close; figure(2)
xmax = 15;ymax = 9;
edx = linspace(-xmax-1,xmax+1,nbins+1);
edy = linspace(-ymax-1,ymax+1,nbins+1);

% tiledlayout(2,4)
% sgtitle(['Joint PDF of T- Q in ',cities{city_idx,3},': ',num2str(year_start,'%d'),'-',num2str(year_end,'%d')],'fontsize',fst,'fontname',fname);

nexttile(5)
[jPDF,Xedges,Yedges] = histcounts2(T{1},Q{1},edx,edy);
dx = Xedges(2)-Xedges(1); Xedges=Xedges(1:end-1) +dx/2;
dy = Yedges(2)-Yedges(1); Yedges=Yedges(1:end-1) +dy/2;
jPDF = jPDF/sum(jPDF(:)*dx*dy);
cmax = max(abs(jPDF(:)));
contourf(Xedges,Yedges,jPDF,nconts,'LineStyle','none')
xlabel('K'); ylabel('g/kg'); zlabel('p'); title('RD p_{T,Q}')
set(gca,'FontName','times','FontSize',fs)
colormap('jet')
xlim(xmax*[-1,1]);ylim(ymax*[-1,1])
colorbar;clim([0,cmax]);
% axis square

% figure(3); close; figure(3)
% sgtitle(['Joint PDF of T- Q in ',cities{city_idx,3},': ',num2str(year_start,'%d'),'-',num2str(year_end,'%d')],'fontsize',fst,'fontname',fname);

nexttile(6)
[jPDF,Xedges,Yedges] = histcounts2(T{2},Q{2},edx,edy);
dx = Xedges(2)-Xedges(1); Xedges=Xedges(1:end-1) +dx/2;
dy = Yedges(2)-Yedges(1); Yedges=Yedges(1:end-1) +dy/2;
jPDF = jPDF/sum(jPDF(:)*dx*dy);
contourf(Xedges,Yedges,jPDF,nconts,'LineStyle','none')
xlabel('K'); ylabel('g/kg'); zlabel('p'); title('ML p_{T,Q}')
set(gca,'FontName','times','FontSize',fs)
colormap('jet')
xlim(xmax*[-1,1]);ylim(ymax*[-1,1])
colorbar;clim([0,cmax]);
% axis square


