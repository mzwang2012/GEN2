clear;
close all;
%% verify normalized data
run('input_params.m');
fileid = '1.2_2.0_0.0_0.0';
n_var = 4;
% flag_circshift = false;
% folder_input = '/home/x-mwang8/scratch/DM_ERA5_3hr/CliMAgen.jl/500modes_UVTQ/data/';
folder_input = strcat(folder_normalized,'output_',fileid,'/');
file_input = strcat(folder_input,'data_',fileid,'_context.hdf5');
folder_output = '../../../cnrm_uvtq_figs/';
n_channel = 2*n_var;

kk = 1500;
lon = h5read(file_input,"/lon");
lat = h5read(file_input,"/lat");
n_lon = length(lon);
n_lat = length(lat);
snap_tmp = h5read(file_input,"/snapshots",[1,1,1,kk],[n_lon,n_lat,n_channel,1]);

if(flag_circshift)
    lon_plot = [lon(n_lon/2+1:n_lon)-360;lon(1:n_lon/2)];
else
    lon_plot = lon;
end
for m = 1:n_var
figure;
subplot(2,1,1);
contourf(lon_plot,lat,snap_tmp(:,:,m)',20,'linestyle','none');
colorbar;
colormap(jet);
title('RD');

subplot(2,1,2);
contourf(lon_plot,lat,snap_tmp(:,:,m+n_var)',20,'linestyle','none');
colorbar;
colormap(jet);
title('CR');

print(strcat(folder_output,'snap_',num2str(m,'%d')),'-djpeg','-r100');
close;

%% PDF
figure;
subplot(2,1,1);
snapshots = h5read(file_input,"/snapshots",[1,1,m,1],[n_lon,n_lat,1,Inf]);
data = snapshots(:);
histogram(data);
% set(gca,'YScale','Log');
xlim([-4 4]);
title('RD');

subplot(2,1,2);
snapshots = h5read(file_input,"/snapshots",[1,1,m+n_var,1],[n_lon,n_lat,1,Inf]);
data = snapshots(:);
histogram(data);
xlim([-4 4]);
title('CR');
% set(gca,'YScale','Log');

print(strcat(folder_output,'pdf_',num2str(m,'%d')),'-djpeg','-r100');
close;

end
