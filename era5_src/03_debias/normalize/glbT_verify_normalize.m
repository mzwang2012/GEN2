clear;
close all;
%% verify normalized data
fileid = '1.0_2.0_0.0_0.0';
n_var = 4;
% folder_input = '/home/x-mwang8/scratch/DM_ERA5_3hr/CliMAgen.jl/500modes_UVTQ/data/';
folder_input = strcat('output_',fileid,'/');
file_input = strcat(folder_input,'data_',fileid,'_context.hdf5');
folder_output = strcat('output_',fileid,'/');
n_channel = n_var + 1;

kk = 1500;
lon = h5read(file_input,"/lon");
lat = h5read(file_input,"/lat");
n_lon = length(lon);
n_lat = length(lat);
snap_tmp = h5read(file_input,"/snapshots",[1,1,1,kk],[n_lon,n_lat,n_channel,1]);

for m = 1:n_channel
figure;
contourf(lon,lat,snap_tmp(:,:,m)',20,'linestyle','none');
colorbar;
colormap(jet);

print(strcat(folder_output,'snap_',num2str(m,'%d')),'-djpeg','-r100');
close;

%% PDF
figure;
snapshots = h5read(file_input,"/snapshots",[1,1,m,1],[n_lon,n_lat,1,Inf]);
data = snapshots(:);
histogram(data);
print(strcat(folder_output,'pdf_',num2str(m,'%d')),'-djpeg','-r100');
close;

end