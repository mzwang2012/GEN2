clear;
close all;

opt = 2;  % 0 for computing mean and std, and store them
          % 1 for removing the mean, normalizing by 1/std, and store
          % fluctuations
          % 2 for removing the mean, then normalize by 2sigma.
          % 3 for minmax scaling, as in Tobias & Katherine 2023
          % 4 for computing sigma_max, defined as the maximum value of L2
          % difference between any two snapshots

model = 'sEM'; % set as 'e3sm' or 'sEM';
nudge = 'cr'; % set as 'cr' for free-running data
            % set as 'rnu' for nudged & spectra corrected data
fileid_train = '1.2_2.0_0.0_0.0';
alpha = '1.2';
flag_circsfhit = true;

hdf5_startYear = 2010;
hdf5_endYear = 2099;
hdf5_skipYear = 10;
mem_start = 1;
mem_end = 10;

scenario = 'ssp245';

opt_clim_mean = 0; % 1 for processing the full field, 0 for processing the fluctuations
if(opt_clim_mean == 0)
    str_f = 'F';
elseif(opt_clim_mean == 1)
    str_f = '';
end
if(strcmp(scenario,'ssp585'))
    gamma_ssp = 1.0;
elseif(strcmp(scenario,'ssp370'))
    gamma_ssp = 2.0;
elseif(strcmp(scenario,'ssp245'))
    gamma_ssp = 3.0;
elseif(strcmp(scenario,'ssp126'))
    gamma_ssp = 4.0;
end

tau = 6;
n_mode = 500;
folder_input = 'data_hdf5/';

var_list = 'UVTQ';
write_minmax = false;
nsteps = 365;



skipstep = 1;
for startYear = hdf5_startYear:hdf5_skipYear:hdf5_endYear
for member = mem_start:mem_end
    endYear = startYear + hdf5_skipYear - 1;
    disp([member,startYear,endYear]);
    n_years = endYear - startYear + 1;
    n_var = length(var_list);

    gamma = gamma_ssp + (member - 1)/10.0;
    delta = 8.0 + (startYear - 1950)/100;
    fileid_test = strcat(alpha,'_2.0_',num2str(gamma,'%.1f'),'_',num2str(delta,'%.1f'));
    disp(fileid_test);

    if(strcmp(model,'e3sm'))
        file_input = strcat(folder_input,var_list,'_e3sm_',upper(nudge),'_RD_Tau',num2str(tau,'%02d'),...
                        '_',num2str(startYear,'%d'),'_',num2str(endYear,'%d'),'.h5');
    elseif(strcmp(model,'sEM'))
        file_input = strcat(folder_input,var_list,str_f,'_',num2str(n_mode,'%d'),'modes_',scenario,'_',...
                        upper(nudge),'_RD_Tau',num2str(tau,'%02d'),...
                        '_',num2str(startYear,'%d'),'_',num2str(endYear,'%d'),'_r',num2str(member,'%02d'),'.h5');
    end
    n_channel_noise = n_var; % daily max temp + daily mean precip
    n_channel_context = n_var; % monthly mean temp
    n_channel = n_channel_noise + n_channel_context;

    lon = double(h5read(file_input,'/lon'));
    lat = double(h5read(file_input,'/lat'));

    fileinfo = h5info(file_input,'/snapshots');
    array_size = fileinfo.Dataspace.Size;
    n_lon = array_size(1);
    n_lat = array_size(2);
    n_snaps = array_size(4);
    disp(n_snaps);


    %% start normalization...
    folder_test = strcat('data_normalized/output_',fileid_test,'/');
    if ~exist(folder_test, 'dir')
        mkdir(folder_test)
    else
        continue;
    end
    folder_train = strcat('data_normalized/output_',fileid_train,'/');

    file_stats = strcat(folder_train,'mean_std_scale.mat');
    load(file_stats,'glb_std','glb_mean');

    file_output = strcat(folder_test,'data_',fileid_test,'_context.hdf5');
    % To set any dimension to Inf, we must specify the "Chunksize"
    if(~isfile(file_output))
        h5create(file_output,"/snapshots",[n_lon,n_lat,n_channel,nsteps*n_years],'DataType','single');
    end

    % for k=1:n_snaps
    %     snap_tmp = h5read(file_input,'/snapshots',[1 1 1 k],[n_lon n_lat n_channel 1]);
    %     snap_tmp = snap_tmp - glb_mean;
    %     snap_tmp = snap_tmp ./ (2*glb_std);
    %     if(flag_circsfhit)
    %         snap_tmp = circshift(snap_tmp,n_lon/2,1);
    %     end
    %     h5write(file_output,"/snapshots",single(snap_tmp),[1,1,1,k],[n_lon,n_lat,n_channel,1]);
    % end
    snap_tmp = h5read(file_input,'/snapshots');
    disp(size(glb_std));
    snap_tmp = snap_tmp - glb_mean;
    snap_tmp = snap_tmp ./ (2*glb_std);
    if(flag_circsfhit)
        snap_tmp = circshift(snap_tmp,n_lon/2,1);
    end
    h5write(file_output,"/snapshots",single(snap_tmp));

    h5create(file_output,"/lon",[n_lon,1],'DataType','single');
    h5write(file_output,"/lon",single(lon));
    h5create(file_output,"/lat",[n_lat,1],'DataType','single');
    h5write(file_output,"/lat",single(lat));  

end
end