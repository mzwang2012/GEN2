function data_fullyear = loaddata_sEM(opt,path,folder_train,year_read,variable,param)
    % This file loads data for different options

    % Check for required fields in param and assign defaults if necessary
    if isfield(param, 'n_modes')
        n_modes = param.n_modes;
    end

    if isfield(param, 'tau')
        tau = param.tau;
    end

    % For optional fields, assign a default if the field is not present
    if isfield(param, 'epoch')
        epoch = param.epoch;
    end

    if isfield(param, 'net')
        net = param.net;
    end

    if isfield(param, 'scenario')
        scenario = param.scenario;
    end

    if isfield(param, 'member')
        member = param.member;
    end

    if isfield(param, 'n_lon')
        n_lon = param.n_lon;
    end

    if isfield(param, 'n_lat')
        n_lat = param.n_lat;
    end
    if(strcmp(opt,'rd'))
        %switch variable
        %    case 'U'
        %        folder = '/net/fs06/d3/CMIP6/MPI-ESM1-2-LR/';
        %        [data_fullyear,~] = MPI_LR_read_maxuv(folder,member,scenario,'sfcWindmaxUV',year_read,n_lon,n_lat);
        %    case 'V'
        %        folder = '/net/fs06/d3/CMIP6/MPI-ESM1-2-LR/';
        %        [~,data_fullyear] = MPI_LR_read_maxuv(folder,member,scenario,'sfcWindmaxUV',year_read,n_lon,n_lat); 
        %    case 'T'
        %        % Tmx data are stored under Bjorn's directory
        %        folder = '/net/fs06/d3/lutjens/bc3/data/raw/CMIP6/MPI-ESM1-2-LR/';
        %        data_fullyear = MPI_LR_read_tasmax(folder,member,scenario,'tasmax',year_read,n_lon,n_lat);
        %    case 'Q'
        %        folder = '/net/fs06/d3/CMIP6/MPI-ESM1-2-LR/';
        %        data_fullyear = MPI_LR_read_huss(folder,member,scenario,'huss',year_read,n_lon,n_lat);
        %end
        file_input = strcat(path,'nudging_data_UVTQ/',folder_train,scenario,'/',...
            scenario,'F_Ref_Level71_Year',...
            num2str(year_read,'%d'),'_240x120_k4_r',num2str(member,'%02d'),'.nc');
        data_fullyear = ncread(file_input,variable);
    elseif(strcmp(opt,'cr'))
        file_input = strcat(path,'nudging_data_UVTQ/',folder_train,scenario,'/',...
            scenario,'F_Free_Level71_Year',...
            num2str(year_read,'%d'),'_240x120_k4_r',num2str(member,'%02d'),'.nc');
        data_fullyear = ncread(file_input,variable);
    elseif(strcmp(opt,'tcf'))
        file_input = strcat(path,'nudging_data_UVTQ/',folder_train,scenario,'/',...
            'TrueCoeff',num2str(n_modes,'%d'),'F_Level71_Year',...
            num2str(year_read,'%d'),'_240x120_k4.nc');
        data_fullyear = ncread(file_input,variable);
    elseif(strcmp(opt,'nu'))
        file_input = strcat(path,'nudging_data_UVTQ/',folder_train,scenario,'/',...
            scenario,'F_Nudged_Tau',num2str(tau,'%d'),'_Level71_Year',...
            num2str(year_read,'%d'),'_240x120_k4_r',num2str(member,'%02d'),'.nc');
        data_fullyear = ncread(file_input,variable);
    elseif(strcmp(opt,'rnu'))
        file_input = strcat(path,'DM_Results/',folder_train,...
	        scenario,'F_Rnudged_Tau',num2str(tau,'%02d'),'_Struct/',...
            scenario,'F_Rnudged_Tau',num2str(tau,'%02d'),'_Level71_Year',...
	        num2str(year_read,'%d'),'_240x120_k4_r',num2str(member,'%02d'),'.nc');
        data_fullyear = ncread(file_input,variable);
    elseif(strcmp(opt,'lsnu'))
        file_input = strcat(path,'DM_Results/',folder_train,...
	        scenario,'F_LSnudged_Tau',num2str(tau,'%02d'),'_Struct/',...
            scenario,'F_LSnudged_Tau',num2str(tau,'%02d'),'_Level71_Year',...
	        num2str(year_read,'%d'),'_240x120_k4_r',num2str(member,'%02d'),'.nc');
        data_fullyear = ncread(file_input,variable);
    elseif(strcmp(opt,'lqnu'))
        file_input = strcat(path,'DM_Results/',folder_train,...
	        scenario,'F_LQnudged_Tau',num2str(tau,'%02d'),'_Struct/',...
            scenario,'F_LQnudged_Tau',num2str(tau,'%02d'),'_Level71_Year',...
	        num2str(year_read,'%d'),'_240x120_k4_r',num2str(member,'%02d'),'.nc');
        data_fullyear = ncread(file_input,variable);
    elseif(strcmp(opt,'mlf'))
        file_input = strcat(path,'New_ML_Results/sEM',num2str(n_modes,'%d'),'F_FreeML_Struct/',...
            'sEM',num2str(n_modes,'%d'),'F_FreeML_Level71_Year',...
            num2str(year_read,'%d'),'_240x120',...
            '_k4_',net,'_epochs',num2str(epoch,'%d'),'_Train_Tau',num2str(tau,'%02d'),'.nc');
        data_fullyear = ncread(file_input,variable);
    elseif(strcmp(opt,'mlf_rnu'))
        file_input = strcat(path,'New_ML_Results/sEM',num2str(n_modes,'%d'),'F_Rnudged_Tau',num2str(tau,'%02d'),'ML_Struct/',...
            'sEM',num2str(n_modes,'%d'),'F_Rnudged_Tau',num2str(tau,'%02d'),'ML_Level71_Year',...
            num2str(year_read,'%d'),'_240x120',...
            '_k4_',net,'_epochs',num2str(epoch,'%d'),'_Train_Tau',num2str(tau,'%02d'),'.nc');
        data_fullyear = ncread(file_input,variable);
    elseif(strcmp(opt,'dm'))
        file_input = strcat(path,'DM_Results/',folder_train,scenario,'/',...
            scenario,'F_FreeML_Level71_Year',...
            num2str(year_read,'%d'),'_240x120',...
            '_k4_Tau',num2str(tau,'%02d'),'_r',num2str(member,'%02d'),'.nc');
        data_fullyear = ncread(file_input,variable);
    elseif(strcmp(opt,'lsdm'))
        file_input = strcat(path,'DM_Results/',folder_train,scenario,'/',...
            scenario,'F_FreeML_Level71_Year',...
            num2str(year_read,'%d'),'_240x120',...
            '_k4_Tau',num2str(tau,'%02d'),'_r',num2str(member,'%02d'),'.nc');
        data_fullyear = ncread(file_input,variable);
    elseif(strcmp(opt,'lqdm'))
        file_input = strcat(path,'DM_Results/',folder_train,scenario,'/',...
            scenario,'F_FreeML_Level71_Year',...
            num2str(year_read,'%d'),'_240x120',...
            '_k4_Tau',num2str(tau,'%02d'),'_r',num2str(member,'%02d'),'.nc');
        data_fullyear = ncread(file_input,variable);
    elseif(strcmp(opt,'dm_nu'))
        file_input = strcat(path,'DM_Results/sEM',num2str(n_modes,'%d'),'F_nudged_Tau',num2str(tau,'%02d'),'ML_Struct/',...
            'sEM',num2str(n_modes,'%d'),'F_nudged_Tau',num2str(tau,'%02d'),'ML_Level71_Year',...
            num2str(year_read,'%d'),'_240x120',...
            '_k4_',net,'_epochs',num2str(epoch,'%d'),'.nc');
        data_fullyear = ncread(file_input,variable);
    elseif(strcmp(opt,'dm_train_cr'));
        file_input = strcat('/home/x-mwang8/scratch/DM_ERA5_3hr/preprocess_data/results_train_cr/',...
            'sEM',num2str(n_modes,'%d'),'F_FreeML_Level71_Year',...
            num2str(year_read,'%d'),'_240x120',...
            '_k4_DM_epochs',num2str(epoch,'%d'),'_Train_Tau',num2str(tau,'%02d'),'.nc');
        data_fullyear = ncread(file_input,variable);
    end
end
