function data_fullyear = loaddata_MPI_wrapper(year_read,variable,param)
    % load data from MPI-ESM1-2-LR model
    % year_read: year to read
    % variable: variable to read
    % data_fullyear: data for the year

    % Check for required fields in param and assign defaults if necessary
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
    switch variable
        case 'U'
            folder = '/net/fs06/d3/CMIP6/MPI-ESM1-2-LR/';
            [data_fullyear,~] = MPI_LR_read_maxuv(folder,member,scenario,'sfcWindmaxUV',year_read,n_lon,n_lat);
        case 'V'
            folder = '/net/fs06/d3/CMIP6/MPI-ESM1-2-LR/';
            [~,data_fullyear] = MPI_LR_read_maxuv(folder,member,scenario,'sfcWindmaxUV',year_read,n_lon,n_lat); 
        case 'T'
            % Tmx data are stored under Bjorn's directory
            folder = '/net/fs06/d3/lutjens/bc3/data/raw/CMIP6/MPI-ESM1-2-LR/';
            data_fullyear = MPI_LR_read_tasmax(folder,member,scenario,'tasmax',year_read,n_lon,n_lat);
        case 'Q'
            folder = '/net/fs06/d3/CMIP6/MPI-ESM1-2-LR/';
            data_fullyear = MPI_LR_read_huss(folder,member,scenario,'huss',year_read,n_lon,n_lat);
        case 'R'
            % precipitation data data are stored under Bjorn's directory
            folder = '/net/fs06/d3/lutjens/bc3/data/raw/CMIP6/MPI-ESM1-2-LR/';
            data_fullyear = MPI_LR_read_pr(folder,member,scenario,'pr',year_read,n_lon,n_lat);
    end
        
