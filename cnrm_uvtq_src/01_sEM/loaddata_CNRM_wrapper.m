function data_fullyear = loaddata_CNRM_wrapper(year_read,variable,param)
    % load data from CNRM-CM6-1-HR model (projected 240x120 grid)
    % year_read: year to read
    % variable: 'U', 'V', 'T', or 'Q'
    % data_fullyear: data for the year (n_lon x n_lat x 365)

    if isfield(param, 'scenario')
        scenario = param.scenario;
    end

    if isfield(param, 'n_lon')
        n_lon = param.n_lon;
    end

    if isfield(param, 'n_lat')
        n_lat = param.n_lat;
    end

    folder = '/net/fs06/d3/CMIP6/CNRM-CM6-1-HR/';

    switch variable
        case 'U'
            [data_fullyear,~] = cnrm_read_proj_UV(folder,scenario,'sfcWindmaxUV',year_read,n_lon,n_lat);
        case 'V'
            [~,data_fullyear] = cnrm_read_proj_UV(folder,scenario,'sfcWindmaxUV',year_read,n_lon,n_lat);
        case 'T'
            data_fullyear = cnrm_read_proj_T(folder,scenario,'tas3hrmax',year_read,n_lon,n_lat);
        case 'Q'
            data_fullyear = cnrm_read_proj_Q(folder,scenario,'huss',year_read,n_lon,n_lat);
    end

    % circshift longitude from [0,360) to [-180,180)
    data_fullyear = circshift(data_fullyear, n_lon/2, 1);
