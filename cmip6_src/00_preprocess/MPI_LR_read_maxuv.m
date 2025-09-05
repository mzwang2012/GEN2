%% load uv data from cmip6 .netcdf files
function [u_output,v_output] = MPI_LR_read_maxuv(folder,member,scenario,variable,currentYear,n_lon,n_lat)
    currentDate = datetime(currentYear,1,1);
    start = [1 1 1];
    count = [n_lon,n_lat,365];
    % differentiate which file to load
    if(currentYear < 1850 || currentYear > 2100)
        disp('Data before 1850 or after 2100 are not available!!!');
        return;
    elseif(currentYear >= 1850 && currentYear < 2015)
        filename = strcat(folder,member,'/historical/',variable,'/250_km/day/',...
            'sfcWindmaxUV_day_MPI-ESM1-2-LR_', scenario, '_', member, '_gn_', num2str(currentYear, '%d'), '.nc');
	    u_output = ncread(filename,'sfcWindmaxU',start,count);
	    v_output = ncread(filename,'sfcWindmaxV',start,count);
    elseif(currentYear >= 2015 && currentYear <= 2100)
        filename = strcat(folder,member,'/',scenario,'/',variable,'/250_km/day/',...
            'sfcWindmaxUV_day_MPI-ESM1-2-LR_', scenario, '_', member, '_gn_', num2str(currentYear, '%d'), '.nc');
	    u_output = ncread(filename,'sfcWindmaxU',start,count);
	    v_output = ncread(filename,'sfcWindmaxV',start,count);
    end


