%% load projected huss data from cmip6 .nc files
function huss_output = cnrm_read_proj_Q(folder,scenario,variable,currentYear,n_lon,n_lat)
    currentDate = datetime(currentYear,1,1);
    start = [1 1 1];
    count = [n_lon,n_lat,365];
    % differentiate which file to load
    if(currentYear < 1950 || currentYear > 2100)
        disp('Data before 1950 or after 2100 are not available!!!');
        return;
    elseif(currentYear >= 1950 && currentYear < 2015)
        filename = strcat(folder,'historical/',variable,...
            '/240x120/hussmax_day_240x120_historical_',num2str(currentYear),'.nc');
	huss_output = ncread(filename,'hussmax',start,count);
    elseif(currentYear >= 2015 && currentYear <= 2100)
        filename = strcat(folder,scenario,'/',variable,...
            '/240x120/hussmax_day_240x120_',scenario,'_',num2str(currentYear),'.nc');
	huss_output = ncread(filename,'hussmax',start,count);
    end


