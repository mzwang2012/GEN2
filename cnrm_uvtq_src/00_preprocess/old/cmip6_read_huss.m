%% load huss data from cmip6 .mat files
function huss_output = cmip6_read_huss(folder,scenario,variable,currentYear,n_lon,n_lat)
    currentDate = datetime(currentYear,1,1);
    start = [1 1 1];
    count = [n_lon,n_lat,365];
    % differentiate which file to load
    if(currentYear < 1950 || currentYear > 2100)
        disp('Data before 1950 or after 2100 are not available!!!');
        return;
    elseif(currentYear >= 1950 && currentYear < 2015)
        filename = strcat(folder,'historical/',variable,...
            '/hussmax_day_CNRM-CM6-1-HR_historical_',num2str(currentYear),'.nc');
	huss_output = ncread(filename,'huss_max',start,count);
    elseif(currentYear >= 2015 && currentYear <= 2100)
        filename = strcat(folder,scenario,'/',variable,...
            '/hussmax_day_CNRM-CM6-1-HR_',scenario,'_',num2str(currentYear),'.nc');
	huss_output = ncread(filename,'huss_max',start,count);
    end


