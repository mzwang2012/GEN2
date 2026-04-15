%% load huss data from mpi .nc files
function huss_output = MPI_LR_read_huss(folder,member,scenario,variable,currentYear,n_lon,n_lat)
    currentDate = datetime(currentYear,1,1);
    start = [1 1 1];
    count = [n_lon,n_lat,365];
    % differentiate which file to load
    if(currentYear < 1850 || currentYear > 2100)
        disp('Data before 1850 or after 2100 are not available!!!');
        return;
    elseif(currentYear >= 1850 && currentYear < 2015)
        filename = strcat(folder,member,'/historical/',variable,'/250_km/day/',...
            'hussmax_day_MPI-ESM1-2-LR_', scenario, '_', member, '_gn_', num2str(currentYear, '%d'), '.nc');
	huss_output = ncread(filename,'huss_max',start,count);
    elseif(currentYear >= 2015 && currentYear <= 2100)
        filename = strcat(folder,member,'/',scenario,'/',variable,'/250_km/day/',...
            'hussmax_day_MPI-ESM1-2-LR_', scenario, '_', member, '_gn_', num2str(currentYear, '%d'), '.nc');
	huss_output = ncread(filename,'huss_max',start,count);
    end


