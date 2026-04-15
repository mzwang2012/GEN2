%% load tasmax data from cmip6 MPI-LR .nc file
function pr = MPI_LR_read_pr(folder,member,scenario,variable,currentYear,n_lon,n_lat)

    % differentiate historical and future scenarios
    if(currentYear < 1850 || currentYear > 2100)
        disp('Data before 1850 or after 2100 are not available!!!');
        return;
    elseif(currentYear >= 1850 && currentYear < 2015)
        filename = strcat(folder,member,'/historical/',variable,...
            '/250_km/day/',num2str(currentYear),'/CMIP6_MPI-ESM1-2-LR_',...
            member,'_historical_',variable,'_250_km_day_gn_',num2str(currentYear),'.nc');
    elseif(currentYear >= 2015 && currentYear <= 2100)
        filename = strcat(folder,member,'/',scenario,'/',variable,...
            '/250_km/day/',num2str(currentYear),'/CMIP6_MPI-ESM1-2-LR_',...
            member,'_',scenario,'_',variable,'_250_km_day_gn_',num2str(currentYear),'.nc');
    end

    % load pr data
    if(leapyear(currentYear))
      disp(['leap year at ',num2str(currentYear)]);

      start = [1 1 1];
      count = [n_lon,n_lat,366];
      
      pr = ncread(filename,variable,start,count);
      %disp(['shape of pr: ',num2str(size(pr))]);

      % remove 02/29 data
      pr(:,:,60) = [];
      %disp(['shape of pr: ',num2str(size(pr))]);
   
   else
      start = [1 1 1];
      count = [n_lon,n_lat,365];
      
      pr = ncread(filename,variable,start,count);
      %disp(['shape of pr: ',num2str(size(pr))]);
   end
