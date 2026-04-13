clear;
close all;

fprintf('Note: calculation is based on the original data, not the projected data!!!\n');
folder_raw = '/net/fs06/d3/CMIP6/CNRM-CM6-1-HR/';
folder_output = '../../cnrm_uvtq_data/';
n_ens = 1;

scenario = 'ssp126';  % ssp119, 126, 245, 370, 585
variable = 'tas';
historical_end_year = 2014;

if(strcmp(scenario,'historical'))
    startYear = 1950;
    endYear = 2014;
elseif(strcmp(scenario(1:3),'ssp'))
    startYear = 2015;
    endYear = 2100;
else
    error('Scenario not supported');
end

skipDay = 1;
n_years = endYear - startYear + 1;



%% compute global mean
T_glb_mean = zeros(n_years*365,n_ens);
for l = 1:n_ens
    member = 'r1i1p1f2';
    disp(member);
    istart = 0;
    iend = 0;
    T_glb_mean_tmp = zeros(n_years*365,1);
    for k = 1:n_years
        istart = iend + 1;
        iend = iend + 365;
        currentYear = startYear + k - 1;
        disp(currentYear);

        % Determine scenario subfolder for the current year
        if currentYear <= historical_end_year
            scen_str = 'historical';
        else
            scen_str = scenario;
        end

        % Select the correct multi-decade CNRM file and its reference date
        if currentYear >= 1850 && currentYear < 1900
            filename = strcat(folder_raw,'historical/',variable,...
                '/tas_day_CNRM-CM6-1-HR_historical_r1i1p1f2_gr_18500101-18991231.nc');
            refDate = datetime(1850,1,1);
        elseif currentYear >= 1900 && currentYear < 1950
            filename = strcat(folder_raw,'historical/',variable,...
                '/tas_day_CNRM-CM6-1-HR_historical_r1i1p1f2_gr_19000101-19491231.nc');
            refDate = datetime(1900,1,1);
        elseif currentYear >= 1950 && currentYear < 2000
            filename = strcat(folder_raw,'historical/',variable,...
                '/tas_day_CNRM-CM6-1-HR_historical_r1i1p1f2_gr_19500101-19991231.nc');
            refDate = datetime(1950,1,1);
        elseif currentYear >= 2000 && currentYear <= 2014
            filename = strcat(folder_raw,'historical/',variable,...
                '/tas_day_CNRM-CM6-1-HR_historical_r1i1p1f2_gr_20000101-20141231.nc');
            refDate = datetime(2000,1,1);
        elseif currentYear >= 2015 && currentYear < 2065
            filename = strcat(folder_raw,scen_str,'/',variable,...
                '/tas_day_CNRM-CM6-1-HR_',scen_str,'_r1i1p1f2_gr_20150101-20641231.nc');
            refDate = datetime(2015,1,1);
        elseif currentYear >= 2065 && currentYear <= 2100
            filename = strcat(folder_raw,scen_str,'/',variable,...
                '/tas_day_CNRM-CM6-1-HR_',scen_str,'_r1i1p1f2_gr_20650101-21001231.nc');
            refDate = datetime(2065,1,1);
        else
            error('Year %d out of supported range', currentYear);
        end

        % Compute day offset within the multi-decade file
        currentDate = datetime(currentYear,1,1);
        day_offset = days(currentDate - refDate);

        % load coordinates
        lon = ncread(filename,'lon');
        lat = ncread(filename,'lat');
        n_lat = length(lat);
        n_lon = length(lon);
        fprintf('n_lon: %d, n_lat: %d\n', n_lon, n_lat);
        % Read daily TAS, handling leap years
        if leapyear(currentYear)
            disp(['leap year at ',num2str(currentYear)]);
            Tmx = ncread(filename,variable,[1 1 day_offset+1],[n_lon n_lat 366]);
            Tmx(:,:,60) = [];
        else
            Tmx = ncread(filename,variable,[1 1 day_offset+1],[n_lon n_lat 365]);
        end

        %% global mean: 2D integration \int 
        %% degree to radian
        theta = 90 - lat;
        theta_rad = theta / 180 * pi;
        phi_rad = lon / 180 *pi;
        Mat_sin = reshape(sin(theta_rad),[1,n_lat]);
        const = trapz(theta_rad,trapz(phi_rad,ones(n_lon,n_lat),1).*Mat_sin,2);
        Tmx_lat = trapz(phi_rad,Tmx,1);
        Tmx_mean = trapz(theta_rad,Tmx_lat.*Mat_sin,2) / const;
        disp(Tmx_mean(1));
        T_glb_mean_tmp(istart:iend) = squeeze(Tmx_mean);
        disp([T_glb_mean_tmp(istart),T_glb_mean_tmp(iend)]);
        if(sum(isnan(squeeze(Tmx_mean))))
                disp('nan');
        end
    end
    T_glb_mean(:,l) = T_glb_mean_tmp;
end

% check if global_stats folder exists under folder_output
if ~exist(strcat(folder_output,'global_stats/'), 'dir')
    mkdir(strcat(folder_output,'global_stats/'));
end
outname = strcat(folder_output,'global_stats/',scenario,'_tas_mean.mat');    
save(outname,'startYear','endYear','T_glb_mean','n_ens');
