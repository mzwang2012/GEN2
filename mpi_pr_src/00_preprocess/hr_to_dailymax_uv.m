% This script is used to convert the hourly data to daily maximum data
% Note: we want the zonal and meridional component of the maximum wind speed.
% The input data is from the CMIP6-MPI-ESM1-2-LR dataset, saved under folder_input
% The output data is in netCDF format, saved under folder_output
clear;
close all;

scenario = 'ssp370';

% loop over ensemble memeber
for l = 1:10
    member = strcat('r',num2str(l,'%d'),'i1p1f1');
    disp(member);

    folder_u = strcat('/net/fs06/d3/CMIP6/MPI-ESM1-2-LR/',member,'/',scenario,'/uas/250_km/3hr/');
    folder_v = strcat('/net/fs06/d3/CMIP6/MPI-ESM1-2-LR/',member,'/',scenario,'/vas/250_km/3hr/');

    folder_output = strcat('/net/fs06/d3/CMIP6/MPI-ESM1-2-LR/',member,'/',scenario,'/sfcWindmaxUV/250_km/day/');
     % check if folder_output exist
    if ~exist(folder_output, 'dir')
        mkdir(folder_output);
    end

    %% Extract file names ending with *.nc
    % Get a list of all files in the folder
    files = dir(fullfile(folder_u, '*.nc'));

    % Extract the names of the files
    fileNames = {files.name};

    lat = ncread(strcat(folder_u,fileNames{1}),'lat');
    lon = ncread(strcat(folder_u,fileNames{1}),'lon');

    n_lon = length(lon);
    n_lat = length(lat);

    [II, JJ, KK] = ndgrid(1:n_lon, 1:n_lat, 1:365);  % Will be used for sub2ind later

    %% extarct year information from filenames
    n_file = length(fileNames);

    for ff = 1:n_file
        filename_u = fileNames{ff};
        disp(filename_u);
        filename_v = filename_u;
        filename_v(1:3) = 'vas';
        disp(filename_v);
        % Regular expression to match the years
        pattern = '\d{4}';
        
        % Use regexp to find matches
        years = regexp(filename_u, pattern, 'match');
        
        % Since years are returned as cell array of strings, convert them to numeric if needed
        yearStart = str2double(years{1});
        % WARNING!!! Check if the format of last date is e.g. 194912311030 or 195001010000
        %yearEnd = str2double(years{4}) - 1;
        yearEnd = str2double(years{4});
        
        %% code from chatgpt
        offset = 0;
        for year = yearStart:yearEnd
            disp(year);
            tic;
            % Determine the total number of days in the file for this year
            if isLeapYear(year)
                totalDaysInYear = 366;  % file has 366 days, but we want to skip Feb29
            else
                totalDaysInYear = 365;
            end

            % Calculate the starting time index (each day has 8 time steps)
            start_time = offset * 8 + 1;
            count_time = totalDaysInYear * 8;
            start = [1, 1, start_time];
            count = [n_lon, n_lat, count_time];

            % Read the entire year’s worth of data in one go.
            year_data_u = ncread(strcat(folder_u, filename_u), 'uas', start, count);
            year_data_v = ncread(strcat(folder_v, filename_v), 'vas', start, count);

            % If it's a leap year, remove the 8 time steps corresponding to Feb 29.
            if isLeapYear(year)
                % Feb 29 is the 60th day: its 8 time steps are at positions (59*8+1):(60*8)
                feb29_start = 59 * 8 + 1;
                feb29_end = 60 * 8;
                % Remove Feb29 data by concatenating the data before and after the leap day.
                year_data_u = cat(3, year_data_u(:,:,1:(feb29_start-1)), year_data_u(:,:,feb29_end+1:end));
                year_data_v = cat(3, year_data_v(:,:,1:(feb29_start-1)), year_data_v(:,:,feb29_end+1:end));
            end

            % Now, year_data has 365 days * 8 time steps.
            % Reshape the 3rd dimension into a 4D array where the 3rd dimension is the 8 time steps per day.
            year_data_u = reshape(year_data_u, n_lon, n_lat, 8, 365);
            year_data_v = reshape(year_data_v, n_lon, n_lat, 8, 365);
            year_data_speed2 = year_data_u.^2 + year_data_v.^2;

            % Compute the daily maximum over the 8 time steps (3rd dimension)
            [maxMag, idx] = max(year_data_speed2, [], 3);
            linInd = sub2ind(size(year_data_u), II(:), JJ(:), idx(:), KK(:));
            
            u_max = reshape(year_data_u(linInd), [n_lon, n_lat, 365]);
            v_max = reshape(year_data_v(linInd), [n_lon, n_lat, 365]);

            % Write output to a netCDF file
            outfilename = strcat(folder_output, 'sfcWindmaxUV_day_MPI-ESM1-2-LR_', scenario, '_', member, '_gn_', num2str(year, '%d'), '.nc');
            if ~exist(outfilename)
                disp('start writing!!!');
                disp(outfilename);
                nccreate(outfilename,'sfcWindmaxU','Dimensions',{'lon',n_lon,'lat',n_lat,'time',365},'DataType','single');
                ncwrite(outfilename,'sfcWindmaxU',single(u_max));
                nccreate(outfilename,'sfcWindmaxV','Dimensions',{'lon',n_lon,'lat',n_lat,'time',365},'DataType','single');
                ncwrite(outfilename,'sfcWindmaxV',single(v_max));
                nccreate(outfilename,'lon','Dimensions',{'lon',n_lon},'DataType','single');
                ncwrite(outfilename,'lon',single(lon));
                nccreate(outfilename,'lat','Dimensions',{'lat',n_lat},'DataType','single');
                ncwrite(outfilename,'lat',single(lat));
            end

            % Update the global offset: in the file, this year covers totalDaysInYear days
            offset = offset + totalDaysInYear;
            toc;
        end

    end
end
