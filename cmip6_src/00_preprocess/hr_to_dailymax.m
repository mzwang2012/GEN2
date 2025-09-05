% This script is used to convert the hourly data to daily maximum data
% The input data is from the CMIP6-MPI-ESM1-2-LR dataset, saved under folder_input
% The output data is in netCDF format, saved under folder_output
clear;
close all;

scenario = 'ssp370';

% loop over ensemble memeber
for l = 1:10
    member = strcat('r',num2str(l,'%d'),'i1p1f1');
    disp(member);
    folder_input = strcat('/net/fs06/d3/CMIP6/MPI-ESM1-2-LR/',member,'/',scenario,'/huss/250_km/3hr/');
    folder_output = strcat('/net/fs06/d3/CMIP6/MPI-ESM1-2-LR/',member,'/',scenario,'/huss/250_km/day/');

    % check if folder_output exist
    if ~exist(folder_output, 'dir')
        mkdir(folder_output);
    end
    %% Extract file names ending with *.nc
    % Get a list of all files in the folder
    files = dir(fullfile(folder_input, '*.nc'));

    % Extract the names of the files
    fileNames = {files.name};

    lat = ncread(strcat(folder_input,fileNames{1}),'lat');
    lon = ncread(strcat(folder_input,fileNames{1}),'lon');

    n_lon = length(lon);
    n_lat = length(lat);
    %% extarct year information from filenames
    n_file = length(fileNames);

    for ff = 1:n_file
        filename = fileNames{ff};
        disp(filename);
        % Regular expression to match the years
        pattern = '\d{4}';
        
        % Use regexp to find matches
        years = regexp(filename, pattern, 'match');
        
        % Since years are returned as cell array of strings, convert them to numeric if needed
        yearStart = str2double(years{1});
        yearEnd = str2double(years{4}) - 1;
        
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
            year_data = ncread(strcat(folder_input, filename), 'huss', start, count);

            % If it's a leap year, remove the 8 time steps corresponding to Feb 29.
            if isLeapYear(year)
                % Feb 29 is the 60th day: its 8 time steps are at positions (59*8+1):(60*8)
                feb29_start = 59 * 8 + 1;
                feb29_end = 60 * 8;
                % Remove Feb29 data by concatenating the data before and after the leap day.
                year_data = cat(3, year_data(:,:,1:(feb29_start-1)), year_data(:,:,feb29_end+1:end));
            end

            % Now, year_data has 365 days * 8 time steps.
            % Reshape the 3rd dimension into a 4D array where the 3rd dimension is the 8 time steps per day.
            year_data = reshape(year_data, n_lon, n_lat, 8, 365);

            % Compute the daily maximum over the 8 time steps (3rd dimension)
            huss_max = max(year_data, [], 3);
            huss_max = squeeze(huss_max);

            % Write output to a netCDF file
            outfilename = strcat(folder_output, 'hussmax_day_MPI-ESM1-2-LR_', scenario, '_', member, '_gn_', num2str(year, '%d'), '.nc');
            nccreate(outfilename, 'huss_max', 'Dimensions', {'lon', n_lon, 'lat', n_lat, 'time', 365}, 'DataType', 'single');
            ncwrite(outfilename, 'huss_max', single(huss_max));
            nccreate(outfilename, 'lon', 'Dimensions', {'lon', n_lon}, 'DataType', 'single');
            ncwrite(outfilename, 'lon', single(lon));
            nccreate(outfilename, 'lat', 'Dimensions', {'lat', n_lat}, 'DataType', 'single');
            ncwrite(outfilename, 'lat', single(lat));

            % Update the global offset: in the file, this year covers totalDaysInYear days
            offset = offset + totalDaysInYear;
            toc;
        end
    end


end