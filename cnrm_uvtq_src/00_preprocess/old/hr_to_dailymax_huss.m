clear;
close all;

scenario = 'ssp370';

folder = strcat('/net/fs06/d3/CMIP6/CNRM-CM6-1-HR/',scenario,'/huss/3hr/');

%% Extract file names ending with *.nc
% Get a list of all files in the folder
files = dir(fullfile(folder, '*.nc'));

% Extract the names of the files
fileNames = {files.name};

lat = ncread(strcat(folder,fileNames{1}),'lat');
lon = ncread(strcat(folder,fileNames{1}),'lon');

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
    
    offset = 0;
    for year = yearStart:yearEnd
        huss_max = zeros(n_lon,n_lat,365);
        %outfilename = strcat(folder,'hussmax_day_CNRM-CM6-1-HR_',scenario,'_',num2str(year,'%d'),'.mat');
        outfilename = strcat(folder,'hussmax_day_CNRM-CM6-1-HR_',scenario,'_',num2str(year,'%d'),'.nc');
        for day = 1:365
            if(isLeapYear(year) && day == (31+29))
                offset = offset + 1;
                disp('skip Feb 29 on leap year');
            end
            disp([year, day]);
            hrStart = offset*8 + 1;
            start = [1 1 hrStart];
            count = [n_lon n_lat 8];
            huss_tmp = ncread(strcat(folder,filename),'huss',start,count);
            huss_max(:,:,day) = max(huss_tmp,[],3);
            offset = offset + 1;
        end
        %save(outfilename,'huss_max','lon','lat','-v7.3');
        nccreate(outfilename,'huss_max','Dimensions',{'lon',n_lon,'lat',n_lat,'time',365},'DataType','single');
        ncwrite(outfilename,'huss_max',single(huss_max));
        nccreate(outfilename,'lon','Dimensions',{'lon',n_lon},'DataType','single');
        ncwrite(outfilename,'lon',single(lon));
        nccreate(outfilename,'lat','Dimensions',{'lat',n_lat},'DataType','single');
        ncwrite(outfilename,'lat',single(lat));
    end
end
