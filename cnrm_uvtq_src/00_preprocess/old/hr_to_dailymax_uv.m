clear;
close all;

scenario = 'ssp370';

folder_u = strcat('/net/fs06/d3/CMIP6/CNRM-CM6-1-HR/',scenario,'/uas/3hr/');
folder_v = strcat('/net/fs06/d3/CMIP6/CNRM-CM6-1-HR/',scenario,'/vas/3hr/');

folder_out = strcat('/net/fs06/d3/CMIP6/CNRM-CM6-1-HR/',scenario,'/sfcWindmaxUV/');

%% Extract file names ending with *.nc
% Get a list of all files in the folder
files = dir(fullfile(folder_u, '*.nc'));

% Extract the names of the files
fileNames = {files.name};

lat = ncread(strcat(folder_u,fileNames{1}),'lat');
lon = ncread(strcat(folder_u,fileNames{1}),'lon');

n_lon = length(lon);
n_lat = length(lat);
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
    yearEnd = str2double(years{4}) - 1;
    
    offset = 0;
    for year = yearStart:yearEnd
        sfcWindmaxU = zeros(n_lon,n_lat,365);
        sfcWindmaxV = zeros(n_lon,n_lat,365);
        outfilename = strcat(folder_out,'sfcWindmaxUV_day_CNRM-CM6-1-HR_',scenario,'_',num2str(year,'%d'),'.nc');
        for day = 1:365
            if(isLeapYear(year) && day == (31+29))
                offset = offset + 1;
                disp('skip Feb 29 on leap year');
            end
            disp([year, day]);
            hrStart = offset*8 + 1;
            start = [1 1 hrStart];
            count = [n_lon n_lat 8];
            uas_tmp = ncread(strcat(folder_u,filename_u),'uas',start,count);
            vas_tmp = ncread(strcat(folder_v,filename_v),'vas',start,count);
            speed_tmp = sqrt(uas_tmp.^2 + vas_tmp.^2);
            [val,ind] = max(speed_tmp,[],3,'linear'); % return the linear indices ind such that speed_tmp(ind) = val;
            u_max(:,:,day) = uas_tmp(ind);
            v_max(:,:,day) = vas_tmp(ind);
            offset = offset + 1;
        end
        %save(outfilename,'huss_max','lon','lat','-v7.3');
        nccreate(outfilename,'sfcWindmaxU','Dimensions',{'lon',n_lon,'lat',n_lat,'time',365},'DataType','single');
        ncwrite(outfilename,'sfcWindmaxU',single(u_max));
        nccreate(outfilename,'sfcWindmaxV','Dimensions',{'lon',n_lon,'lat',n_lat,'time',365},'DataType','single');
        ncwrite(outfilename,'sfcWindmaxV',single(v_max));
        nccreate(outfilename,'lon','Dimensions',{'lon',n_lon},'DataType','single');
        ncwrite(outfilename,'lon',single(lon));
        nccreate(outfilename,'lat','Dimensions',{'lat',n_lat},'DataType','single');
        ncwrite(outfilename,'lat',single(lat));
    end
end
