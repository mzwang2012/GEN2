clear;
close all;

%% Initialization

flag = 1;   % 1 for computing covariance matrix
            % 2 for eigen decomposition

n_eig = 2000;

% path to CMIP6 data
folder = '/net/fs06/d3/CMIP6/CNRM-CM6-1-HR/';
scenario = 'ssp585';
n_variables = 4;    % # of variables

startYear = 1950;
endYear = 2100;
skipDay = 1;
n_years = endYear - startYear + 1;
n_days = length(1:skipDay:365);  % # of days to be sampled every year
nsteps = n_days;

% load coordinates
folder_clim = 'pca_global/';
file_clim = strcat(folder_clim,'CNRM_SSP585_Level71_Clim_Mean_Year_',num2str(startYear,'%d'),...
    '_',num2str(endYear,'%d'),'_240x120_k4.nc');
load('clim_grid.mat');
n_lon = length(lon);
n_lat = length(lat);

if(flag == 1)
    %% Compute covariance matrix for PCA
    % initialization
    
    n_snap = n_years*n_days;
    S_vec = sqrt(sin((90 - lat)/180*pi));
    S_mat = repmat(reshape(S_vec,[1,n_lat]),[n_lon,1]);
    nlength = n_lon * n_lat;    
    mat_xtx = zeros(n_snap,n_snap);

    % read climatological mean and global standar deviation
    U_mean = ncread(file_clim,'U_mean');
    V_mean = ncread(file_clim,'V_mean');
    T_mean = ncread(file_clim,'T_mean');
    Q_mean = ncread(file_clim,'Q_mean');
    U_glb_std = ncread(file_clim,'U_glb_std');
    V_glb_std = ncread(file_clim,'V_glb_std');
    T_glb_std = ncread(file_clim,'T_glb_std');
    Q_glb_std = ncread(file_clim,'Q_glb_std');

    istart = 0;
    iend = 0;
    % restart
    % inname = strcat('pca_historical/matxtx_Tmx_365skip2_global_historical.mat');
    % load(inname);
    % tmpYear = year1;    
    for year1 = startYear:endYear
    % for year1 = tmpYear:endYear
        disp(year1);
        tic;
        % read data from CMIP6, returns U(n_lon,n_lat,365)
        [U,V] = cmip6_read_proj_UV(folder,scenario,'sfcWindmaxUV',year1,n_lon,n_lat);
        T = cmip6_read_proj_T(folder,scenario,'tas3hrmax',year1,n_lon,n_lat);
        Q = cmip6_read_proj_Q(folder,scenario,'huss',year1,n_lon,n_lat);
        toc;

        % circshift
        U = circshift(U,n_lon/2,1);
        V = circshift(V,n_lon/2,1);
        T = circshift(T,n_lon/2,1);
        Q = circshift(Q,n_lon/2,1);
        
        % subtract the mean field
        % 2D matrix S_mat will be multiplied by each slice of 3D Tmx
        U    = (U  - U_mean)/U_glb_std .* S_mat;
        V    = (V  - V_mean)/V_glb_std .* S_mat;
        T    = (T  - T_mean)/T_glb_std .* S_mat;
        Q    = (Q  - Q_mean)/Q_glb_std .* S_mat;
        
        U_1 = reshape(U,[nlength,nsteps]);
        clear U;
        V_1 = reshape(V,[nlength,nsteps]);
        clear V;
        T_1 = reshape(T,[nlength,nsteps]);
        clear T;
        Q_1 = reshape(Q,[nlength,nsteps]);
        clear Q; 
        tquv_1 = [T_1; Q_1; U_1; V_1];
        clear T_1 Q_1 U_1 V_1;
        
        jstart = istart;
        jend = iend;
        
        istart = iend + 1;
        iend = iend + n_days;
        
        for year2 = year1:endYear
            disp([year1,year2]);
            tic;
            % read data from CMIP6, returns U(n_lon,n_lat,365)
            [U,V] = cmip6_read_proj_UV(folder,scenario,'sfcWindmaxUV',year2,n_lon,n_lat);
            T = cmip6_read_proj_T(folder,scenario,'tas3hrmax',year2,n_lon,n_lat);
            Q = cmip6_read_proj_Q(folder,scenario,'huss',year2,n_lon,n_lat);
            toc;

            % circshift
            U = circshift(U,n_lon/2,1);
            V = circshift(V,n_lon/2,1);
            T = circshift(T,n_lon/2,1);
            Q = circshift(Q,n_lon/2,1);
            
            % subtract the mean field
            U    = (U  - U_mean)/U_glb_std .* S_mat;
            V    = (V  - V_mean)/V_glb_std .* S_mat;
            T    = (T  - T_mean)/T_glb_std .* S_mat;
            Q    = (Q  - Q_mean)/Q_glb_std .* S_mat;

            U_2 = reshape(U,[nlength,nsteps]);
            clear U;
            V_2 = reshape(V,[nlength,nsteps]);
            clear V;
            T_2 = reshape(T,[nlength,nsteps]);
            clear T;
            Q_2 = reshape(Q,[nlength,nsteps]);
            clear Q;
            tquv_2 = [T_2; Q_2; U_2; V_2];
            clear T_2 Q_2 U_2 V_2;
            
            jstart = jend + 1;
            jend = jend + n_days;
            
            mat_xtx(istart:iend,jstart:jend) = tquv_1' * tquv_2;
            mat_xtx(jstart:jend,istart:iend) = tquv_2' * tquv_1;
            
        end
        outname = strcat('pca_global/matxtx_uvht_365skip1_global_ssp585.mat');
        save(outname,'mat_xtx','startYear','endYear','scenario','skipDay',...
             'istart','iend','jstart','jend','year1','year2','-v7.3');
    end
    outname = strcat('pca_global/matxtx_uvht_365skip1_global_ssp585.mat');
    save(outname,'mat_xtx','startYear','endYear','scenario','skipDay',...
             'istart','iend','jstart','jend','year1','year2','-v7.3');


elseif(flag == 2)
    %% compute PCA modes
    % initialization
    n_days = length(1:skipDay:365);  % # of days to be sampled every year
    n_snap = n_years*n_days*n_variables;
    S_vec = sqrt(sin((90 - lat)/180*pi));
    S_mat = repmat(reshape(S_vec,[1,n_lat]),[n_lon,1]);
    nlength = n_lon * n_lat;    
    inname = strcat('pca_global/matxtx_uvht_365skip1_global_ssp585.mat');
    load(inname,'mat_xtx');
    lambda_sum = sum(diag(mat_xtx)); % get the trace

    disp('start eig');
    [evec,D] = eigs(mat_xtx,n_eig);
    disp('end eig');
    [lambda,ind] = sort(diag(abs(D)),'descend');
    % Note: there should be 365 zero eigenvalues because we are subtracting climatological mean
    evec = evec(:,ind);

    % read climatological mean and global standar deviation
    U_mean = ncread(file_clim,'U_mean');
    V_mean = ncread(file_clim,'V_mean');
    T_mean = ncread(file_clim,'T_mean');
    Q_mean = ncread(file_clim,'Q_mean');
    U_glb_std = ncread(file_clim,'U_glb_std');
    V_glb_std = ncread(file_clim,'V_glb_std');
    T_glb_std = ncread(file_clim,'T_glb_std');
    Q_glb_std = ncread(file_clim,'Q_glb_std');


    istart = 0;
    iend = 0;
    w_hat = zeros(nlength*n_variables,n_eig);
    for year1 = startYear:endYear
        disp(year1);
        tic;
        % read data from CMIP6, returns U(n_lon,n_lat,365)
        [U,V] = cmip6_read_proj_UV(folder,scenario,'sfcWindmaxUV',year1,n_lon,n_lat);
        T = cmip6_read_proj_T(folder,scenario,'tas3hrmax',year1,n_lon,n_lat);
        Q = cmip6_read_proj_Q(folder,scenario,'huss',year1,n_lon,n_lat);
        toc;

        % circshift
        U = circshift(U,n_lon/2,1);
        V = circshift(V,n_lon/2,1);
        T = circshift(T,n_lon/2,1);
        Q = circshift(Q,n_lon/2,1);
        
        % subtract the mean field
        % 2D matrix S_mat will be multiplied by each slice of 3D Tmx
        U    = (U  - U_mean)/U_glb_std .* S_mat;
        V    = (V  - V_mean)/V_glb_std .* S_mat;
        T    = (T  - T_mean)/T_glb_std .* S_mat;
        Q    = (Q  - Q_mean)/Q_glb_std .* S_mat;
        
        U_1 = reshape(U,[nlength,nsteps]);
        clear U;
        V_1 = reshape(V,[nlength,nsteps]);
        clear V;
        T_1 = reshape(T,[nlength,nsteps]);
        clear T;
        Q_1 = reshape(Q,[nlength,nsteps]);
        clear Q; 
        tquv_1 = [T_1; Q_1; U_1; V_1];
        clear T_1 Q_1 U_1 V_1;
        
        istart = iend + 1;
        iend = iend + n_days;
        w_hat = w_hat + tquv_1 * evec(istart:iend,1:n_eig);
    end

    w_hat = w_hat * diag((1./sqrt(lambda(1:n_eig))));
    w_hat_T = reshape(w_hat(1:nlength,:),[n_lon,n_lat,n_eig]);
    w_hat_Q = reshape(w_hat(nlength+1:2*nlength,:),[n_lon,n_lat,n_eig]);
    w_hat_U = reshape(w_hat(2*nlength+1:3*nlength,:),[n_lon,n_lat,n_eig]);
    w_hat_V = reshape(w_hat(3*nlength+1:4*nlength,:),[n_lon,n_lat,n_eig]);
    clear w_hat;
    %w_hat = reshape(w_hat,[n_lon,n_lat,n_eig]);
    for i=1:n_eig
        w_hat_T(:,:,i) = w_hat_T(:,:,i) ./ S_mat(:,:,1);
        w_hat_Q(:,:,i) = w_hat_Q(:,:,i) ./ S_mat(:,:,1);
        w_hat_U(:,:,i) = w_hat_U(:,:,i) ./ S_mat(:,:,1);
        w_hat_V(:,:,i) = w_hat_V(:,:,i) ./ S_mat(:,:,1);
    end

    % normalization
    disp('start normalization');
    for i=1:n_eig
        tmp_1 = w_hat_T(:,:,i);
        tmp_2 = w_hat_Q(:,:,i);
        tmp_3 = w_hat_U(:,:,i);
        tmp_4 = w_hat_V(:,:,i);
        const = sum(sum((tmp_1 .* S_mat(:,:,1)).^2,1),2);
        const = const + sum(sum((tmp_2 .* S_mat(:,:,1)).^2,1),2);
        const = const + sum(sum((tmp_3 .* S_mat(:,:,1)).^2,1),2);
        const = const + sum(sum((tmp_4 .* S_mat(:,:,1)).^2,1),2);
        const = sqrt(const);
        w_hat_T(:,:,i) = w_hat_T(:,:,i) / const;
        w_hat_Q(:,:,i) = w_hat_Q(:,:,i) / const;
        w_hat_U(:,:,i) = w_hat_U(:,:,i) / const;
        w_hat_V(:,:,i) = w_hat_V(:,:,i) / const;
    end
    outname = strcat('pca_global/modes_uvtq_365skip1_global_ssp585.mat');
    save(outname,'lambda','lambda_sum','w_hat_U','w_hat_V','w_hat_T','w_hat_Q',...
        'n_eig','startYear','endYear','scenario','skipDay','-v7.3');

end
