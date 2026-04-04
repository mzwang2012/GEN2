%% Compute PCA modes for U, V, T, Q data (after removing the climatological mean)
% Assumes only one ensemble member is used for computing PCA modes
% Assumes the number of snapshots is much smaller than n_lon*n_lat*n_variables
clear;
close all;


%% Initialization
flag = 2;   % 1 for computing covariance matrix
            % 2 for eigen decomposition
% set flag = 1 first to compute covariance matrix, 
% then set to 2 to compute PCA modes

run('input_params.m');

%% Derived values
n_ens = mem_end - mem_start + 1;
n_years = endYear - startYear + 1;

% load coordinates
load(grid_file);
n_lon = length(lon);
n_lat = length(lat);
param.n_lon = n_lon;
param.n_lat = n_lat;

%% WARNING: Assumes only one ensemble member is used for computing PCA modes
l = mem_start;
param.member = strcat('r',num2str(l,'%d'),'i1p1f1');

if(flag == 1)
    %% Compute covariance matrix for PCA
    outname = strcat(folder_output,'matxtx_tquv_1950_2100.mat');
    if(isfile(outname))
        disp('matxtx file already exists!!!');
        return
    end
    % initialization
    n_snaps = n_years*nsteps;
    S_vec = sqrt(sin((90 - lat)/180*pi));
    S_mat = repmat(reshape(S_vec,[1,n_lat]),[n_lon,1]);
    nlength = n_lon * n_lat;    
    mat_xtx = zeros(n_snaps,n_snaps);

    % read climatological mean and global standar deviation
    T_mean = ncread(file_clim_mean,'T_mean');
    Q_mean = ncread(file_clim_mean,'Q_mean');
    U_mean = ncread(file_clim_mean,'U_mean');
    V_mean = ncread(file_clim_mean,'V_mean');
    T_glb_std = ncread(file_clim_mean,'T_glb_std');
    Q_glb_std = ncread(file_clim_mean,'Q_glb_std');
    U_glb_std = ncread(file_clim_mean,'U_glb_std');
    V_glb_std = ncread(file_clim_mean,'V_glb_std');

    istart = 0;
    iend = 0;
    % restart
    % inname = strcat('pca_historical/matxtx_Tmx_365skip2_global_historical.mat');
    % load(inname);
    % tmpYear = year1;    
    for year1 = startYear:endYear
    % for year1 = tmpYear:endYear
        disp(year1);
        % read data 
        if(year1 <= historical_end_year)
            param.scenario = 'historical';
        else
            param.scenario = scenario;
        end
        U = loaddata_CNRM_wrapper(year1,'U',param);
        V = loaddata_CNRM_wrapper(year1,'V',param);
        T = loaddata_CNRM_wrapper(year1,'T',param);
        Q = loaddata_CNRM_wrapper(year1,'Q',param);
        
        % subtract the mean field
        % 2D matrix S_mat will be multiplied by each slice of 3D Tmx
        T    = (T  - T_mean)/T_glb_std .* S_mat;
        Q    = (Q  - Q_mean)/Q_glb_std .* S_mat;
        U    = (U  - U_mean)/U_glb_std .* S_mat;
        V    = (V  - V_mean)/V_glb_std .* S_mat;
        
        T_1 = reshape(T,[nlength,nsteps]);
        clear T;
        Q_1 = reshape(Q,[nlength,nsteps]);
        clear Q; 
        U_1 = reshape(U,[nlength,nsteps]);
        clear U;
        V_1 = reshape(V,[nlength,nsteps]);
        clear V;
        tquv_1 = [T_1; Q_1; U_1; V_1];
        clear T_1 Q_1 U_1 V_1;
        
        jstart = istart;
        jend = iend;
        
        istart = iend + 1;
        iend = iend + nsteps;
        
        for year2 = year1:endYear
            disp([year1,year2]);
            if(year2 <= 2014)
                param.scenario = 'historical';
            else
                param.scenario = scenario;
            end
            U = loaddata_CNRM_wrapper(year2,'U',param);
            V = loaddata_CNRM_wrapper(year2,'V',param);
            T = loaddata_CNRM_wrapper(year2,'T',param);
            Q = loaddata_CNRM_wrapper(year2,'Q',param);
            
            % subtract the mean field
            % 2D matrix S_mat will be multiplied by each slice of 3D Tmx
            T    = (T  - T_mean)/T_glb_std .* S_mat;
            Q    = (Q  - Q_mean)/Q_glb_std .* S_mat;
            U    = (U  - U_mean)/U_glb_std .* S_mat;
            V    = (V  - V_mean)/V_glb_std .* S_mat;

            T_2 = reshape(T,[nlength,nsteps]);
            clear T;
            Q_2 = reshape(Q,[nlength,nsteps]);
            clear Q;
            U_2 = reshape(U,[nlength,nsteps]);
            clear U;
            V_2 = reshape(V,[nlength,nsteps]);
            clear V;
            tquv_2 = [T_2; Q_2; U_2; V_2];
            clear T_2 Q_2 U_2 V_2;
            
            jstart = jend + 1;
            jend = jend + nsteps;
            
            mat_xtx(istart:iend,jstart:jend) = tquv_1' * tquv_2;
            mat_xtx(jstart:jend,istart:iend) = tquv_2' * tquv_1;
            
        end
    end
    save(outname,'mat_xtx','startYear','endYear',...
             'istart','iend','jstart','jend','year1','year2','mem_start','mem_end','scenario','-v7.3');


elseif(flag == 2)
    %% compute PCA modes
    % initialization
    n_snaps = n_years*nsteps;
    S_vec = sqrt(sin((90 - lat)/180*pi));
    S_mat = repmat(reshape(S_vec,[1,n_lat]),[n_lon,1]);
    nlength = n_lon * n_lat;     
    inname = strcat(folder_output,'matxtx_tquv_1950_2100.mat');
    load(inname,'mat_xtx');
    lambda_sum = trace(mat_xtx);

    disp('start eig');
    tic;
    [evec,D] = eigs(mat_xtx,n_mode);
    toc;
    disp('end eig');
    clear mat_xtx;
    [lambda,ind] = sort(diag(abs(D)),'descend');
    % Note: there should be 365 zero eigenvalues because we are subtracting climatological mean
    evec = evec(:,ind);

    % read climatological mean and global standar deviation
    T_mean = ncread(file_clim_mean,'T_mean');
    Q_mean = ncread(file_clim_mean,'Q_mean');
    U_mean = ncread(file_clim_mean,'U_mean');
    V_mean = ncread(file_clim_mean,'V_mean');
    T_glb_std = ncread(file_clim_mean,'T_glb_std');
    Q_glb_std = ncread(file_clim_mean,'Q_glb_std');
    U_glb_std = ncread(file_clim_mean,'U_glb_std');
    V_glb_std = ncread(file_clim_mean,'V_glb_std');

    istart = 0;
    iend = 0;
    w_hat = zeros(nlength*n_variables,n_mode);
    for year1 = startYear:endYear
        disp(year1);
        if(year1 <= 2014)
            param.scenario = 'historical';
        else
            param.scenario = scenario;
        end
        U = loaddata_CNRM_wrapper(year1,'U',param);
        V = loaddata_CNRM_wrapper(year1,'V',param);
        T = loaddata_CNRM_wrapper(year1,'T',param);
        Q = loaddata_CNRM_wrapper(year1,'Q',param);
        
        % subtract the mean field
        % 2D matrix S_mat will be multiplied by each slice of 3D Tmx
        T    = (T  - T_mean)/T_glb_std .* S_mat;
        Q    = (Q  - Q_mean)/Q_glb_std .* S_mat;
        U    = (U  - U_mean)/U_glb_std .* S_mat;
        V    = (V  - V_mean)/V_glb_std .* S_mat;
        
        T_1 = reshape(T,[nlength,nsteps]);
        clear T;
        Q_1 = reshape(Q,[nlength,nsteps]);
        clear Q; 
        U_1 = reshape(U,[nlength,nsteps]);
        clear U;
        V_1 = reshape(V,[nlength,nsteps]);
        clear V;
        tquv_1 = [T_1; Q_1; U_1; V_1];
        clear T_1 Q_1 U_1 V_1;
        
        istart = iend + 1;
        iend = iend + nsteps;
        w_hat = w_hat + tquv_1 * evec(istart:iend,1:n_mode);
    end
    clear evec;

    w_hat = w_hat * diag((1./sqrt(lambda(1:n_mode))));
    mode_T = reshape(w_hat(1:nlength,:),[n_lon,n_lat,n_mode]);
    mode_Q = reshape(w_hat(nlength+1:2*nlength,:),[n_lon,n_lat,n_mode]);
    mode_U = reshape(w_hat(2*nlength+1:3*nlength,:),[n_lon,n_lat,n_mode]);
    mode_V = reshape(w_hat(3*nlength+1:4*nlength,:),[n_lon,n_lat,n_mode]);
    clear w_hat;
    %w_hat = reshape(w_hat,[n_lon,n_lat,n_mode]);
    for i=1:n_mode
        mode_T(:,:,i) = mode_T(:,:,i) ./ S_mat(:,:,1);
        mode_Q(:,:,i) = mode_Q(:,:,i) ./ S_mat(:,:,1);
        mode_U(:,:,i) = mode_U(:,:,i) ./ S_mat(:,:,1);
        mode_V(:,:,i) = mode_V(:,:,i) ./ S_mat(:,:,1);
    end

    % normalization
    disp('start normalization');
    for i=1:n_mode
        tmp_1 = mode_T(:,:,i);
        tmp_2 = mode_Q(:,:,i);
        tmp_3 = mode_U(:,:,i);
        tmp_4 = mode_V(:,:,i);
        const = sum(sum((tmp_1 .* S_mat(:,:,1)).^2,1),2);
        const = const + sum(sum((tmp_2 .* S_mat(:,:,1)).^2,1),2);
        const = const + sum(sum((tmp_3 .* S_mat(:,:,1)).^2,1),2);
        const = const + sum(sum((tmp_4 .* S_mat(:,:,1)).^2,1),2);
        const = sqrt(const);
        mode_T(:,:,i) = mode_T(:,:,i) / const;
        mode_Q(:,:,i) = mode_Q(:,:,i) / const;
        mode_U(:,:,i) = mode_U(:,:,i) / const;
        mode_V(:,:,i) = mode_V(:,:,i) / const;
    end
    save(file_mode,'lambda','lambda_sum','mode_U','mode_V','mode_T','mode_Q',...
        'n_mode','startYear','endYear','scenario','-v7.3');

end
