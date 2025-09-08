clear;
close all;

%% Initialization

flag = 2;   % 1 for computing covariance matrix
            % 2 for eigen decomposition

n_eig = 2000;

startYear = 1979;
endYear = 2018;
skipstep = 1;
n_years = endYear - startYear + 1;
n_variables = 4;
%n_days =  n_years * 365;

folder = '/home/x-mwang8/data_proj_mth24/MW_nudging/ERA5/ERA5_Struct_Level71/';
folder_clim = '/home/x-mwang8/data_proj_mth24/MW_nudging/ERA5/PCA_UVTQ_3hr/79_18/';
file_clim = strcat(folder_clim,'ERA5_Level71_Clim_Mean_Year_',num2str(startYear,'%d'),...
    '_',num2str(endYear,'%d'),'_240x120_k4.nc');
folder_output = folder_clim;


nsteps = 365*8;

% load coordinates
load('clim_grid.mat');
[n_lon,n_lat] = size(lon_struct);

if(flag == 1)
    %% Compute covariance matrix for PCA
    outname = strcat(folder_output,'matxtx_tquv_3hr_79_18.mat');
    if(isfile(outname))
        disp('matxtx file already exists!!!');
        return
    end
    % initialization
    n_snaps = n_years*nsteps;
    S_vec = sqrt(sin((90 - lat_struct(1,:))/180*pi));
    S_mat = repmat(reshape(S_vec,[1,n_lat]),[n_lon,1]);
    nlength = n_lon * n_lat;    
    mat_xtx = zeros(n_snaps,n_snaps);

    % read climatological mean and global standar deviation
    T_mean = ncread(file_clim,'T_mean');
    Q_mean = ncread(file_clim,'Q_mean');
    U_mean = ncread(file_clim,'U_mean');
    V_mean = ncread(file_clim,'V_mean');
    T_glb_std = ncread(file_clim,'T_glb_std');
    Q_glb_std = ncread(file_clim,'Q_glb_std');
    U_glb_std = ncread(file_clim,'U_glb_std');
    V_glb_std = ncread(file_clim,'V_glb_std');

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
        tic;
        file_input = strcat(folder,'ERA5_Level71_Year',num2str(year1,'%d'),'_240x120_k4.nc');
        U = ncread(file_input,'U');
        V = ncread(file_input,'V');
        T = ncread(file_input,'T');
        Q = ncread(file_input,'Q');
        % fix bug
        %[U,V,T,Q] = fixbug_level71(U,V,T,Q,year1);
        toc;
        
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
            tic;
            file_input = strcat(folder,'ERA5_Level71_Year',num2str(year2,'%d'),'_240x120_k4.nc');
            T = ncread(file_input,'T');
            Q = ncread(file_input,'Q');
            U = ncread(file_input,'U');
            V = ncread(file_input,'V');
            % fix bug
            %[U,V,T,Q] = fixbug_level71(U,V,T,Q,year2);
            toc;
            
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
             'istart','iend','jstart','jend','year1','year2','-v7.3');


elseif(flag == 2)
    %% compute PCA modes
    % initialization
    n_snaps = n_years*nsteps;
    S_vec = sqrt(sin((90 - lat_struct(1,:))/180*pi));
    S_mat = repmat(reshape(S_vec,[1,n_lat]),[n_lon,1]);
    nlength = n_lon * n_lat;     
    inname = strcat(folder_output,'matxtx_tquv_3hr_79_18.mat');
    load(inname,'mat_xtx');
    lambda_sum = trace(mat_xtx);
    % save(strcat(folder_output,'lambda_sum_79_18.mat'),'lambda_sum');
    % return;
    %disp('saved lambda_sum');

    outname = strcat(folder_output,'modes_tquv_3hr_79_18.mat');
    %save(outname,...
    %    'n_eig','startYear','endYear','-v7.3');

    disp('start eig');
    tic;
    [evec,D] = eigs(mat_xtx,n_eig);
    toc;
    disp('end eig');
    clear mat_xtx;
    [lambda,ind] = sort(diag(abs(D)),'descend');
    % Note: there should be 365 zero eigenvalues because we are subtracting climatological mean
    evec = evec(:,ind);

    % read climatological mean and global standar deviation
    T_mean = ncread(file_clim,'T_mean');
    Q_mean = ncread(file_clim,'Q_mean');
    U_mean = ncread(file_clim,'U_mean');
    V_mean = ncread(file_clim,'V_mean');
    T_glb_std = ncread(file_clim,'T_glb_std');
    Q_glb_std = ncread(file_clim,'Q_glb_std');
    U_glb_std = ncread(file_clim,'U_glb_std');
    V_glb_std = ncread(file_clim,'V_glb_std');

    istart = 0;
    iend = 0;
    w_hat = zeros(nlength*n_variables,n_eig);
    for year1 = startYear:endYear
        disp(year1);
        tic;
        % WARNING: loading mean-subtracted fields!!!
        file_input = strcat(folder,'ERA5_Level71_Year',num2str(year1,'%d'),'_240x120_k4.nc');
        T = ncread(file_input,'T');
        Q = ncread(file_input,'Q');
        U = ncread(file_input,'U');
        V = ncread(file_input,'V');
        % fix bug
        %[U,V,T,Q] = fixbug_level71(U,V,T,Q,year1);
        toc;
        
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
        w_hat = w_hat + tquv_1 * evec(istart:iend,1:n_eig);
    end
    clear evec;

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
%     if(n_eig > 500)
%         w_hat_Tmx_1 = w_hat_U(:,:,1:500);
%         w_hat_huss_1 = w_hat_V(:,:,1:500);
%         w_hat_u_1 = w_hat_T(:,:,1:500);
%         w_hat_v_1 = w_hat_Q(:,:,1:500);
%         w_hat_Tmx_2 = w_hat_U(:,:,501:1000);
%         w_hat_huss_2 = w_hat_V(:,:,501:1000);
%         w_hat_u_2 = w_hat_T(:,:,501:1000);
%         w_hat_v_2 = w_hat_Q(:,:,501:1000);
%     end
    save(outname,'lambda','lambda_sum','w_hat_U','w_hat_V','w_hat_T','w_hat_Q',...
        'n_eig','startYear','endYear','-v7.3');

end
