%% given time series of training data, construct a reduced-order model:
%% updated 06/02/2024
% long-term trend (function of global mean temperature) + sigma(t)*C * colored white noise
% long-term trends are piecewise linear
% sigma(t)^2 (variance) are also piecewise linear
% We perform a linear fitting for the mean v.s. global temperature for each season separately
% C is the cross-correlation matrix between modes
% Within each season, C is a constant matrix
% noise is generated for each season separately

% Parameters:
% data_nudge: data used for estimaing model parameters
% t_est: estimation / training window
% t_pred: prediction window
function data_pred = rom_glbT_lin_mean_lagcorr_nudge(data_nudge,T_glb,T_glb_valid,t_est,t_pred,maxlag,tau)

alpha = 1 / tau; % tau is the relaxation time for the nudging term

n_hour = 8;
[~,n_mode] = size(data_nudge);
n_est = length(t_est);
n_pred = length(t_pred);
if(mod(n_est,365) > 0 || mod(n_pred,365) > 0)
    error('n_est and n_pred must be multiples of 365!!!');
    return;
end
n_year = n_est / 365 / n_hour;
n_year_pred = n_pred / 365 / n_hour;

% make sure all the vectors are column vectors
% data_nudge = reshape(data_nudge,[n_est,1]);
t_est = reshape(t_est,[n_est,1]);
t_pred = reshape(t_pred,[n_pred,1]);

data_training = data_nudge(t_est,:);

nyear_start = (t_est(1)-1)/365/n_hour+1;
nyear_end = t_est(end) / 365/n_hour;
% parameters of time-lagged covariance
% maxlag = cov_param.maxlag;
% cov_scale = cov_param.scale;
%% extract seasonal mean 
% mu and T_glb are seasonally averaged and stored consecutively
% These two arrays are not used for now
coeff_season_mean = zeros(n_est,n_mode);  % not used
T_glb_season = zeros(size(T_glb));  % not used

% mu and T_glb are seasonally averaged and stored SEPARATELY
mu_est_season = cell(4,1);
mu_est_season{1} = zeros(90*n_hour*n_year,n_mode); % winter
mu_est_season{2} = zeros(92*n_hour*n_year,n_mode); % spring
mu_est_season{3} = zeros(92*n_hour*n_year,n_mode); % summer
mu_est_season{4} = zeros(91*n_hour*n_year,n_mode); % autumn
var_est_season = cell(4,1);
var_est_season{1} = zeros(90*n_hour*n_year,n_mode); % winter
var_est_season{2} = zeros(92*n_hour*n_year,n_mode); % spring
var_est_season{3} = zeros(92*n_hour*n_year,n_mode); % summer
var_est_season{4} = zeros(91*n_hour*n_year,n_mode); % autumn

T_glb_est_season = cell(4,1);
T_glb_est_season{1} = zeros(90*n_hour*n_year,1); % winter
T_glb_est_season{2} = zeros(92*n_hour*n_year,1); % spring
T_glb_est_season{3} = zeros(92*n_hour*n_year,1); % summer
T_glb_est_season{4} = zeros(91*n_hour*n_year,1); % autumn

T_glb_valid_season = cell(4,1);
T_glb_valid_season{1} = zeros(90*n_hour*n_year_pred,1); % winter
T_glb_valid_season{2} = zeros(92*n_hour*n_year_pred,1); % spring
T_glb_valid_season{3} = zeros(92*n_hour*n_year_pred,1); % summer
T_glb_valid_season{4} = zeros(91*n_hour*n_year_pred,1); % autumn

for n=1:n_year
    % winter
    if(n>1)
        i_start = (n-1)*365*n_hour - 31*n_hour + 1;
        i_end   = (n-1)*365*n_hour + 31*n_hour + 28*n_hour;
        j_start = (n-1)*90*n_hour - 31*n_hour + 1;
        j_end   = (n-1)*90*n_hour + 31*n_hour + 28*n_hour;
    else
        i_start = (n-1)*365*n_hour + 1;
        i_end   = (n-1)*365*n_hour + 31*n_hour + 28*n_hour;
        j_start = (n-1)*90*n_hour + 1;
        j_end   = (n-1)*90*n_hour + 31*n_hour + 28*n_hour;
    end
    mu_tmp = mean(data_training(i_start:i_end,:),1);
    coeff_season_mean(i_start:i_end,:) = repmat(mu_tmp,[i_end-i_start+1,1]);
    T_glb_season(i_start:i_end) = repmat(mean(T_glb(i_start:i_end)),[i_end-i_start+1,1]);
    
    mu_est_season{1}(j_start:j_end,:) = repmat(mu_tmp,[i_end-i_start+1,1]);
    T_glb_est_season{1}(j_start:j_end) = repmat(mean(T_glb(i_start:i_end)),[i_end-i_start+1,1]);

    var_tmp = var(data_training(i_start:i_end,:) - mu_tmp,[],1);
    var_est_season{1}(j_start:j_end,:) = repmat(var_tmp,[i_end-i_start+1,1]);
    
    % spring
    i_start = (n-1)*365*n_hour + (60-1)*n_hour + 1;
    i_end   = (n-1)*365*n_hour + 151*n_hour;
    j_start = (n-1)*92*n_hour + 1;
    j_end   = (n-1)*92*n_hour + 31*n_hour + 30*n_hour + 31*n_hour;
    mu_tmp = mean(data_training(i_start:i_end,:),1);
    coeff_season_mean(i_start:i_end,:) = repmat(mu_tmp,[i_end-i_start+1,1]);
    T_glb_season(i_start:i_end) = repmat(mean(T_glb(i_start:i_end)),[i_end-i_start+1,1]);
    
    mu_est_season{2}(j_start:j_end,:) = repmat(mu_tmp,[i_end-i_start+1,1]);
    T_glb_est_season{2}(j_start:j_end) = repmat(mean(T_glb(i_start:i_end)),[i_end-i_start+1,1]);

    var_tmp = var(data_training(i_start:i_end,:) - mu_tmp,[],1);
    var_est_season{2}(j_start:j_end,:) = repmat(var_tmp,[i_end-i_start+1,1]);
    
    % summer
    i_start = (n-1)*365*n_hour + (152-1)*n_hour + 1;
    i_end   = (n-1)*365*n_hour + 243*n_hour;
    j_start = (n-1)*92*n_hour + 1;
    j_end   = (n-1)*92*n_hour + 30*n_hour + 31*n_hour + 31*n_hour;
    mu_tmp = mean(data_training(i_start:i_end,:),1);
    coeff_season_mean(i_start:i_end,:) = repmat(mu_tmp,[i_end-i_start+1,1]);
    T_glb_season(i_start:i_end) = repmat(mean(T_glb(i_start:i_end)),[i_end-i_start+1,1]);
    
    mu_est_season{3}(j_start:j_end,:) = repmat(mu_tmp,[i_end-i_start+1,1]);
    T_glb_est_season{3}(j_start:j_end) = repmat(mean(T_glb(i_start:i_end)),[i_end-i_start+1,1]);

    var_tmp = var(data_training(i_start:i_end,:) - mu_tmp,[],1);
    var_est_season{3}(j_start:j_end,:) = repmat(var_tmp,[i_end-i_start+1,1]);
    
    % autumn
    i_start = (n-1)*365*n_hour + (244-1)*n_hour + 1;
    i_end   = (n-1)*365*n_hour + 334*n_hour;
    j_start = (n-1)*91*n_hour + 1;
    j_end   = (n-1)*91*n_hour + 30*n_hour + 31*n_hour + 30*n_hour;
    mu_tmp = mean(data_training(i_start:i_end,:),1);
    coeff_season_mean(i_start:i_end,:) = repmat(mu_tmp,[i_end-i_start+1,1]);
    T_glb_season(i_start:i_end) = repmat(mean(T_glb(i_start:i_end)),[i_end-i_start+1,1]);
    
    mu_est_season{4}(j_start:j_end,:) = repmat(mu_tmp,[i_end-i_start+1,1]);
    T_glb_est_season{4}(j_start:j_end) = repmat(mean(T_glb(i_start:i_end)),[i_end-i_start+1,1]);

    var_tmp = var(data_training(i_start:i_end,:) - mu_tmp,[],1);
    var_est_season{4}(j_start:j_end,:) = repmat(var_tmp,[i_end-i_start+1,1]);
    
    % winter in last year
    if(n==n_year)
        i_start = (n-1)*365*n_hour + (335-1)*n_hour + 1;
        i_end   = (n-1)*365*n_hour + 365*n_hour;
        j_start = (n-1)*90*n_hour + 31*n_hour + 28*n_hour + 1;
        j_end   = (n-1)*90*n_hour + 31*n_hour + 28*n_hour + 31*n_hour;
        mu_tmp = mean(data_training(i_start:i_end,:),1);
        coeff_season_mean(i_start:i_end,:) = repmat(mu_tmp,[i_end-i_start+1,1]);
        T_glb_season(i_start:i_end) = repmat(mean(T_glb(i_start:i_end)),[i_end-i_start+1,1]);
        
        mu_est_season{1}(j_start:j_end,:) = repmat(mu_tmp,[i_end-i_start+1,1]);
        T_glb_est_season{1}(j_start:j_end) = repmat(mean(T_glb(i_start:i_end)),[i_end-i_start+1,1]);

        var_tmp = var(data_training(i_start:i_end,:) - mu_tmp,[],1);
        var_est_season{1}(j_start:j_end,:) = repmat(var_tmp,[i_end-i_start+1,1]);
    end
end

for n=1:n_year_pred
    % winter
    if(n>1)
        i_start = (n-1)*365*n_hour - 31*n_hour + 1;
        i_end   = (n-1)*365*n_hour + 31*n_hour + 28*n_hour;
        j_start = (n-1)*90*n_hour - 31*n_hour + 1;
        j_end   = (n-1)*90*n_hour + 31*n_hour + 28*n_hour;
    else
        i_start = (n-1)*365*n_hour + 1;
        i_end   = (n-1)*365*n_hour + 31*n_hour + 28*n_hour;
        j_start = (n-1)*90*n_hour + 1;
        j_end   = (n-1)*90*n_hour + 31*n_hour + 28*n_hour;
    end
    T_glb_valid_season{1}(j_start:j_end) = repmat(mean(T_glb_valid(i_start:i_end)),[i_end-i_start+1,1]);
    
    % spring
    i_start = (n-1)*365*n_hour + (60-1)*n_hour + 1;
    i_end   = (n-1)*365*n_hour + 151*n_hour;
    j_start = (n-1)*92*n_hour + 1;
    j_end   = (n-1)*92*n_hour + 31*n_hour + 30*n_hour + 31*n_hour;
    T_glb_valid_season{2}(j_start:j_end) = repmat(mean(T_glb_valid(i_start:i_end)),[i_end-i_start+1,1]);
    
    % summer
    i_start = (n-1)*365*n_hour + (152-1)*n_hour + 1;
    i_end   = (n-1)*365*n_hour + 243*n_hour;
    j_start = (n-1)*92*n_hour + 1;
    j_end   = (n-1)*92*n_hour + 30*n_hour + 31*n_hour + 31*n_hour;
    T_glb_valid_season{3}(j_start:j_end) = repmat(mean(T_glb_valid(i_start:i_end)),[i_end-i_start+1,1]);

    % autumn
    i_start = (n-1)*365*n_hour + (244-1)*n_hour + 1;
    i_end   = (n-1)*365*n_hour + 334*n_hour;
    j_start = (n-1)*91*n_hour + 1;
    j_end   = (n-1)*91*n_hour + 30*n_hour + 31*n_hour + 30*n_hour;
    T_glb_valid_season{4}(j_start:j_end) = repmat(mean(T_glb_valid(i_start:i_end)),[i_end-i_start+1,1]);

    % winter in last year
    if(n==n_year_pred)
        i_start = (n-1)*365*n_hour + (335-1)*n_hour + 1;
        i_end   = (n-1)*365*n_hour + 365*n_hour;
        j_start = (n-1)*90*n_hour + 31*n_hour + 28*n_hour + 1;
        j_end   = (n-1)*90*n_hour + 31*n_hour + 28*n_hour + 31*n_hour;
        T_glb_valid_season{1}(j_start:j_end) = repmat(mean(T_glb_valid(i_start:i_end)),[i_end-i_start+1,1]);
    end
end

%% linear regression to get mu(t) = p_0 + p_1 *t
% p0 = zeros(n_mode,1);
% p1 = zeros(n_mode,1);
% data_nudge_fluct = zeros(size(data_nudge));
% % for j=1:n_mode
% %     mdl = polyfit(T_glb,data_nudge(:,j),1);
% %     p1(j) = mdl(1);
% %     p0(j) = mdl(2);
% %     data_nudge_fluct(:,j) = data_nudge(:,j) - (p0(j) + p1(j)*T_glb);
% % end

% for j=1:n_mode
%     mdl = polyfit(T_glb_season,coeff_season_mean(:,j),1);
%     p1(j) = mdl(1);
%     p0(j) = mdl(2);
%     data_nudge_fluct(:,j) = data_nudge(:,j) - (p0(j) + p1(j)*T_glb_season);
% end

p0_mu = zeros(n_mode,4);
p1_mu = zeros(n_mode,4);
p0_var = zeros(n_mode,4);
p1_var = zeros(n_mode,4);
% data_nudge_fluct = zeros(size(data_nudge));

mu_rom_season = cell(4,1);
mu_rom_season{1} = zeros(90*n_hour*n_year,n_mode); % winter
mu_rom_season{2} = zeros(92*n_hour*n_year,n_mode); % spring
mu_rom_season{3} = zeros(92*n_hour*n_year,n_mode); % summer
mu_rom_season{4} = zeros(91*n_hour*n_year,n_mode); % autumn

mu_valid_season = cell(4,1);
mu_valid_season{1} = zeros(90*n_hour*n_year_pred,n_mode); % winter
mu_valid_season{2} = zeros(92*n_hour*n_year_pred,n_mode); % spring
mu_valid_season{3} = zeros(92*n_hour*n_year_pred,n_mode); % summer
mu_valid_season{4} = zeros(91*n_hour*n_year_pred,n_mode); % autumn

var_rom_season = cell(4,1);
var_rom_season{1} = zeros(90*n_hour*n_year,n_mode); % winter
var_rom_season{2} = zeros(92*n_hour*n_year,n_mode); % spring
var_rom_season{3} = zeros(92*n_hour*n_year,n_mode); % summer
var_rom_season{4} = zeros(91*n_hour*n_year,n_mode); % autumn

var_valid_season = cell(4,1);
var_valid_season{1} = zeros(90*n_hour*n_year_pred,n_mode); % winter
var_valid_season{2} = zeros(92*n_hour*n_year_pred,n_mode); % spring
var_valid_season{3} = zeros(92*n_hour*n_year_pred,n_mode); % summer
var_valid_season{4} = zeros(91*n_hour*n_year_pred,n_mode); % autumn

for k=1:4
    for j=1:n_mode
        mdl = polyfit(T_glb_est_season{k},mu_est_season{k}(:,j),1);
        p1_mu(j,k) = mdl(1);
        p0_mu(j,k) = mdl(2);
        mu_rom_season{k}(:,j) = (p0_mu(j,k) + p1_mu(j,k)*T_glb_est_season{k});
        mu_valid_season{k}(:,j) = (p0_mu(j,k) + p1_mu(j,k)*T_glb_valid_season{k});

        mdl = polyfit(T_glb_est_season{k},var_est_season{k}(:,j),1);
        p1_var(j,k) = mdl(1);
        p0_var(j,k) = mdl(2);
        var_rom_season{k}(:,j) = (p0_var(j,k) + p1_var(j,k)*T_glb_est_season{k});
        var_valid_season{k}(:,j) = (p0_var(j,k) + p1_var(j,k)*T_glb_valid_season{k});
    end
end

mu_rom = zeros(n_est,n_mode);
var_rom = zeros(n_est,n_mode);
mu_valid = zeros(n_pred,n_mode);
var_valid = zeros(n_pred,n_mode);

for n=1:n_year_pred
    % winter
    i_start = (n-1)*365*n_hour + 1;
    i_end   = (n-1)*365*n_hour + 31*n_hour + 28*n_hour;
    j_start = (n-1)*90*n_hour + 1;
    j_end   = (n-1)*90*n_hour + 31*n_hour + 28*n_hour;
    if(n <= n_year)
        mu_rom(i_start:i_end,:) = mu_rom_season{1}(j_start:j_end,:);
        var_rom(i_start:i_end,:) = var_rom_season{1}(j_start:j_end,:);
    end
    mu_valid(i_start:i_end,:) = mu_valid_season{1}(j_start:j_end,:);
    var_valid(i_start:i_end,:) = var_valid_season{1}(j_start:j_end,:);
    % spring
    i_start = (n-1)*365*n_hour + (60-1)*n_hour + 1;
    i_end   = (n-1)*365*n_hour + 151*n_hour;
    j_start = (n-1)*92*n_hour + 1;
    j_end   = (n-1)*92*n_hour + 31*n_hour + 30*n_hour + 31*n_hour;
    if(n <= n_year)
        mu_rom(i_start:i_end,:) = mu_rom_season{2}(j_start:j_end,:);
        var_rom(i_start:i_end,:) = var_rom_season{2}(j_start:j_end,:);
    end
    mu_valid(i_start:i_end,:) = mu_valid_season{2}(j_start:j_end,:);
    var_valid(i_start:i_end,:) = var_valid_season{2}(j_start:j_end,:);
    % summer
    i_start = (n-1)*365*n_hour + (152-1)*n_hour + 1;
    i_end   = (n-1)*365*n_hour + 243*n_hour;
    j_start = (n-1)*92*n_hour + 1;
    j_end   = (n-1)*92*n_hour + 30*n_hour + 31*n_hour + 31*n_hour;
    if(n <= n_year)
        mu_rom(i_start:i_end,:) = mu_rom_season{3}(j_start:j_end,:);
        var_rom(i_start:i_end,:) = var_rom_season{3}(j_start:j_end,:);
    end
    mu_valid(i_start:i_end,:) = mu_valid_season{3}(j_start:j_end,:);
    var_valid(i_start:i_end,:) = var_valid_season{3}(j_start:j_end,:);
    % autumn
    i_start = (n-1)*365*n_hour + (244-1)*n_hour + 1;
    i_end   = (n-1)*365*n_hour + 334*n_hour;
    j_start = (n-1)*91*n_hour + 1;
    j_end   = (n-1)*91*n_hour + 30*n_hour + 31*n_hour + 30*n_hour;
    if(n <= n_year)
        mu_rom(i_start:i_end,:) = mu_rom_season{4}(j_start:j_end,:);
        var_rom(i_start:i_end,:) = var_rom_season{4}(j_start:j_end,:);
    end
    mu_valid(i_start:i_end,:) = mu_valid_season{4}(j_start:j_end,:);
    var_valid(i_start:i_end,:) = var_valid_season{4}(j_start:j_end,:);
    % winter
    i_start = (n-1)*365*n_hour + (335-1)*n_hour + 1;
    i_end   = (n-1)*365*n_hour + 365*n_hour;
    j_start = (n-1)*90*n_hour + 31*n_hour + 28*n_hour + 1;
    j_end   = (n-1)*90*n_hour + 31*n_hour + 28 *n_hour+ 31*n_hour;
    if(n <= n_year)
        mu_rom(i_start:i_end,:) = mu_rom_season{1}(j_start:j_end,:);
        var_rom(i_start:i_end,:) = var_rom_season{1}(j_start:j_end,:);
    end
    mu_valid(i_start:i_end,:) = mu_valid_season{1}(j_start:j_end,:);
    var_valid(i_start:i_end,:) = var_valid_season{1}(j_start:j_end,:);
end


% check if there is any negative variance
% idx = find(var_valid(:) < 0);
% [idx_1,idx_2] = ind2sub(size(var_valid),idx);
% if(~isempty(idx))
%     fprintf('negative variance found at %d, %d\n',idx_1,idx_2);
%     return;
% end
% data_nudge_fluct = (data_nudge - mu_rom);
% data_nudge_fluct = (data_nudge - mu_valid) ./ sqrt(var_valid);
data_nudge_fluct = data_nudge - mu_valid;

%% separate data for each season, and compute time-lagged covariance
data_nudge_season = cell(4,1);
data_nudge_season{1} = zeros(90*n_hour*n_year_pred,n_mode); % winter
data_nudge_season{2} = zeros(92*n_hour*n_year_pred,n_mode); % spring
data_nudge_season{3} = zeros(92*n_hour*n_year_pred,n_mode); % summer
data_nudge_season{4} = zeros(91*n_hour*n_year_pred,n_mode); % autumn
corr_season = cell(maxlag+1,4);
for k=1:4
    for i=0:maxlag
        corr_season{i+1,k} = zeros(n_mode);
    end
end
for n=1:n_year_pred
    i_start = (n-1)*365*n_hour + 1;
    i_end   = (n-1)*365*n_hour + 31*n_hour + 28*n_hour;
    j_start = (n-1)*90*n_hour + 1;
    j_end   = (n-1)*90*n_hour + 31*n_hour + 28*n_hour;
    data_nudge_season{1}(j_start:j_end,:) = data_nudge_fluct(i_start:i_end,:);
    % compute time-lagged covariance
    % Only use training data!!!
    if(n >= nyear_start && n <= nyear_end)
        for i=0:maxlag
            corr_season{i+1,1} = corr_season{i+1,1} + ...
                data_nudge_season{1}(j_start:j_end-i,:)'*data_nudge_season{1}(j_start+i:j_end,:);
        end
    end

    i_start = (n-1)*365*n_hour + (60-1)*n_hour + 1;
    i_end   = (n-1)*365*n_hour + 151*n_hour;
    j_start = (n-1)*92*n_hour + 1;
    j_end   = (n-1)*92*n_hour + 31*n_hour + 30*n_hour + 31*n_hour;
    data_nudge_season{2}(j_start:j_end,:) = data_nudge_fluct(i_start:i_end,:);
    % compute time-lagged covariance
    % Only use training data!!!
    if(n >= nyear_start && n <= nyear_end)
        for i=0:maxlag
            corr_season{i+1,2} = corr_season{i+1,2} + ...
                data_nudge_season{2}(j_start:j_end-i,:)'*data_nudge_season{2}(j_start+i:j_end,:);
        end
    end

    i_start = (n-1)*365*n_hour + (152-1)*n_hour + 1;
    i_end   = (n-1)*365*n_hour + 243*n_hour;
    j_start = (n-1)*92*n_hour + 1;
    j_end   = (n-1)*92*n_hour + 30*n_hour + 31*n_hour + 31*n_hour;
    data_nudge_season{3}(j_start:j_end,:) = data_nudge_fluct(i_start:i_end,:);
    % compute time-lagged covariance
    % Only use training data!!!
    if(n >= nyear_start && n <= nyear_end)
        for i=0:maxlag
            corr_season{i+1,3} = corr_season{i+1,3} + ...
                data_nudge_season{3}(j_start:j_end-i,:)'*data_nudge_season{3}(j_start+i:j_end,:);
        end
    end

    i_start = (n-1)*365*n_hour + (244-1)*n_hour + 1;
    i_end   = (n-1)*365*n_hour + 334*n_hour;
    j_start = (n-1)*91*n_hour + 1;
    j_end   = (n-1)*91*n_hour + 30*n_hour + 31*n_hour + 30*n_hour;
    data_nudge_season{4}(j_start:j_end,:) = data_nudge_fluct(i_start:i_end,:);
    % compute time-lagged covariance
    % Only use training data!!!
    if(n >= nyear_start && n <= nyear_end)
        for i=0:maxlag
            corr_season{i+1,4} = corr_season{i+1,4} + ...
                data_nudge_season{4}(j_start:j_end-i,:)'*data_nudge_season{4}(j_start+i:j_end,:);
        end
    end

    i_start = (n-1)*365*n_hour + (335-1)*n_hour + 1;
    i_end   = (n-1)*365*n_hour + 365*n_hour;
    j_start = (n-1)*90*n_hour + 31*n_hour + 28*n_hour + 1;
    j_end   = (n-1)*90*n_hour + 31*n_hour + 28*n_hour + 31*n_hour;
    data_nudge_season{1}(j_start:j_end,:) = data_nudge_fluct(i_start:i_end,:);
    % compute time-lagged covariance
    % Only use training data!!!
    if(n >= nyear_start && n <= nyear_end)
        for i=0:maxlag
            corr_season{i+1,1} = corr_season{i+1,1} + ...
                data_nudge_season{1}(j_start:j_end-i,:)'*data_nudge_season{1}(j_start+i:j_end,:);
        end
    end
end
% normalize
season_days = [90,92,92,91];
for k=1:4
    l1 = (nyear_end-nyear_start+1)*season_days(k)*n_hour;
    for i=0:maxlag
%         corr_season{i+1,k} = corr_season{i+1,k}/(l1-i);
        % Biased estimation!!! But this ensures the noise covariance is
        % positve semi-definite
        corr_season{i+1,k} = corr_season{i+1,k}/l1; 
    end
end
clear data_nudge_fluct;
%% compute correlation and Cholesky decomposition (Eq.(9) in the NeurIPS paper)
% corr_season = zeros(n_mode,n_mode,4);
% L_season = zeros(n_mode,n_mode,4);  % L_season is C_s in Eq.(9)
% L_inv_season = zeros(n_mode,n_mode,4); % C_s^{-1}
% for i=1:4
%     [l1,~] = size(data_nudge_season{i});
%     corr_season(:,:,i) = data_nudge_season{i}' * data_nudge_season{i} / l1;
%     L_season(:,:,i) = chol(corr_season(:,:,i))';
%     L_inv_season(:,:,i) = inv(L_season(:,:,i));
% end
% % extract the "noise" part by transforming the data with L_inv
% data_nudge_noise = cell(4,1);
% data_nudge_noise{1} = zeros(90*n_hour*n_year,n_mode); % winter
% data_nudge_noise{2} = zeros(92*n_hour*n_year,n_mode); % spring
% data_nudge_noise{3} = zeros(92*n_hour*n_year,n_mode); % summer
% data_nudge_noise{4} = zeros(91*n_hour*n_year,n_mode); % autumn
% % Eq.(10) in the NeurIPS paper
% for i=1:4
%     tmp = L_inv_season(:,:,i) * data_nudge_season{i}';
%     data_nudge_noise{i} = tmp';  % w_s(t) in Eq. (10)
% end
% clear data_nudge_season;
%% given time-lagged covariance, simulate Gaussian process
data_pred_season = cell(4,1);
for k=1:4
    C_tmp = cell(maxlag+1,1);
    for i=1:maxlag+1
        C_tmp{i} = corr_season{i,k};
    end
    n_pred_season = n_year_pred*season_days(k)*n_hour;
    tic;
    data_pred_season{k} = ...
        lagcorr_to_SDEnudged_noise(C_tmp,n_pred_season,1,data_nudge_season{k},alpha);
    toc;
end

%% concatenate four seasons into full-year time series
data_pred_fluct = zeros(n_pred,n_mode);
offset = 0;
for n=1:n_year_pred
    % winter
    i_start = (n-1)*365*n_hour + 1 + offset;
    i_end   = (n-1)*365*n_hour + 31*n_hour + 28*n_hour + offset;
    j_start = (n-1)*90*n_hour + 1;
    j_end   = (n-1)*90*n_hour + 31*n_hour + 28*n_hour;
    data_pred_fluct(i_start:i_end,:) = data_pred_season{1}(j_start:j_end,:);
    % spring
    i_start = (n-1)*365*n_hour + 59*n_hour + 1 + offset;
    i_end   = (n-1)*365*n_hour + 151*n_hour + offset;
    j_start = (n-1)*92*n_hour + 1;
    j_end   = (n-1)*92*n_hour + 31*n_hour + 30*n_hour + 31*n_hour;
    data_pred_fluct(i_start:i_end,:) = data_pred_season{2}(j_start:j_end,:);
    % summer
    i_start = (n-1)*365*n_hour + 151*n_hour + 1 + offset;
    i_end   = (n-1)*365*n_hour + 243*n_hour + offset;
    j_start = (n-1)*92*n_hour + 1;
    j_end   = (n-1)*92*n_hour + 30*n_hour + 31*n_hour + 31*n_hour;
    data_pred_fluct(i_start:i_end,:) = data_pred_season{3}(j_start:j_end,:);
    % autumn
    i_start = (n-1)*365*n_hour + 243*n_hour + 1 + offset;
    i_end   = (n-1)*365*n_hour + 334*n_hour + offset;
    j_start = (n-1)*91*n_hour + 1;
    j_end   = (n-1)*91*n_hour + 30*n_hour + 31*n_hour + 30*n_hour;
    data_pred_fluct(i_start:i_end,:) = data_pred_season{4}(j_start:j_end,:);
    % winter
    i_start = (n-1)*365*n_hour + 334*n_hour + 1 + offset;
    i_end   = (n-1)*365*n_hour + 365*n_hour + offset;
    j_start = (n-1)*90*n_hour + 31*n_hour + 28*n_hour + 1;
    j_end   = (n-1)*90*n_hour + 31*n_hour + 28*n_hour + 31*n_hour;
    data_pred_fluct(i_start:i_end,:) = data_pred_season{1}(j_start:j_end,:);
end



clear data_nudge_noise;

% add back linear part
% data_pred = zeros(n_pred,n_mode);
% for j_mode = 1:n_mode
%     data_pred(:,j_mode) = data_pred_fluct(:,j_mode) + ...
%         p0(j_mode) + p1(j_mode) * T_glb_season(t_pred); % Eq.(11)
% end
% data_pred = data_pred_fluct.*sqrt(var_valid) + mu_valid;
data_pred = data_pred_fluct + mu_valid;




