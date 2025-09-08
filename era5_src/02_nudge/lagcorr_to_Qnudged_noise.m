function Y_t_mrlz = lagcorr_to_Qnudged_noise(C,n_seq,n_rlz,Y_true,alpha)
% Given time-lagge covariance C, 
% Given Y_ture
% simulate Gaussian processes, then apply nudging via quantile mapping
% n_seq: length of simulated process
% n_rlz: number of realizaitons
%% Definition: C{tau} = E{x(t)x^T(t+\tau)}
%% 1. Prescribe the Covariance Matrices C{1}...C{p+1}
[l1,~] = size(C);
maxlag = l1 - 1;                 % Maximum lag (VAR order)
[n_mode,~] = size(C{1,1});   % Dimension of the process (number of components)
disp([maxlag,n_mode]);

%% 2. Solve the Yule–Walker Equations for VAR(p)
% Build the block Toeplitz matrix Gamma of size (k*p) x (k*p)
Gamma = zeros(n_mode*maxlag, n_mode*maxlag);
for i = 1:maxlag
    for j = 1:maxlag
        lag = i-j;
        if(lag >= 0)
            Gamma((i-1)*n_mode+1:i*n_mode, (j-1)*n_mode+1:j*n_mode) = C{lag+1};
        else
            Gamma((i-1)*n_mode+1:i*n_mode, (j-1)*n_mode+1:j*n_mode) = C{-lag+1}';
        end
    end
end

% Build the right-hand side (stacking C(1) to C(p))
RHS = zeros(n_mode*maxlag, n_mode);
for i = 1:maxlag
    RHS((i-1)*n_mode+1:i*n_mode, :) = C{i+1};
end

% Solve for the stacked VAR coefficients:
Phi_stack = Gamma \ RHS;  % (k*p) x k

% Extract individual VAR coefficient matrices Phi{1} ... Phi{p}
Phi = cell(maxlag, 1);
for i = 1:maxlag
    Phi{i} = Phi_stack((i-1)*n_mode+1:i*n_mode, :);
    % Transpose!!! ChatGPT missed this transpose operation
    Phi{i} = Phi{i}';
end

%% 3. Compute the Noise Covariance Q
% Use the lag-0 equation: C(0) = sum_{i=1}^p Phi_i * C(i) + Q.
temp = zeros(n_mode);
for i = 1:maxlag
    temp = temp + Phi{i} * C{i+1};
end
Q = C{1} - temp;
% check symmetry of Q
error = Q - Q';
if(max(abs(error)) > 1e-6)
    disp('Q is not symmetric!!!');
    return;
end
Q = (Q + Q')/2;
Lq = chol(Q)';
%% 4. Construct the Companion Form (State-Space Representation)
% The state vector is z(t) = [ x(t); x(t-1); ...; x(t-p+1) ] of size (k*p) x 1.
% State update: z(t+1) = A_comp * z(t) + B_comp * e(t)
% Observation:  x(t)   = C_obs * z(t)
% A_comp = [Phi_stack'; eye(k*(p-1)), zeros(k*(p-1), k)];
% B_comp = [eye(k); zeros(k*(p-1), k)];
% C_obs  = [eye(k), zeros(k, k*(p-1))];

%% 5. simulate using autoregressive form
W_t_mrlz = zeros(n_seq,n_mode,n_rlz);
for l=1:n_rlz
    W_t = zeros(n_mode, n_seq+maxlag);  % observed process
    for t = maxlag+1:maxlag+n_seq
        for i = 1:maxlag
            W_t(:,t) = W_t(:,t) + Phi{i} * W_t(:,t-i);
        end
        e = mvnrnd(zeros(1,n_mode),Q,1)';
        W_t(:,t) = W_t(:,t) + e;
    end
    W_t(:,1:maxlag) = [];
    W_t = W_t';
    W_t_mrlz(:,:,l) = W_t;
end
%% 6. Extract the "noise" term from true data
e_true = zeros(n_mode,n_seq);
Y_true = Y_true';
for t=2:n_seq
    maxlag_tmp = min(t-1,maxlag);
    e_true(:,t) = Y_true(:,t);
    for i=1:maxlag_tmp
        e_true(:,t) = e_true(:,t) - Phi{i} * Y_true(:,t-i);
    end
end
disp('Finished extracting e_true!!!');

%% Quantile mapping
e_true = Lq \ e_true;
e_true = e_true(:,2:end);
[f, x] = ecdf(e_true(:));

% Adjust min and max value of x to avoid singularity of "norminv"
x(1) = x(1) - 0.01*(x(3) - x(2));
x(end) = x(end) + 0.01*(x(end) - x(end-1));
Fhat = @(z) interp1(x, f, z, 'linear', 'extrap');
cdf_estimates = Fhat(e_true(:));
gaussianSamples = norminv(cdf_estimates, 0, 1);
e_true = reshape(gaussianSamples,[n_mode,n_seq-1]);
e_true = Lq * e_true;

%% 7. "Nudging" by applying e_true as the noise term
Y_t_mrlz = zeros(n_seq,n_mode,n_rlz);
for l=1:n_rlz
    Y_t = zeros(n_mode, n_seq);  % observed process
    Y_t(:,1) = Y_true(:,1);
    for t = 2:n_seq
        maxlag_tmp = min(t-1,maxlag);
        for i = 1:maxlag_tmp
            Y_t(:,t) = Y_t(:,t) + Phi{i} * Y_t(:,t-i);
        end
        Y_t(:,t) = Y_t(:,t) + e_true(:,t-1);
    end
    Y_t = Y_t';
    Y_t_mrlz(:,:,l) = Y_t;
end

end
