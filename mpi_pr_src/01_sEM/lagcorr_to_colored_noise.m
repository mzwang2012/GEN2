function x_sim_mrlz = lagcorr_to_colored_noise(C,T,n_rlz,check_error)
% Given time-lagge covariance C, simulate Gaussian processes
% T: length of simulated process
% n_rlz: number of realizaitons
%% Definition: C{tau} = E{x(t)x^T(t+\tau)}
%% 1. Prescribe the Covariance Matrices C{1}...C{p+1}
[l1,~] = size(C);
p = l1 - 1;                 % Maximum lag (VAR order)
[k,~] = size(C{1,1});   % Dimension of the process (number of components)
disp([p,k]);

%% 2. Solve the Yule–Walker Equations for VAR(p)
% Build the block Toeplitz matrix Gamma of size (k*p) x (k*p)
Gamma = zeros(k*p, k*p);
for i = 1:p
    for j = 1:p
        lag = i-j;
        if(lag >= 0)
            Gamma((i-1)*k+1:i*k, (j-1)*k+1:j*k) = C{lag+1};
        else
            Gamma((i-1)*k+1:i*k, (j-1)*k+1:j*k) = C{-lag+1}';
        end
    end
end
% Debug only!!!!!
if(rcond(Gamma) < 1e-10)
    save('ill_cond_cov.mat','C');
end
% Build the right-hand side (stacking C(1) to C(p))
RHS = zeros(k*p, k);
for i = 1:p
    RHS((i-1)*k+1:i*k, :) = C{i+1};
end

% Solve for the stacked VAR coefficients:
Phi_stack = Gamma \ RHS;  % (k*p) x k

% Extract individual VAR coefficient matrices Phi{1} ... Phi{p}
Phi = cell(p, 1);
for i = 1:p
    Phi{i} = Phi_stack((i-1)*k+1:i*k, :);
    % Transpose!!! ChatGPT missed this transpose operation
    Phi{i} = Phi{i}';
end

%% 3. Compute the Noise Covariance Q
% Use the lag-0 equation: C(0) = sum_{i=1}^p Phi_i * C(i) + Q.
temp = zeros(k);
for i = 1:p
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
%% 4. Construct the Companion Form (State-Space Representation)
% The state vector is z(t) = [ x(t); x(t-1); ...; x(t-p+1) ] of size (k*p) x 1.
% State update: z(t+1) = A_comp * z(t) + B_comp * e(t)
% Observation:  x(t)   = C_obs * z(t)
% A_comp = [Phi_stack'; eye(k*(p-1)), zeros(k*(p-1), k)];
% B_comp = [eye(k); zeros(k*(p-1), k)];
% C_obs  = [eye(k), zeros(k, k*(p-1))];

%% 5. simulate using autoregressive form
x_sim_mrlz = zeros(T,k,n_rlz);
for l=1:n_rlz
    x_sim = zeros(k, T+p);  % observed process
    for t = p+1:p+T
        for i = 1:p
            x_sim(:,t) = x_sim(:,t) + Phi{i} * x_sim(:,t-i);
        end
        e = mvnrnd(zeros(1,k),Q,1)';
        x_sim(:,t) = x_sim(:,t) + e;
    end
    x_sim(:,1:p) = [];
    x_sim = x_sim';
    x_sim_mrlz(:,:,l) = x_sim;
end

%% 6. Estimate the Empirical Autocovariances from the Simulated Data
% We estimate the autocovariance for lags 0,...,p.
empiricalC = cell(p+1, 1);
for tau = 0:p
    empiricalC{tau+1} = zeros(k);
end

for l=1:n_rlz
    x_sim = x_sim_mrlz(:,:,l);
    x_mean = mean(x_sim, 1);  % sample mean (should be near zero)
    x_centered = x_sim - repmat(x_mean, T, 1);
%     x_centered = x_sim;
    for tau = 0:p
        cov_tau = zeros(k);
        count = 0;
        for t = 1:(T - tau)
            cov_tau = cov_tau + (x_centered(t,:)' * x_centered(t+tau,:));
            count = count + 1;
        end
        empiricalC{tau+1} = empiricalC{tau+1} + cov_tau / count;
    end
end
for tau = 0:p
    empiricalC{tau+1} = empiricalC{tau+1} / n_rlz;
end
%% 7. Validate by Comparing Prescribed and Empirical Covariances
if(check_error)
    fprintf('Lag\tPrescribed (trace) \tEmpirical (trace) \tRelative Error\n');
    for tau = 0:p
        prescribed_trace = trace(C{tau+1});
        empirical_trace = trace(empiricalC{tau+1});
        rel_error = abs(prescribed_trace - empirical_trace) / abs(prescribed_trace);
        fprintf('%d\t%.4f\t\t\t%.4f\t\t\t%.4f\n', tau, prescribed_trace, empirical_trace, rel_error);
    end
    
    %% Error of the entire covariance matrix
    % fprintf('Lag\tFrobenius of cov \t Frobenius norm of Error\n');
    % for tau = 0:p
    %     prescribed_fro = norm(C{tau+1},'fro');
    %     fro_error = norm(C{tau+1} - empiricalC{tau+1},'fro');
    % %     fprintf('%d\t%.4f\t\t\t%.4f\n', tau, prescribed_fro, fro_error);
    % end
    % disp([n_rlz,T/1000,prescribed_fro,fro_error]);
    
    for tau = 0:p
        prescribed_max = max(C{tau+1}(:));
        max_error = max(C{tau+1}(:) - empiricalC{tau+1}(:));
    %     fprintf('%d\t%.4f\t\t\t%.4f\n', tau, prescribed_fro, fro_error);
    end
    disp([n_rlz,T/1000,prescribed_max,max_error])
end

end
