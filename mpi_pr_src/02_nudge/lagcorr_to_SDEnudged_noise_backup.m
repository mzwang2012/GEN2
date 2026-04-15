function Y_t_mrlz = lagcorr_to_SDEnudged_noise_backup(C,n_seq,n_rlz,Y_true,alpha)
% Given time-lagge covariance C, 
% Given Y_ture
% simulate Gaussian processes, then apply nudging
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
%% 6. Nudging
Y_t_mrlz = zeros(n_seq,n_mode,n_rlz);
for l=1:n_rlz
    Y_t = zeros(n_seq,n_mode);
    W_t = W_t_mrlz(:,:,l);
    if(alpha <= 1) % tau >=1
        t_seq = (1:n_seq)';
        dt = 1;
        dWdt = zeros(n_seq,n_mode);
        dWdt(2:n_seq,:) = (W_t(2:n_seq,:) - W_t(1:n_seq-1,:))/dt;
        Y_t(1,:) = W_t(1,:) - alpha * (W_t(1,:) - Y_true(1,:));
        for i=2:n_seq
            % dependence on IC
            Y_t(i,:) = Y_t(1,:) * exp(-alpha*(t_seq(i)-t_seq(1)));

            % nudging
            t_tmp = t_seq(1:i);
            t_diff = repmat(t_seq(i) - t_tmp,[1,n_mode]);
            ker = exp(-alpha*t_diff) .* (dWdt(1:i,:) + alpha * Y_true(1:i,:));
            integral = sum(ker, 1) - 0.5 * (ker(1, :) + ker(end, :));
%             Y_t(i,:) = Y_t(i,:) + trapz(t_tmp,ker,1);
            Y_t(i,:) = Y_t(i,:) + integral;
        end
    else
        t_seq = (1:n_seq)';
        tau = 1/alpha;
        t_ker = (1:tau:n_seq)';
        n_ker = length(t_ker);
        W_t_ker = zeros(length(t_ker),n_mode);
        for j=1:n_mode
            W_t_ker(:,j) = interp1(t_seq,W_t(:,j),t_ker,'linear');
        end
        dWdt_ker = zeros(n_ker,n_mode);
        dWdt_ker(2:n_ker,:) = (W_t_ker(2:n_ker,:) - W_t_ker(1:n_ker-1,:))/tau;
        %     dWdt = zeros(n_seq,1);
        %     dWdt(2:n_seq) = (W_t(2:n_seq) - W_t(1:n_seq-1))/dt;
        %     dWdt(1) = dWdt(2);
        %     dWdt_ker = interp1(t_seq,dWdt,t_ker,'linear');
        Y_true_ker = zeros(length(t_ker),n_mode);
        for j=1:n_mode
            Y_true_ker(:,j) = interp1(t_seq,Y_true(:,j),t_ker,'linear');
        end
        Y_t(1,:) = Y_true(1,:);
        for i=2:n_seq
            % dependence on IC
            Y_t(i,:) = Y_t(1,:) * exp(-alpha*(t_seq(i)-t_seq(1)));

            % nudging
            idx = find(t_ker <= t_seq(i));
            t_tmp = t_ker(idx);
            t_diff = repmat(t_seq(i) - t_tmp,[1,n_mode]);
            ker = exp(-alpha*t_diff) .* (dWdt_ker(idx,:) + alpha * Y_true_ker(idx,:));
            integral = tau*(sum(ker, 1) - 0.5 * (ker(1, :) + ker(end, :)));
%             Y_t(i,:) = Y_t(i,:) + trapz(t_tmp,ker,1);
            Y_t(i,:) = Y_t(i,:) + integral;
        end
    
    end
    Y_t_mrlz(:,:,l) = Y_t;
end

end
