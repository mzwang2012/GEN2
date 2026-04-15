function Y_t_mrlz = lagcorr_to_SDEnudged_noise(C,n_seq,n_rlz,Y_true,alpha)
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
L_Q = chol(Q, 'lower');
W_t_mrlz = zeros(n_seq,n_mode,n_rlz);
for l=1:n_rlz
    E_all = L_Q * randn(n_mode, n_seq);
    W_t = zeros(n_mode, n_seq+maxlag);
    for t = maxlag+1:maxlag+n_seq
        for i = 1:maxlag
            W_t(:,t) = W_t(:,t) + Phi{i} * W_t(:,t-i);
        end
        W_t(:,t) = W_t(:,t) + E_all(:, t-maxlag);
    end
    W_t(:,1:maxlag) = [];
    W_t = W_t';
    W_t_mrlz(:,:,l) = W_t;
end
%% 6. Nudging — O(n) via exponential recurrence instead of O(n^2) re-summation
%  The integral S_i = sum_{j=1}^{i} exp(-alpha*(i-j))*f(j) satisfies
%  the recurrence S_{i+1} = exp(-alpha)*S_i + f(i+1), so there is no
%  need to re-sum the entire history at every step.
Y_t_mrlz = zeros(n_seq,n_mode,n_rlz);
for l=1:n_rlz
    Y_t = zeros(n_seq,n_mode);
    W_t = W_t_mrlz(:,:,l);
    if(alpha <= 1) % tau >=1
        dWdt = zeros(n_seq,n_mode);
        dWdt(2:n_seq,:) = W_t(2:n_seq,:) - W_t(1:n_seq-1,:);
        Y_t(1,:) = W_t(1,:) - alpha * (W_t(1,:) - Y_true(1,:));

        f = dWdt + alpha * Y_true(1:n_seq,:);
        decay = exp(-alpha);

        S  = f(1,:);   % running sum: sum_{j=1}^{i} exp(-alpha*(i-j))*f(j)
        B  = f(1,:);   % start boundary: exp(-alpha*(i-1))*f(1)
        IC = Y_t(1,:); % IC decay: Y_t(1,:)*exp(-alpha*(i-1))

        for i=2:n_seq
            S  = decay * S + f(i,:);
            B  = decay * B;
            IC = decay * IC;
            Y_t(i,:) = IC + S - 0.5 * B - 0.5 * f(i,:);
        end
    else
        t_seq = (1:n_seq)';
        tau = 1/alpha;
        t_ker = (1:tau:n_seq)';
        n_ker = length(t_ker);
        W_t_ker = interp1(t_seq, W_t, t_ker, 'linear');
        dWdt_ker = zeros(n_ker,n_mode);
        dWdt_ker(2:n_ker,:) = (W_t_ker(2:n_ker,:) - W_t_ker(1:n_ker-1,:))/tau;
        Y_true_ker = interp1(t_seq, Y_true(1:n_seq,:), t_ker, 'linear');

        f_ker = dWdt_ker + alpha * Y_true_ker;
        decay = exp(-alpha);

        Y_t(1,:) = Y_true(1,:);

        S  = f_ker(1,:);
        B  = f_ker(1,:);
        IC = Y_t(1,:);
        M  = 1;

        for i=2:n_seq
            S  = decay * S;
            B  = decay * B;
            IC = decay * IC;

            while M < n_ker && t_ker(M+1) <= i
                M = M + 1;
                S = S + exp(-alpha * (i - t_ker(M))) * f_ker(M,:);
            end

            E_bnd = exp(-alpha * (i - t_ker(M))) * f_ker(M,:);
            integral = tau * (S - 0.5 * B - 0.5 * E_bnd);
            Y_t(i,:) = IC + integral;
        end
    end
    Y_t_mrlz(:,:,l) = Y_t;
end

end
