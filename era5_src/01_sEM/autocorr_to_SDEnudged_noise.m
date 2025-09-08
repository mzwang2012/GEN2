function [Y_t] = autocorr_to_SDEnudged_noise(autocorr,n_seq,Y_true,alpha)
%Given auto correlation, output colored noise

var_t = zeros(n_seq,1);
W_t = zeros(n_seq,1); % free-running Gaussian process
Y_t = zeros(n_seq,1); % nudged process
phi = zeros(n_seq,n_seq);

var_t(1) = autocorr(1);
W_t(1) = sqrt(var_t(1))*randn;


phi(2,2) = autocorr(2) / var_t(1);
var_t(2) = var_t(1) * (1 - phi(2,2)^2);
W_t(2) = phi(2,2)*W_t(1) + sqrt(var_t(2)) * randn;
for i=3:n_seq
    phi(i,i) = autocorr(i);
    for j=2:i-1
        phi(i,i) = phi(i,i) - phi(j,i-1)*autocorr(i-j+1);
    end
    phi(i,i) = phi(i,i) / var_t(i-1);
    for j=2:i-1
        phi(j,i) = phi(j,i-1) - phi(i,i) * phi(i-j+1,i-1);
    end
    var_t(i) = var_t(i-1) * (1 - phi(i,i)^2);
    for j=2:i
        W_t(i) = W_t(i) + phi(j,i) * W_t(i-j+1);
    end
    W_t(i) = W_t(i) + sqrt(var_t(i))*randn;
end


% nudging
if(alpha <= 1) % tau >=1
    t_seq = (1:n_seq)';
    dt = 1;
    dWdt = zeros(n_seq,1);
    dWdt(2:n_seq) = (W_t(2:n_seq) - W_t(1:n_seq-1))/dt;
    Y_t(1) = W_t(1) - alpha * (W_t(1) - Y_true(1));
    for i=2:n_seq
        % dependence on IC
        Y_t(i) = Y_t(1) * exp(-alpha*(t_seq(i)-t_seq(1)));

        % nudging
        t_tmp = t_seq(1:i);
        ker = exp(-alpha*(t_seq(i) - t_tmp)) .* (dWdt(1:i) + alpha * Y_true(1:i));
        Y_t(i) = Y_t(i) + trapz(t_tmp,ker);
    end
else
    t_seq = (1:n_seq)';
    tau = 1/alpha;
    dt = tau;
    t_ker = (1:tau:n_seq)';
    n_ker = length(t_ker);
    
    W_t_ker = interp1(t_seq,W_t,t_ker,'linear');
    dWdt_ker = zeros(n_ker,1);
    dWdt_ker(2:n_ker) = (W_t_ker(2:n_ker) - W_t_ker(1:n_ker-1))/tau;
%     dWdt = zeros(n_seq,1);
%     dWdt(2:n_seq) = (W_t(2:n_seq) - W_t(1:n_seq-1))/dt;
%     dWdt(1) = dWdt(2);
%     dWdt_ker = interp1(t_seq,dWdt,t_ker,'linear');
    Y_true_ker = interp1(t_seq,Y_true,t_ker,'linear');
    Y_t(1) = Y_true(1);
    for i=2:n_seq
        % dependence on IC
        Y_t(i) = Y_t(1) * exp(-alpha*(t_seq(i)-t_seq(1)));

        % nudging
        idx = find(t_ker <= t_seq(i));
        t_tmp = t_ker(idx);
        ker = exp(-alpha*(t_seq(i) - t_tmp)) .* (dWdt_ker(idx) + alpha * Y_true_ker(idx));
        Y_t(i) = Y_t(i) + trapz(t_tmp,ker);
    end
    
end

end
