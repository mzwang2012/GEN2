%% Test that lagcorr_to_SDEnudged_noise matches lagcorr_to_SDEnudged_noise_backup
%  for both alpha < 1 and alpha > 1.
clear; close all;

n_mode = 4;
maxlag = 3;
n_seq  = 500;
n_rlz  = 1;

%% Build synthetic inputs with a guaranteed-PD noise covariance
rng(0);
A  = randn(n_mode);
C0 = A'*A / n_mode + 2*eye(n_mode);
C0 = (C0 + C0') / 2;

C = cell(maxlag+1, 1);
C{1} = C0;
for k = 1:maxlag
    C{k+1} = 0.05 * randn(n_mode);
end

Y_true = randn(n_seq, n_mode);

%% ---- Test 1: alpha < 1 (tau >= 1) ----
fprintf('====== Test 1: alpha = 0.25 (alpha < 1) ======\n');
alpha = 0.25;

rng(42);
Y_new = lagcorr_to_SDEnudged_noise(C, n_seq, n_rlz, Y_true, alpha);

rng(42);
Y_old = lagcorr_to_SDEnudged_noise_backup(C, n_seq, n_rlz, Y_true, alpha);

abs_err = max(abs(Y_new(:) - Y_old(:)));
rel_err = abs_err / max(abs(Y_old(:)));
fprintf('  Max absolute error : %.4e\n', abs_err);
fprintf('  Max relative error : %.4e\n', rel_err);
if rel_err < 1e-10
    fprintf('  PASS\n\n');
else
    fprintf('  FAIL — relative error exceeds 1e-10\n\n');
end

%% ---- Test 2: alpha > 1 (tau < 1) ----
fprintf('====== Test 2: alpha = 2.5  (alpha > 1) ======\n');
alpha = 2.5;

rng(42);
Y_new = lagcorr_to_SDEnudged_noise(C, n_seq, n_rlz, Y_true, alpha);

rng(42);
Y_old = lagcorr_to_SDEnudged_noise_backup(C, n_seq, n_rlz, Y_true, alpha);

abs_err = max(abs(Y_new(:) - Y_old(:)));
rel_err = abs_err / max(abs(Y_old(:)));
fprintf('  Max absolute error : %.4e\n', abs_err);
fprintf('  Max relative error : %.4e\n', rel_err);
if rel_err < 1e-10
    fprintf('  PASS\n\n');
else
    fprintf('  FAIL — relative error exceeds 1e-10\n\n');
end

%% ---- Timing comparison on a larger problem ----
fprintf('====== Timing comparison (n_seq = 3000) ======\n');
n_seq_large = 3000;
Y_true_large = randn(n_seq_large, n_mode);
alpha = 0.25;

rng(42);
tic;
lagcorr_to_SDEnudged_noise_backup(C, n_seq_large, n_rlz, Y_true_large, alpha);
t_old = toc;

rng(42);
tic;
lagcorr_to_SDEnudged_noise(C, n_seq_large, n_rlz, Y_true_large, alpha);
t_new = toc;

fprintf('  Backup  : %.3f s\n', t_old);
fprintf('  Optimized: %.3f s\n', t_new);
fprintf('  Speedup  : %.1fx\n', t_old / t_new);
