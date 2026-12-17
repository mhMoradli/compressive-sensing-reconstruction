clc
clear
close

project_root = fileparts(fileparts(mfilename('fullpath')));
data_path = fullfile(project_root, 'data', 'ECGData.mat');
load(data_path);
N = 255; 
t = 100; 
ratios = [0.3, 0.5, 0.7]; 
energy_ratio_threshlod = 0.99;
trunc_erro_threshlod = 1e-5;
minimum_r = 1e-6;


x = ECGData.Data(1,1:N);
x = x - mean(x);
x = x / max(abs(x));
X = my_DCT(x,N);

figure;
subplot(2,1,1);
plot(x, 'LineWidth', 1);
axis([0 N+10 -0.4 1]);
title('Input ECG Signal (Time Domain)');
xlabel('Index');
ylabel('Amplitude');
grid on;
subplot(2,1,2);
stem(abs(X), 'Marker', 'none');
title('Input ECG Signal (DCT Domain)');
xlabel('Index');
ylabel('Magnitude');
grid on;

dct_coefficients = sort(abs(X), 'descend');
energy_ratio = cumsum(dct_coefficients.^2) / sum(dct_coefficients.^2);
sparse_index1 = find(energy_ratio >= energy_ratio_threshlod, 1);
fprintf('Sparsity Justification:\n');
fprintf('Method one: Energy compaction ratio:\n');
fprintf('\tTo capture %3.2f of the signal energy, we need %d out of %d coefficients.\n', energy_ratio_threshlod,sparse_index1, N);
fprintf('\tSparsity Ratio: %.2f%%\n', (sparse_index1/N)*100);
trunc_error = zeros(1,N);
[~, idx] = sort(abs(X), 'descend');
for m = 1:N
    X_trunc = zeros(size(X));
    X_trunc(idx(1:N-m)) = X(idx(1:N-m));
    x_hat = my_IDCT(X_trunc,N);
    trunc_error(m) = mean((x - x_hat).^2);
    if trunc_error(m) >= trunc_erro_threshlod
        sparse_index2 = N - m + 1; 
        break;
    end
end
fprintf('Method Two: Truncation error:\n');
fprintf('\tTo keep MSE below %d, we need %d out of %d coefficients.\n', trunc_erro_threshlod, sparse_index2, N);
fprintf('\tSparsity Ratio: %.2f%%\n', (sparse_index2/N)*100);




results_MSE = zeros(1, 3);
results_SNR = zeros(1, 3);

for run_idx = 1:length(ratios)

    ratio = ratios(run_idx);
    M = round(ratio * N); 
    Phi = (1/sqrt(M)) * (2 * (rand(M, N) > 0.5) - 1);

    y = (Phi * x')'; 

    Psi = zeros(N, N);
    for k = 1:N
        e_vec = zeros(1, N);
        e_vec(k) = 1; 
        Psi(:, k) = my_IDCT(e_vec, N)'; 
    end
    
    X_j_prime = Phi * Psi; 

    
    r = y';           
    j_set = [];       
    convergence_curve = [];
    
    
    for i = 1:t
 
        if length(j_set) >= M - 1
            break;
        end

 
        correlations = X_j_prime' * r;
        [~, j] = max(abs(correlations));
        
      
        if ismember(j, j_set)
            break;
        end
        j_set = [j_set, j];
        

        X_j = X_j_prime(:, j_set);
        gamma_i = (X_j' * X_j) \ (X_j' * y');
  
        r = y' - X_j * gamma_i;
        convergence_curve(i) = norm(r);
        
        if (norm(r) <= minimum_r)
            break;
        end

    end
    

    S_hat = zeros(N, 1);
    S_hat(j_set) = gamma_i;
    x_reconstructed = (Psi * S_hat)';
    

    mse_val = mean((x - x_reconstructed).^2);
    results_MSE(run_idx) = mse_val;
    snr_val = 10 * log10(sum(x.^2) / sum((x - x_reconstructed).^2));
    results_SNR(run_idx) = snr_val;
    
    fprintf('\nRatio %.1f (M=%d of %d): MSE = %e, SNR = %.2f dB\n', ratio, M, N, mse_val, snr_val);


    figure(2)
    subplot(length(ratios),1,run_idx);
    plot(x_reconstructed, 'r');
    title(['Reconstructed Signal (Ratio ' num2str(ratio) ')']);
    grid on;
    axis([0 N+10 -0.4 1]);
    xlabel('Index');
    ylabel('Amplitude');

    figure(3)
    subplot(length(ratios),1,run_idx);
    plot(convergence_curve, '-o');
    title(['Convergence behavior (Ratio: ' num2str(ratio) ')']);
    xlabel('Iteration'); ylabel('Residual Norm ||r||');
    grid on;

end

