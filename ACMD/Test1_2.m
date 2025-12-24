%%%%%%%%% Complete Replication with Bug Fixes %%%%%%%%%%%%%%
% Paper: A Novel Underwater Acoustic Target Identification Method
clc
clear
close all

%% ========== 初始参数设置 ==========
SampFreq = 1000;  % 采样频率
fs = SampFreq;    % 别名，保持兼容性
t = 0:1/SampFreq:1;
N = length(t);

fprintf('==========================================================\n');
fprintf('  Paper Section 2.3-3.3 Replication\n');
fprintf('  Sampling Frequency: %d Hz\n', SampFreq);
fprintf('  Signal Length: %d samples\n', N);
fprintf('==========================================================\n\n');

%% ========== 生成仿真信号 ==========
fprintf('========== Generating Simulation Signals ==========\n');

% Component 1: 400Hz carrier with 40Hz modulation
Sig1 = exp(-0.35*t).*cos(2*pi*(400*t + 1/(2*pi)*cos(2*pi*40*t)));
IF1 = 400 - 40*sin(2*40*pi*t);

% Component 2: 100Hz carrier with 15Hz modulation
Sig2 = exp(-0.5*t).*cos(2*pi*(100*t + 1/(2*pi)*cos(2*pi*15*t)));
IF2 = 100 - 15*sin(2*15*pi*t);

Sig_clean = Sig1 + Sig2;

% 添加噪声
SNR_dB = -5;
Sig_noisy = awgn(Sig_clean, SNR_dB, 'measured');
Sig = Sig_noisy;  % 当前处理信号

fprintf('Signal generated: 2 AM-FM components with -5dB SNR noise\n\n');

%% ========== Figure: 噪声信号波形 ==========
figure('Name', 'Noisy Signal Waveform')
set(gcf,'Position',[20 100 640 500],'Color','w'); 
plot(t, Sig, 'k', 'linewidth', 2);
xlabel('Time / S','FontSize',24,'FontName','Times New Roman');
ylabel('Amplitude','FontSize',24,'FontName','Times New Roman');
title('Noisy Signal (SNR=-5dB)','FontSize',20);
set(gca,'FontSize',24,'linewidth',2);
grid on;

%% ========== Figure: 噪声信号频谱 ==========
Spec = 2*abs(fft(Sig))/N;
Spec = Spec(1:floor(N/2));  % 修复：使用floor确保整数索引
Freqbin = linspace(0, SampFreq/2, length(Spec));

figure('Name', 'Noisy Signal Spectrum')
set(gcf,'Position',[20 100 640 500],'Color','w'); 
plot(Freqbin, Spec, 'k', 'linewidth', 2);
xlabel('Frequency / Hz','FontSize',24,'FontName','Times New Roman');
ylabel('Amplitude','FontSize',24,'FontName','Times New Roman');
title('Spectrum of Noisy Signal','FontSize',20);
set(gca,'FontSize',24,'linewidth',2);
axis([0 500 0 1.1*max(Spec)]);
grid on;

%% ========== ACMD vs STFT (噪声信号) ==========
fprintf('========== Analyzing Noisy Signal ==========\n');

% STFT
figure('Name', 'STFT of Noisy Signal')
set(gcf,'Position',[20 100 640 500],'Color','w');
[TFSpec, f_stft] = STFT(Sig', SampFreq, 512, 32);
imagesc(t, f_stft, abs(TFSpec)); 
axis([0 1 0 500]);
xlabel('Time / S','FontSize',12,'FontName','Times New Roman');
ylabel('Frequency / Hz','FontSize',12,'FontName','Times New Roman');
title('STFT of Noisy Signal','FontSize',14);
set(gca,'YDir','normal','FontSize',12);
set(gcf,'Color','w');
colormap('jet'); colorbar;

% ACMD参数设置
alpha0 = 1e-3;
beta = 1e-4;
tol = 1e-8;

% Component 1 extraction
fprintf('Extracting Component 1...\n');
[~, findex1] = max(Spec);
peakfre1 = Freqbin(findex1);
iniIF1 = peakfre1*ones(1, N);

[IFest1, IAest1, sest1] = ACMD(Sig, SampFreq, iniIF1, alpha0, beta, tol);

% Component 2 extraction
fprintf('Extracting Component 2...\n');
residue1 = Sig - sest1;
resSpec = 2*abs(fft(residue1))/N;
resSpec = resSpec(1:floor(N/2));
[~, findex2] = max(resSpec);
peakfre2 = Freqbin(findex2);
iniIF2 = peakfre2*ones(1, N);

[IFest2, IAest2, sest2] = ACMD(residue1, SampFreq, iniIF2, alpha0, beta, tol);

% Adaptive time-frequency spectrum
band = [0 SampFreq/2];
IFmulti = [IFest1; IFest2];
IAmulti = [IAest1; IAest2];
[ASpec, fbin] = TFspec(IFmulti, IAmulti, band);

figure('Name', 'ACMD Time-Frequency Spectrum')
set(gcf,'Position',[20 100 640 500],'Color','w');
imagesc(t, fbin, abs(ASpec)); 
axis([0 1 0 500]);
xlabel('Time / Sec','FontSize',24,'FontName','Times New Roman');
ylabel('Frequency / Hz','FontSize',24,'FontName','Times New Roman');
title('ACMD TF Spectrum (Noisy)','FontSize',20);
set(gca,'YDir','normal','FontSize',24);
colormap('jet'); colorbar;

fprintf('Noisy signal ACMD extraction completed.\n\n');

%% ========== Figure: 分解模态频谱 ==========
figure('Name', 'Spectrum of Decomposed Modes (Noisy)')
set(gcf,'Position',[20 100 800 500],'Color','w');

L = N;
f_axis = (0:floor(L/2)-1)*SampFreq/L;  % 修复：确保整数索引

fft_sest1 = abs(fft(sest1))/L*2;
fft_sest2 = abs(fft(sest2))/L*2;

hold on;
plot(f_axis, fft_sest2(1:floor(L/2)), 'b', 'LineWidth', 2, 'DisplayName', 'Mode 2: x_2(t)');
plot(f_axis, fft_sest1(1:floor(L/2)), 'r', 'LineWidth', 2, 'DisplayName', 'Mode 1: x_1(t)');
hold off;

xlabel('Freq/Hz','FontSize',16,'FontName','Times New Roman');
ylabel('Amplitude','FontSize',16,'FontName','Times New Roman');
title('Spectrum of Decomposed Modes (from Noisy Signal)','FontSize',14);
xlim([0 500]);
grid on;
legend('show','Location','northeast','FontSize',12);
set(gca,'FontSize',14);

%% ========== NLmeans去噪 ==========
fprintf('========== Section 3.1: NLmeans Denoising ==========\n');

lambda = 0.008;
P = 1000;
PatchHW = 100;

fprintf('NLmeans parameters: lambda=%.3f, P=%d, PatchHW=%d\n', lambda, P, PatchHW);

if exist('NLM_1dDarbon', 'file')
    Sig_denoised = NLM_1dDarbon(Sig, lambda, P, PatchHW);
    fprintf('NLmeans denoising completed.\n');
else
    fprintf('Warning: NLM_1dDarbon not found. Using wavelet denoising...\n');
    [C, L_wav] = wavedec(Sig, 5, 'db4');
    sigma = median(abs(C(floor(3*length(C)/4):end)))/0.6745;
    threshold = sigma*sqrt(2*log(N));
    C_thresh = wthresh(C, 's', threshold);
    Sig_denoised = waverec(C_thresh, L_wav, 'db4');
end

% 计算SNR改善
snr_before = 10*log10(sum(Sig_clean.^2)/sum((Sig_noisy - Sig_clean).^2));
snr_after = 10*log10(sum(Sig_clean.^2)/sum((Sig_denoised - Sig_clean).^2));
fprintf('SNR before: %.2f dB, after: %.2f dB, improvement: %.2f dB\n\n', ...
    snr_before, snr_after, snr_after - snr_before);

% 更新当前信号
Sig = Sig_denoised;

% Figure: 去噪信号波形
figure('Name', 'Denoised Signal')
set(gcf,'Position',[20 100 640 500],'Color','w'); 
plot(t, Sig, 'b', 'linewidth', 2);
xlabel('Time / S','FontSize',24,'FontName','Times New Roman');
ylabel('Amplitude','FontSize',24,'FontName','Times New Roman');
title('Denoised Signal','FontSize',20);
set(gca,'FontSize',24,'linewidth',2);
grid on;

% Figure: 去噪信号频谱
Spec = 2*abs(fft(Sig))/N;
Spec = Spec(1:floor(N/2));
Freqbin = linspace(0, SampFreq/2, length(Spec));

figure('Name', 'Denoised Signal Spectrum')
set(gcf,'Position',[20 100 640 500],'Color','w'); 
plot(Freqbin, Spec, 'b', 'linewidth', 2);
xlabel('Frequency / Hz','FontSize',24,'FontName','Times New Roman');
ylabel('Amplitude / AU','FontSize',24,'FontName','Times New Roman');
title('Spectrum of Denoised Signal','FontSize',20);
set(gca,'FontSize',24,'linewidth',2);
axis([0 500 0 1.1*max(Spec)]);
grid on;

%% ========== Section 3.2: 迭代ACMD分解 ==========
fprintf('========== Section 3.2: ACMD Decomposition ==========\n');

delta = 20;
k_max = 15;  % 最大模态数
subbands = zeros(N, k_max);
datre = zeros(N, 1);
Sig_iter = Sig;  % 用于迭代的信号副本
Sig_original = Sig;  % 保存原始去噪信号

fprintf('Starting iterative ACMD decomposition...\n');

for i = 1:k_max
    fprintf('  Extracting mode %d...', i);
    
    % STFT用于时频脊检测
    try
        [TFSpec_iter, f_iter] = STFT(Sig_iter', SampFreq, 512, 32);  % 修复：使用SampFreq
        
        % Time-frequency ridge detection
        if exist('findridges', 'file')
            index1 = findridges(TFSpec_iter, delta);
            iniIF1 = curvesmooth(f_iter(index1), beta);
        else
            % 如果没有findridges函数，使用简单的峰值检测
            TempSpec = 2*abs(fft(Sig_iter))/N;
            TempSpec = TempSpec(1:floor(N/2));
            [~, findex] = max(TempSpec);
            peakfre = Freqbin(findex);
            iniIF1 = peakfre*ones(1, N);
        end
        
        % ACMD分解
        [~, ~, sest_i] = ACMD(Sig_iter, SampFreq, iniIF1, alpha0, beta, tol);
        sest_i = sest_i';
        
        % 存储模态
        subbands(:, i) = sest_i;
        
        % 更新残差和重构信号
        Sig_iter = Sig_iter - sest_i';
        datre = datre + sest_i;
        
        % 计算相关系数
        ac = corr(Sig_original', datre);
        fprintf(' Correlation = %.4f\n', ac);
        
        % 停止条件
        if ac >= 0.6
            fprintf('Reached correlation threshold (0.6) at mode %d\n', i);
            k_max = i;
            subbands = subbands(:, 1:k_max);
            break;
        end
        
    catch ME
        fprintf(' Error: %s\n', ME.message);
        k_max = i - 1;
        subbands = subbands(:, 1:k_max);
        break;
    end
end

fprintf('Total modes extracted: %d\n\n', k_max);

%% ========== Figure: 所有模态的频谱叠加 ==========
figure('Name', 'All Modes Spectrum Overlay')
set(gcf,'Position',[20 100 900 500],'Color','w');

f_plot = linspace(0, 1, floor(N/2)) * SampFreq/2;  % 修复：确保与数据长度匹配

hold on;
for i = 1:min(8, k_max)
    fft_data = abs(fft(subbands(:, i)))/N*2;
    plot(f_plot, fft_data(1:floor(N/2)), 'LineWidth', 1.5, 'DisplayName', sprintf('Mode %d', i));
end
hold off;

xlabel('Freq/Hz','FontSize',14,'FontName','Times New Roman');
ylabel('Amplitude','FontSize',14,'FontName','Times New Roman');
title('Spectrum of All Extracted Modes','FontSize',16);
set(gca,'FontSize',12);
xlim([0, 500]);
legend('show','Location','northeast','FontSize',9);
grid on;

%% ========== Figure: 各模态频谱分别显示 ==========
figure('Name', 'Individual Mode Spectra')
set(gcf,'Position',[20 50 800 900],'Color','w');

num_plots = min(9, k_max);
for i = 1:num_plots
    fft_data = abs(fft(subbands(:, i)))/N*2;
    subplot(num_plots, 1, i);
    plot(f_plot, fft_data(1:floor(N/2)), 'k', 'LineWidth', 1);
    ylabel(sprintf('M%d', i),'FontSize',9);
    set(gca,'FontSize',9);
    xlim([0, 500]);
    grid on;
    if i == num_plots
        xlabel('Freq/Hz','FontSize',11,'FontName','Times New Roman');
    end
end
sgtitle('Individual Mode Spectra','FontSize',14);

%% ========== Section 3.3: 谱峭度计算 ==========
fprintf('========== Section 3.3: Spectral Kurtosis Calculation ==========\n');

SK_values = zeros(1, k_max);

for i = 1:k_max
    mode = subbands(:, i)';
    
    % 包络谱峭度
    analytic_signal = hilbert(mode);
    envelope = abs(analytic_signal);
    F_env = fft(envelope);
    F_env_mag = abs(F_env);
    
    moment2 = mean(F_env_mag.^2);
    moment4 = mean(F_env_mag.^4);
    SK_values(i) = moment4 / (moment2^2) - 2;
end

% Table 1: SK值
fprintf('\n========== Table 1: SK of each component ==========\n');
fprintf('%-8s|', 'Mode');
for i = 1:k_max
    fprintf('%8d', i);
end
fprintf('\n');
fprintf('%-8s|', 'SK');
for i = 1:k_max
    fprintf('%8.1f', SK_values(i));
end
fprintf('\n\n');

% 选择SK最大的两个模态
[~, sorted_idx] = sort(SK_values, 'descend');
selected_modes = sort(sorted_idx(1:min(2, k_max)));

fprintf('Selected modes based on highest SK:\n');
for i = 1:length(selected_modes)
    fprintf('  Mode %d: SK = %.1f\n', selected_modes(i), SK_values(selected_modes(i)));
end

%% ========== Figure: 选中模态的频谱 ==========
if length(selected_modes) >= 2
    figure('Name', 'Selected Modes Spectrum')
    set(gcf,'Position',[20 100 900 500],'Color','w');
    
    mode1 = subbands(:, selected_modes(1))';
    mode2 = subbands(:, selected_modes(2))';
    
    fft_mode1 = abs(fft(mode1))/N*2;
    fft_mode2 = abs(fft(mode2))/N*2;
    
    hold on;
    plot(f_plot, fft_mode1(1:floor(N/2)), 'b', 'LineWidth', 2.5, ...
        'DisplayName', sprintf('Selected Mode %d (SK=%.1f)', selected_modes(1), SK_values(selected_modes(1))));
    plot(f_plot, fft_mode2(1:floor(N/2)), 'r', 'LineWidth', 2.5, ...
        'DisplayName', sprintf('Selected Mode %d (SK=%.1f)', selected_modes(2), SK_values(selected_modes(2))));
    
    % 真实信号参考
    fft_sig1 = abs(fft(Sig1))/N*2;
    fft_sig2 = abs(fft(Sig2))/N*2;
    plot(f_plot, fft_sig1(1:floor(N/2)), 'b--', 'LineWidth', 1.5, 'DisplayName', 'True x_1(t)');
    plot(f_plot, fft_sig2(1:floor(N/2)), 'r--', 'LineWidth', 1.5, 'DisplayName', 'True x_2(t)');
    
    xlabel('Freq/Hz','FontSize',14,'FontName','Times New Roman');
    ylabel('Amplitude','FontSize',14,'FontName','Times New Roman');
    title('Selected Components (Blue: Mode 1, Red: Mode 2)','FontSize',16);
    xlim([0, 500]);
    legend('show','Location','northeast','FontSize',10);
    grid on;
    set(gca,'FontSize',12);
end

%% ========== 性能评估 ==========
fprintf('\n========== Performance Evaluation ==========\n');

if length(selected_modes) >= 2
    mode1 = subbands(:, selected_modes(1))';
    mode2 = subbands(:, selected_modes(2))';
    
    % 根据频率匹配到真实分量
    fft_m1 = abs(fft(mode1));
    fft_m2 = abs(fft(mode2));
    [~, peak1] = max(fft_m1(1:floor(N/2)));
    [~, peak2] = max(fft_m2(1:floor(N/2)));
    freq1 = f_plot(peak1);
    freq2 = f_plot(peak2);
    
    fprintf('Peak frequencies:\n');
    fprintf('  Mode %d: %.1f Hz\n', selected_modes(1), freq1);
    fprintf('  Mode %d: %.1f Hz\n', selected_modes(2), freq2);
    
    % 匹配
    if abs(freq1 - 400) < abs(freq1 - 100)
        mode_400 = mode1;
        mode_100 = mode2;
    else
        mode_400 = mode2;
        mode_100 = mode1;
    end
    
    % 计算重构质量
    snr_400 = 10*log10(sum(Sig1.^2)/sum((mode_400 - Sig1).^2));
    snr_100 = 10*log10(sum(Sig2.^2)/sum((mode_100 - Sig2).^2));
    corr_400 = abs(corr(mode_400', Sig1'));
    corr_100 = abs(corr(mode_100', Sig2'));
    
    fprintf('\nReconstruction Quality:\n');
    fprintf('  400Hz component: SNR = %.2f dB, Corr = %.4f\n', snr_400, corr_400);
    fprintf('  100Hz component: SNR = %.2f dB, Corr = %.4f\n', snr_100, corr_100);
end

fprintf('\n==========================================================\n');
fprintf('  Simulation Complete!\n');
fprintf('==========================================================\n');