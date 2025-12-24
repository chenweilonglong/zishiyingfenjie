%% ========================================================================
%  Modified ACMD Method for Ship-Radiated Noise Feature Extraction
%  Based on: Li et al. (2023) Entropy - Section 4 Applications
%  Method: NLmeans + ACMD + Spectral Kurtosis (SK)
%% ========================================================================

clc
clear
close all

%% ========================================================================
%  STEP 0: Data Loading and Preprocessing
%% ========================================================================
fprintf('========================================================\n');
fprintf('论文方法复现: NLmeans + ACMD + SK\n');
fprintf('========================================================\n\n');

% Load ship-radiated noise signal
[data, fs_orig] = audioread('D:\Desktop\DATA\DeepShip-main\Tug\49.wav');
data = data(:,1);
L_orig = length(data);
t_orig = (1:L_orig)/fs_orig;

% Plot original signal
figure('Name', 'Original Signal')
plot(t_orig, data);
title('原始船舶辐射噪声信号', 'FontSize', 14, 'FontWeight', 'bold');
xlabel('Time (s)', 'FontSize', 12, 'FontName', 'Times New Roman');
ylabel('Amplitude', 'FontSize', 12, 'FontName', 'Times New Roman');
set(gca, 'FontSize', 12, 'linewidth', 1);
grid on;

% User input for signal segment selection
disp('****************************************************')
data_st = fs_orig * input('请输入预分析数据起始点(单位为秒): ');
disp('****************************************************')
data_len = fs_orig * input('请输入预分析数据长度(单位为秒): ');
disp('****************************************************')

% Extract signal segment
dat = data(data_st+1 : data_st+data_len);
dat = dat - mean(dat);  % Remove DC component

% Resample to 5 kHz (consistent with paper)
fs = 5000;
dat1 = resample(dat, fs, fs_orig);
L = length(dat1);
t = (1:L)/fs;

% Add white Gaussian noise (SNR = -5 dB, as in paper)
fprintf('\n添加白噪声 (SNR = -5 dB)...\n');
dat1 = awgn(dat1, -5, 'measured');

% Plot noisy signal
figure('Name', 'Noisy Signal')
subplot(2,1,1)
plot(t, dat1);
title('加噪后的信号 (SNR = -5 dB)', 'FontSize', 13, 'FontWeight', 'bold');
xlabel('Time (s)', 'FontSize', 12, 'FontName', 'Times New Roman');
ylabel('Amplitude', 'FontSize', 12, 'FontName', 'Times New Roman');
set(gca, 'FontSize', 12, 'linewidth', 1);
grid on;

% Plot spectrum
f = linspace(0, 1, floor(L/2)) * fs/2;
fft_data = abs(fft(dat1))/L*2;
subplot(2,1,2)
plot(f, fft_data(1:floor(L/2)));
title('加噪信号频谱', 'FontSize', 13, 'FontWeight', 'bold');
xlabel('Frequency (Hz)', 'FontSize', 12, 'FontName', 'Times New Roman');
ylabel('Amplitude', 'FontSize', 12, 'FontName', 'Times New Roman');
set(gca, 'FontSize', 12, 'linewidth', 1);
xlim([0, 1000]);
grid on;

%% ========================================================================
%  STEP 1: NLmeans Denoising (Section 3.1 of paper)
%% ========================================================================
fprintf('\n========================================================\n');
fprintf('STEP 1: NLmeans 降噪处理\n');
fprintf('========================================================\n');

% NLmeans parameters (from paper)
PatchHW = 100;      % Patch half-width
P = 1000;           % Neighborhood search width
lambda = 0.001;     % Smoothing parameter (modified from 0.008)

fprintf('正在进行 NLmeans 降噪...\n');
fprintf('  - Patch Half-Width: %d\n', PatchHW);
fprintf('  - Search Width: %d\n', P);
fprintf('  - Lambda: %.4f\n', lambda);

[Sig, ~] = NLM_1dDarbon(dat1, lambda, P, PatchHW);

% Remove boundary effects
Sig = Sig(PatchHW+2 : end-PatchHW);
L_sig = length(Sig);
t_sig = (1:L_sig)/fs;
f_sig = linspace(0, 1, floor(L_sig/2)) * fs/2;

fprintf('降噪完成! 信号长度: %d 采样点\n', L_sig);

% Plot denoised signal
figure('Name', 'Denoised Signal')
subplot(2,1,1)
plot(t_sig, Sig);
title('NLmeans降噪后的信号', 'FontSize', 13, 'FontWeight', 'bold');
xlabel('Time (s)', 'FontSize', 12, 'FontName', 'Times New Roman');
ylabel('Amplitude', 'FontSize', 12, 'FontName', 'Times New Roman');
set(gca, 'FontSize', 12, 'linewidth', 1);
grid on;

% Plot denoised spectrum
fft_sig = abs(fft(Sig))/L_sig*2;
subplot(2,1,2)
plot(f_sig, fft_sig(1:floor(L_sig/2)));
title('降噪后信号频谱', 'FontSize', 13, 'FontWeight', 'bold');
xlabel('Frequency (Hz)', 'FontSize', 12, 'FontName', 'Times New Roman');
ylabel('Amplitude', 'FontSize', 12, 'FontName', 'Times New Roman');
set(gca, 'FontSize', 12, 'linewidth', 1);
xlim([0, 1000]);
grid on;

%% ========================================================================
%  STEP 2: ACMD Decomposition (Section 2.2 and 3.2 of paper)
%% ========================================================================
fprintf('\n========================================================\n');
fprintf('STEP 2: 自适应啁啾模态分解 (ACMD)\n');
fprintf('========================================================\n');

% ACMD parameters (from paper Equation 4-9)
k_max = 15;              % Maximum number of modes
alpha0 = 1e-6;           % Penalty factor (Equation 4)
beta = 1e-9;             % Smoothing factor for IF (Equation 9)
delta = 20;              % Ridge detection threshold
tol = 1e-8;              % Convergence tolerance
corr_threshold = 0.6;    % Correlation coefficient threshold (paper Section 3.2)

% Initialize
subbands = zeros(L_sig, k_max);
Sig_backup = Sig;        % Backup for correlation calculation
Sig_residual = Sig;      % Residual signal for decomposition
datre = zeros(L_sig, 1); % Reconstructed signal
num_decomposed = 0;

fprintf('ACMD 参数设置:\n');
fprintf('  - Alpha0: %.2e\n', alpha0);
fprintf('  - Beta: %.2e\n', beta);
fprintf('  - Delta: %d\n', delta);
fprintf('  - 相关系数阈值: %.2f\n\n', corr_threshold);

fprintf('开始迭代分解...\n');
tic;

for i = 1:k_max
    fprintf('  [模态 %d] ', i);
    
    % Time-frequency analysis using STFT (Equation 2.2, Section 2.2)
    [TFSpec, f_stft] = STFT(Sig_residual, fs, 1024, 100);
    
    % Ridge detection to get initial IF
    index1 = findridges(TFSpec, delta);
    
    if isempty(index1)
        fprintf('未检测到脊线，分解终止\n');
        break;
    end
    
    % Smooth the detected ridge to get initial IF (Equation before 6)
    iniIF1 = curvesmooth(f_stft(index1), beta);
    
    % ACMD decomposition (Equations 6-9)
    [~, ~, sest1] = ACMD(Sig_residual, fs, iniIF1, alpha0, beta, tol);
    sest1 = sest1';
    
    % Ensure length consistency
    if length(sest1) ~= L_sig
        sest1 = interp1(linspace(0,1,length(sest1)), sest1, ...
                        linspace(0,1,L_sig), 'linear', 'extrap');
    end
    
    % Store decomposed mode
    subbands(:, i) = sest1;
    Sig_residual = Sig_residual - sest1;  % Update residual (Equation 10)
    datre = datre + sest1;
    num_decomposed = i;
    
    % Check correlation coefficient (convergence criterion, Section 3.2)
    ac_matrix = corrcoef(Sig_backup, datre);
    ac = ac_matrix(1,2);
    
    fprintf('相关系数 = %.4f', ac);
    
    if ac >= corr_threshold
        fprintf(' [达到阈值，停止分解]\n');
        break;
    else
        fprintf('\n');
    end
end

elapsed_time = toc;
fprintf('\nACMD分解完成!\n');
fprintf('  - 分解出 %d 个模态\n', num_decomposed);
fprintf('  - 耗时: %.2f 秒\n', elapsed_time);

% Trim subbands matrix
if num_decomposed > 0
    subbands = subbands(:, 1:num_decomposed);
else
    error('ACMD未能分解出任何模态，请检查信号或参数设置。');
end

% Plot decomposed components
figure('Name', 'ACMD Decomposition Results')
for i = 1:min(9, num_decomposed)
    subplot(9, 1, i)
    plot(t_sig, subbands(:,i));
    ylabel(sprintf('Mode %d', i), 'FontSize', 10);
    set(gca, 'FontSize', 9);
    if i == 1
        title('ACMD分解结果 (前9个模态)', 'FontSize', 12, 'FontWeight', 'bold');
    end
    if i == min(9, num_decomposed)
        xlabel('Time (s)', 'FontSize', 10, 'FontName', 'Times New Roman');
    end
end

%% ========================================================================
%  STEP 3: Spectral Kurtosis (SK) Based Mode Selection (Section 3.3)
%% ========================================================================
fprintf('\n========================================================\n');
fprintf('STEP 3: 基于谱峭度(SK)的模态筛选\n');
fprintf('========================================================\n');

% Calculate SK for each mode (Equation 18 in paper)
% 使用包络峭度方法 - 最适合故障诊断和船舶噪声分析
fprintf('正在计算各模态的谱峭度值 (包络峭度法)...\n');
sk_values = zeros(num_decomposed, 1);

for i = 1:num_decomposed
    % 包络提取 (Hilbert变换)
    env_temp = abs(hilbert(subbands(:,i)));
    env_temp = env_temp - mean(env_temp);
    
    % 计算包络信号的峭度 (时域峭度)
    % 这个方法对冲击性特征最敏感，适合轴频/叶频检测
    sk_values(i) = kurtosis(env_temp);
    
    % 异常值保护
    if isnan(sk_values(i)) || isinf(sk_values(i))
        warning('模态 %d 的SK值异常，使用备用方法', i);
        % 备用: 直接使用信号峭度
        sk_values(i) = kurtosis(subbands(:,i));
    end
    
    fprintf('  模态 %d: SK = %.4f\n', i, sk_values(i));
end

% Find the mode with maximum SK (Section 3.3)
[max_sk, best_mode_index] = max(sk_values);
target_mode = subbands(:, best_mode_index);

fprintf('\n>>> 结论: 峭度最大的模态是 【模态 %d】\n', best_mode_index);
fprintf('>>> 峭度值: %.2f\n\n', max_sk);

% Plot SK bar chart (Figure 10 style in paper)
figure('Name', 'Spectral Kurtosis Selection')
bar(1:num_decomposed, sk_values, 0.6, 'FaceColor', [0.2 0.4 0.8]);
hold on;
plot(best_mode_index, max_sk, 'r*', 'MarkerSize', 15, 'LineWidth', 2);
hold off;
title('各ACMD模态的谱峭度值 (SK筛选)', 'FontSize', 14, 'FontWeight', 'bold');
xlabel('模态序号', 'FontSize', 12, 'FontName', 'Times New Roman');
ylabel('谱峭度 (Spectral Kurtosis)', 'FontSize', 12, 'FontName', 'Times New Roman');
legend('各模态SK值', sprintf('峭度最大模态 (Mode %d)', best_mode_index), ...
       'Location', 'best', 'FontSize', 11);
set(gca, 'FontSize', 12, 'linewidth', 1);
grid on;
xticks(1:num_decomposed);
% 确保y轴从0开始或自适应
ylim([min(0, min(sk_values)-0.5), max(sk_values)*1.1]);

%% ========================================================================
%  STEP 4: Envelope Spectrum Analysis of Selected Mode
%% ========================================================================
fprintf('========================================================\n');
fprintf('STEP 4: 最佳模态的包络谱分析\n');
fprintf('========================================================\n');

% Hilbert transform and envelope extraction
uh_target = abs(hilbert(target_mode));
uh_target = uh_target - mean(uh_target);

% Envelope spectrum (demodulation analysis)
env_spec_target = abs(fft(uh_target))/L_sig*2;

% Plot envelope spectrum (Main result - Figure 14/19 style)
figure('Name', 'Final Diagnosis Result')
plot(f_sig, env_spec_target(1:floor(L_sig/2)), 'LineWidth', 1.5, 'Color', [0.85 0.33 0.1]);
title(sprintf('【最终诊断结果】模态 %d 的包络谱 (SK=%.2f)', best_mode_index, max_sk), ...
      'FontSize', 15, 'FontWeight', 'bold');
xlabel('Frequency (Hz)', 'FontSize', 13, 'FontName', 'Times New Roman');
ylabel('Amplitude', 'FontSize', 13, 'FontName', 'Times New Roman');
xlim([0, 200]);
set(gca, 'FontSize', 12, 'linewidth', 1.5);
grid on;

% Find characteristic frequency
[pks, locs] = findpeaks(env_spec_target(1:floor(L_sig/2)), ...
                        'SortStr', 'descend', 'NPeaks', 5);
if ~isempty(locs)
    char_freq = f_sig(locs(1));
    fprintf('检测到的主要特征频率: %.2f Hz\n', char_freq);
    hold on;
    plot(f_sig(locs(1:min(5,length(locs)))), pks(1:min(5,length(pks))), ...
         'rv', 'MarkerSize', 10, 'LineWidth', 2);
    hold off;
end

%% ========================================================================
%  STEP 5: Comparison with EEMD (Section 4 of paper)
%% ========================================================================
fprintf('\n========================================================\n');
fprintf('STEP 5: 对比分析 - EEMD方法\n');
fprintf('========================================================\n');

% EEMD parameters (from paper)
Nstd = 0.2;
NE = 100;

fprintf('正在进行EEMD分解...\n');
fprintf('  - 噪声标准差: %.2f\n', Nstd);
fprintf('  - 集成次数: %d\n', NE);

tic;
allmode = eemd(Sig_backup, Nstd, NE);
allmode = allmode';
eemd_time = toc;

fprintf('EEMD分解完成! 耗时: %.2f 秒\n', eemd_time);
fprintf('分解出 %d 个IMF\n', size(allmode, 1));

% Plot EEMD envelope spectra (comparison - Figure 15/20 style)
figure('Name', 'EEMD Comparison')
num_imf_show = min(6, size(allmode, 1));

for i = 1:num_imf_show
    uh_eemd = abs(hilbert(allmode(i,:)));
    uh_eemd = uh_eemd - mean(uh_eemd);
    uh_spec_eemd = abs(fft(uh_eemd))/L_sig*2;
    
    subplot(num_imf_show, 1, i)
    plot(f_sig, uh_spec_eemd(1:floor(L_sig/2)));
    ylabel(sprintf('IMF %d', i), 'FontSize', 10);
    xlim([0, 200]);
    set(gca, 'FontSize', 10);
    
    if i == 1
        title('EEMD分解后各IMF的包络谱 (对比)', 'FontSize', 12, 'FontWeight', 'bold');
    end
    if i == num_imf_show
        xlabel('Frequency (Hz)', 'FontSize', 10, 'FontName', 'Times New Roman');
    end
end

%% ========================================================================
%  STEP 6: Fast Kurtogram Comparison (Section 4 of paper)
%% ========================================================================
fprintf('\n========================================================\n');
fprintf('STEP 6: 对比分析 - 快速谱峭度图\n');
fprintf('========================================================\n');

fprintf('正在计算快速谱峭度图...\n');
figure('Name', 'Fast Kurtogram Comparison')

% 确保使用正确的参数调用
try
    % 尝试标准调用
    c = Fast_Kurtogram2(dat1, 4, fs, 1, 1);
    title('原始加噪信号的快速谱峭度图 (对比)', 'FontSize', 13, 'FontWeight', 'bold');
    xlabel('Frequency (Hz)', 'FontSize', 12, 'FontName', 'Times New Roman');
    ylabel('Level', 'FontSize', 12, 'FontName', 'Times New Roman');
    xlim([0, 1000]);
catch ME
    % 如果失败，尝试简化调用
    warning('Fast_Kurtogram2调用失败: %s', ME.message);
    fprintf('尝试使用简化参数...\n');
    try
        Fast_Kurtogram2(dat1, 4, fs);
        title('原始加噪信号的快速谱峭度图 (对比)', 'FontSize', 13, 'FontWeight', 'bold');
        xlabel('Frequency (Hz)', 'FontSize', 12, 'FontName', 'Times New Roman');
        ylabel('Level', 'FontSize', 12, 'FontName', 'Times New Roman');
        xlim([0, 1000]);
    catch ME2
        warning('Fast Kurtogram计算失败，跳过该对比: %s', ME2.message);
        close(gcf);
    end
end

%% ========================================================================
%  Performance Summary
%% ========================================================================
fprintf('\n========================================================\n');
fprintf('性能对比总结\n');
fprintf('========================================================\n');
fprintf('方法              | 耗时(秒) | 分解模态数 | 是否提取特征\n');
fprintf('------------------+----------+------------+-------------\n');
fprintf('M-ACMD (本方法)   | %8.2f | %10d | 是 (自动)\n', elapsed_time, num_decomposed);
fprintf('EEMD (对比)       | %8.2f | %10d | 需人工判断\n', eemd_time, size(allmode,1));
fprintf('========================================================\n\n');

fprintf('*** 论文方法复现完成! ***\n');
fprintf('已生成所有关键结果图:\n');
fprintf('  1. 降噪前后对比\n');
fprintf('  2. ACMD分解结果\n');
fprintf('  3. SK筛选条形图\n');
fprintf('  4. 最终诊断结果(包络谱)\n');
fprintf('  5. EEMD对比分析\n');
fprintf('  6. Fast Kurtogram对比\n');
fprintf('========================================================\n');