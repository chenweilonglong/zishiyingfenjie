%%%%%%%%% DDACMD 相位保持能力完整验证套件 %%%%%%%%%
clc; clear; close all;

%% ========== 1. 信号生成 ==========
SampFreq = 300;
t = 0:1/SampFreq:1-1/SampFreq;
N = length(t);

% 定义各模态（可修改初始相位进行测试）
phi1 = 0;      % 趋势项相位
phi2 = 0;      % 20Hz相位
phi3 = 0;      % 25Hz相位
phi4 = 0;      % 30Hz相位

Sig1 = 4*t.^2;
Sig2 = 0.5*cos(40*pi*t + phi2);
Sig3 = 0.5*cos(50*pi*t + phi3);
Sig4 = 0.5*cos(60*pi*t + phi4);

IF2 = linspace(20,20,N);
IF3 = linspace(25,25,N);
IF4 = linspace(30,30,N);

Sig = Sig1 + Sig2 + Sig3 + Sig4;

% 添加噪声（可调节强度）
noise_std = 0.3;
noise = noise_std * randn(size(Sig));
% Sign = Sig + noise;
Sign = Sig;

fprintf('========== 信号参数 ==========\n');
fprintf('采样频率: %d Hz\n', SampFreq);
fprintf('信号长度: %d 点 (%.2f 秒)\n', N, N/SampFreq);
fprintf('噪声标准差: %.2f\n', noise_std);
fprintf('频率分辨率: %.2f Hz\n', SampFreq/N);

%% ========== 2. 建立基准相位 ==========
fprintf('\n========== 提取基准相位（黄金标准） ==========\n');

% 频率索引
f_single = (0:floor(N/2))*SampFreq/N;
[~, idx20] = min(abs(f_single - 20));
[~, idx25] = min(abs(f_single - 25));
[~, idx30] = min(abs(f_single - 30));

% 对纯净信号单独FFT
X_sig2 = fft(Sig2);
X_single_sig2 = X_sig2(1:floor(N/2)+1);
phase_sig2_true = angle(X_single_sig2);
mag_sig2_true = abs(X_single_sig2);

X_sig3 = fft(Sig3);
X_single_sig3 = X_sig3(1:floor(N/2)+1);
phase_sig3_true = angle(X_single_sig3);
mag_sig3_true = abs(X_single_sig3);

X_sig4 = fft(Sig4);
X_single_sig4 = X_sig4(1:floor(N/2)+1);
phase_sig4_true = angle(X_single_sig4);
mag_sig4_true = abs(X_single_sig4);

fprintf('20Hz 基准相位: %.4f rad (%.2f°)\n', ...
        phase_sig2_true(idx20), rad2deg(phase_sig2_true(idx20)));
fprintf('25Hz 基准相位: %.4f rad (%.2f°)\n', ...
        phase_sig3_true(idx25), rad2deg(phase_sig3_true(idx25)));
fprintf('30Hz 基准相位: %.4f rad (%.2f°)\n', ...
        phase_sig4_true(idx30), rad2deg(phase_sig4_true(idx30)));

%% ========== 3. DDACMD分解 ==========
fprintf('\n========== 运行DDACMD ==========\n');
tic
[iniIF, eIF, eIA, IMF] = DDACMD(Sign, SampFreq);
elapsed_time = toc;
fprintf('DDACMD耗时: %.2f 秒\n', elapsed_time);
fprintf('提取模态数: %d\n', size(IMF, 1));

%% ========== 4. 智能IMF匹配 ==========
fprintf('\n========== 自动匹配IMF与原始信号 ==========\n');
[imf_20hz, freq_20, idx_20] = match_imf_to_signal(IMF, SampFreq, 20);
[imf_25hz, freq_25, idx_25] = match_imf_to_signal(IMF, SampFreq, 25);
[imf_30hz, freq_30, idx_30] = match_imf_to_signal(IMF, SampFreq, 30);

%% ========== 5. FFT相位对比 ==========
fprintf('\n========== FFT全局相位对比 ==========\n');

% 对重构信号FFT
X_imf20 = fft(imf_20hz);
X_single_imf20 = X_imf20(1:floor(N/2)+1);
phase_imf20 = angle(X_single_imf20);

X_imf25 = fft(imf_25hz);
X_single_imf25 = X_imf25(1:floor(N/2)+1);
phase_imf25 = angle(X_single_imf25);

X_imf30 = fft(imf_30hz);
X_single_imf30 = X_imf30(1:floor(N/2)+1);
phase_imf30 = angle(X_single_imf30);

% 计算相位误差
phase_error_20 = angdiff(phase_imf20(idx20), phase_sig2_true(idx20));
phase_error_25 = angdiff(phase_imf25(idx25), phase_sig3_true(idx25));
phase_error_30 = angdiff(phase_imf30(idx30), phase_sig4_true(idx30));

fprintf('--------------------------------------------------------------------\n');
fprintf(' 频率  | 基准相位(°) | 重构相位(°) | 误差(°)  | 误差(rad)\n');
fprintf('--------------------------------------------------------------------\n');
fprintf(' 20 Hz |   %7.3f   |   %7.3f   |  %6.3f  |  %.6f\n', ...
    rad2deg(phase_sig2_true(idx20)), rad2deg(phase_imf20(idx20)), ...
    rad2deg(phase_error_20), phase_error_20);
fprintf(' 25 Hz |   %7.3f   |   %7.3f   |  %6.3f  |  %.6f\n', ...
    rad2deg(phase_sig3_true(idx25)), rad2deg(phase_imf25(idx25)), ...
    rad2deg(phase_error_25), phase_error_25);
fprintf(' 30 Hz |   %7.3f   |   %7.3f   |  %6.3f  |  %.6f\n', ...
    rad2deg(phase_sig4_true(idx30)), rad2deg(phase_imf30(idx30)), ...
    rad2deg(phase_error_30), phase_error_30);
fprintf('--------------------------------------------------------------------\n');

%% ========== 6. 时变相位分析（希尔伯特变换） ==========
fprintf('\n========== 希尔伯特变换 - 瞬时相位分析 ==========\n');

% 20Hz
[instant_error_20, stats_20] = analyze_instantaneous_phase(...
    Sig2, imf_20hz, t, SampFreq, '20Hz');

% 25Hz  
[instant_error_25, stats_25] = analyze_instantaneous_phase(...
    Sig3, imf_25hz, t, SampFreq, '25Hz');

% 30Hz
[instant_error_30, stats_30] = analyze_instantaneous_phase(...
    Sig4, imf_30hz, t, SampFreq, '30Hz');

%% ========== 7. 幅值加权相位误差 ==========
fprintf('\n========== 幅值加权相位误差 ==========\n');
threshold = 0.1;  % 只考虑幅值>10%最大值的频点

weighted_error_20 = compute_weighted_phase_error(...
    phase_sig2_true, phase_imf20, mag_sig2_true, abs(X_single_imf20), threshold);
weighted_error_25 = compute_weighted_phase_error(...
    phase_sig3_true, phase_imf25, mag_sig3_true, abs(X_single_imf25), threshold);
weighted_error_30 = compute_weighted_phase_error(...
    phase_sig4_true, phase_imf30, mag_sig4_true, abs(X_single_imf30), threshold);

fprintf('20Hz 加权相位误差: %.4f° (阈值=%.1f%%)\n', ...
        rad2deg(weighted_error_20), threshold*100);
fprintf('25Hz 加权相位误差: %.4f° (阈值=%.1f%%)\n', ...
        rad2deg(weighted_error_25), threshold*100);
fprintf('30Hz 加权相位误差: %.4f° (阈值=%.1f%%)\n', ...
        rad2deg(weighted_error_30), threshold*100);

%% ========== 8. 可视化 ==========
create_comprehensive_plots(t, f_single, ...
    Sig2, Sig3, Sig4, imf_20hz, imf_25hz, imf_30hz, ...
    phase_sig2_true, phase_sig3_true, phase_sig4_true, ...
    phase_imf20, phase_imf25, phase_imf30, ...
    instant_error_20, instant_error_25, instant_error_30, ...
    idx20, idx25, idx30);

%% ========== 9. 信噪比分析 ==========
fprintf('\n========== 信噪比分析 ==========\n');
snr_input_20 = 10*log10(sum(Sig2.^2) / sum(noise.^2));
snr_output_20 = 10*log10(sum(Sig2.^2) / sum((Sig2 - imf_20hz).^2));

snr_input_25 = 10*log10(sum(Sig3.^2) / sum(noise.^2));
snr_output_25 = 10*log10(sum(Sig3.^2) / sum((Sig3 - imf_25hz).^2));

snr_input_30 = 10*log10(sum(Sig4.^2) / sum(noise.^2));
snr_output_30 = 10*log10(sum(Sig4.^2) / sum((Sig4 - imf_30hz).^2));

fprintf('20Hz: 输入SNR = %.2f dB → 输出SNR = %.2f dB (增益 %.2f dB)\n', ...
        snr_input_20, snr_output_20, snr_output_20 - snr_input_20);
fprintf('25Hz: 输入SNR = %.2f dB → 输出SNR = %.2f dB (增益 %.2f dB)\n', ...
        snr_input_25, snr_output_25, snr_output_25 - snr_input_25);
fprintf('30Hz: 输入SNR = %.2f dB → 输出SNR = %.2f dB (增益 %.2f dB)\n', ...
        snr_input_30, snr_output_30, snr_output_30 - snr_input_30);

%% ========== 10. 生成报告摘要 ==========
fprintf('\n========== 验证结果摘要 ==========\n');
fprintf('算法: DDACMD\n');
fprintf('测试日期: %s\n', datestr(now));
fprintf('\n【相位准确性】\n');
fprintf('  FFT全局相位误差:\n');
fprintf('    20Hz: %.3f° ± %.3f° (瞬时)\n', ...
        rad2deg(phase_error_20), stats_20.std);
fprintf('    25Hz: %.3f° ± %.3f° (瞬时)\n', ...
        rad2deg(phase_error_25), stats_25.std);
fprintf('    30Hz: %.3f° ± %.3f° (瞬时)\n', ...
        rad2deg(phase_error_30), stats_30.std);

fprintf('\n【信号质量】\n');
fprintf('  重构信号SNR:\n');
fprintf('    20Hz: %.2f dB\n', snr_output_20);
fprintf('    25Hz: %.2f dB\n', snr_output_25);
fprintf('    30Hz: %.2f dB\n', snr_output_30);

fprintf('\n【结论】\n');
max_error = max([abs(phase_error_20), abs(phase_error_25), abs(phase_error_30)]);
if rad2deg(max_error) < 1
    fprintf('✅ 优秀：最大相位误差 < 1°\n');
elseif rad2deg(max_error) < 5
    fprintf('✅ 良好：最大相位误差 < 5°\n');
elseif rad2deg(max_error) < 10
    fprintf('⚠️  可接受：最大相位误差 < 10°\n');
else
    fprintf('❌ 需改进：最大相位误差 > 10°\n');
end

%% ========================================
%% 辅助函数定义
%% ========================================

function [matched_imf, matched_freq, imf_idx] = match_imf_to_signal(IMF, fs, target_freq)
    % 自动找到与target_freq最接近的IMF
    N = size(IMF, 2);
    num_imfs = size(IMF, 1);
    
    best_match_idx = -1;
    min_freq_diff = inf;
    matched_freq = 0;
    
    for i = 1:num_imfs
        X_imf = fft(IMF(i,:));
        [~, max_idx] = max(abs(X_imf(1:floor(N/2)+1)));
        main_freq = (max_idx-1) * fs / N;
        
        freq_diff = abs(main_freq - target_freq);
        if freq_diff < min_freq_diff
            min_freq_diff = freq_diff;
            best_match_idx = i;
            matched_freq = main_freq;
        end
    end
    
    matched_imf = IMF(best_match_idx, :);
    imf_idx = best_match_idx;
    fprintf('  目标%.1fHz → IMF(%d), 主频%.1fHz (差%.2fHz)\n', ...
            target_freq, best_match_idx, matched_freq, min_freq_diff);
end

function [instant_error, stats] = analyze_instantaneous_phase(...
    sig_true, sig_recon, t, fs, label)
    % 希尔伯特变换分析瞬时相位
    
    z_true = hilbert(sig_true);
    phase_true = unwrap(angle(z_true));
    
    z_recon = hilbert(sig_recon);
    phase_recon = unwrap(angle(z_recon));
    
    instant_error = angdiff(phase_recon, phase_true);
    
    % 统计量
    stats.mean = mean(instant_error);
    stats.std = std(instant_error);
    stats.max = max(abs(instant_error));
    stats.median = median(instant_error);
    
    fprintf('%s 瞬时相位:\n', label);
    fprintf('  均值: %.4f° ± %.4f°\n', ...
            rad2deg(stats.mean), rad2deg(stats.std));
    fprintf('  最大偏差: %.4f°\n', rad2deg(stats.max));
    fprintf('  中位数: %.4f°\n', rad2deg(stats.median));
end

function weighted_error = compute_weighted_phase_error(...
    phase_true, phase_recon, mag_true, mag_recon, threshold)
    % 计算幅值加权的相位误差
    
    max_mag = max(mag_true);
    valid_idx = (mag_true > threshold * max_mag) & ...
                (mag_recon > threshold * max_mag);
    
    if sum(valid_idx) == 0
        weighted_error = NaN;
        return;
    end
    
    phase_diff = angdiff(phase_recon(valid_idx), phase_true(valid_idx));
    weights = mag_true(valid_idx) .* mag_recon(valid_idx);
    weighted_error = sum(abs(phase_diff) .* weights) / sum(weights);
end

function create_comprehensive_plots(t, f_single, ...
    Sig2, Sig3, Sig4, imf_20, imf_25, imf_30, ...
    phase_true_20, phase_true_25, phase_true_30, ...
    phase_recon_20, phase_recon_25, phase_recon_30, ...
    instant_error_20, instant_error_25, instant_error_30, ...
    idx20, idx25, idx30)
    % 创建综合可视化图表
    
    % 图1: 相位谱对比
    figure('Name', 'Phase Spectrum Comparison', 'Position', [100 100 1400 500]);
    
    subplot(1,3,1);
    plot(f_single, rad2deg(phase_true_20), 'b-', 'LineWidth', 2);
    hold on;
    plot(f_single, rad2deg(phase_recon_20), 'r--', 'LineWidth', 1.5);
    plot(f_single(idx20), rad2deg(phase_true_20(idx20)), 'bo', ...
         'MarkerSize', 10, 'MarkerFaceColor', 'b');
    plot(f_single(idx20), rad2deg(phase_recon_20(idx20)), 'ro', ...
         'MarkerSize', 8);
    title('20Hz Phase Spectrum', 'FontSize', 14);
    xlabel('Frequency (Hz)');
    ylabel('Phase (°)');
    legend('Original', 'Reconstructed', 'Location', 'best');
    xlim([15 25]);
    grid on;
    
    subplot(1,3,2);
    plot(f_single, rad2deg(phase_true_25), 'b-', 'LineWidth', 2);
    hold on;
    plot(f_single, rad2deg(phase_recon_25), 'r--', 'LineWidth', 1.5);
    plot(f_single(idx25), rad2deg(phase_true_25(idx25)), 'bo', ...
         'MarkerSize', 10, 'MarkerFaceColor', 'b');
    plot(f_single(idx25), rad2deg(phase_recon_25(idx25)), 'ro', ...
         'MarkerSize', 8);
    title('25Hz Phase Spectrum', 'FontSize', 14);
    xlabel('Frequency (Hz)');
    legend('Original', 'Reconstructed', 'Location', 'best');
    xlim([20 30]);
    grid on;
    
    subplot(1,3,3);
    plot(f_single, rad2deg(phase_true_30), 'b-', 'LineWidth', 2);
    hold on;
    plot(f_single, rad2deg(phase_recon_30), 'r--', 'LineWidth', 1.5);
    plot(f_single(idx30), rad2deg(phase_true_30(idx30)), 'bo', ...
         'MarkerSize', 10, 'MarkerFaceColor', 'b');
    plot(f_single(idx30), rad2deg(phase_recon_30(idx30)), 'ro', ...
         'MarkerSize', 8);
    title('30Hz Phase Spectrum', 'FontSize', 14);
    xlabel('Frequency (Hz)');
    legend('Original', 'Reconstructed', 'Location', 'best');
    xlim([25 35]);
    grid on;
    
    % 图2: 瞬时相位误差
    figure('Name', 'Instantaneous Phase Error', 'Position', [100 100 1400 800]);
    
    subplot(3,1,1);
    plot(t, rad2deg(instant_error_20), 'k-', 'LineWidth', 1.5);
    ylabel('Error (°)');
    title('20Hz Instantaneous Phase Error', 'FontSize', 14);
    grid on;
    
    subplot(3,1,2);
    plot(t, rad2deg(instant_error_25), 'k-', 'LineWidth', 1.5);
    ylabel('Error (°)');
    title('25Hz Instantaneous Phase Error', 'FontSize', 14);
    grid on;
    
    subplot(3,1,3);
    plot(t, rad2deg(instant_error_30), 'k-', 'LineWidth', 1.5);
    ylabel('Error (°)');
    xlabel('Time (s)');
    title('30Hz Instantaneous Phase Error', 'FontSize', 14);
    grid on;
    
    % 图3: 信号重构对比
    figure('Name', 'Signal Reconstruction', 'Position', [100 100 1400 800]);
    
    subplot(3,1,1);
    plot(t, Sig2, 'b-', 'LineWidth', 1.5);
    hold on;
    plot(t, imf_20, 'r--', 'LineWidth', 1.5);
    ylabel('Amplitude');
    title('20Hz Signal Reconstruction', 'FontSize', 14);
    legend('Original', 'Reconstructed');
    grid on;
    
    subplot(3,1,2);
    plot(t, Sig3, 'b-', 'LineWidth', 1.5);
    hold on;
    plot(t, imf_25, 'r--', 'LineWidth', 1.5);
    ylabel('Amplitude');
    title('25Hz Signal Reconstruction', 'FontSize', 14);
    legend('Original', 'Reconstructed');
    grid on;
    
    subplot(3,1,3);
    plot(t, Sig4, 'b-', 'LineWidth', 1.5);
    hold on;
    plot(t, imf_30, 'r--', 'LineWidth', 1.5);
    ylabel('Amplitude');
    xlabel('Time (s)');
    title('30Hz Signal Reconstruction', 'FontSize', 14);
    legend('Original', 'Reconstructed');
    grid on;
end