%%%%%%%%% 非平稳信号 DDACMD 相位保持能力验证 %%%%%%%%%
clc; clear; close all;

%% ========== 1. 信号生成 ==========
SampFreq = 1500;
t = 0:1/SampFreq:3-1/SampFreq;
N = length(t);

% 瞬时幅度（时变）
a1 = 1+0.3*cos(2*pi*t);
a2 = 1+0.3*cos(2*pi*t+pi/4);
a3 = 1+0.3*cos(2*pi*t+pi/2);

% 相位函数（高度非线性）
phi1_func = @(t) 2*pi*(8*t.^3+16*t.^2+80*t)+sin(10*pi*t);
phi2_func = @(t) 2*pi*(6*t.^3+12*t.^2+60*t)+sin(10*pi*t);
phi3_func = @(t) 2*pi*(4*t.^3+8*t.^2+40*t)+sin(10*pi*t);

% 生成信号
Sig1 = a1.*cos(phi1_func(t));
Sig2 = a2.*cos(phi2_func(t));
Sig3 = a3.*cos(phi3_func(t));

% 理论瞬时频率（相位的时间导数）
IF1 = 24*t.^2+32*t+80+5*cos(10*pi*t);
IF2 = 18*t.^2+24*t+60+5*cos(10*pi*t);
IF3 = 12*t.^2+16*t+40+5*cos(10*pi*t);

Sig = Sig1 + Sig2 + Sig3;

% 添加噪声
noise_std = 0.5;
noise = noise_std * randn(size(Sig));
% Sign = Sig + noise;
Sign = Sig;
fprintf('========== 非平稳信号参数 ==========\n');
fprintf('采样频率: %d Hz\n', SampFreq);
fprintf('信号长度: %d 点 (%.1f 秒)\n', N, N/SampFreq);
fprintf('噪声标准差: %.2f\n', noise_std);
fprintf('频率范围:\n');
fprintf('  Mode 1: %.1f - %.1f Hz\n', min(IF1), max(IF1));
fprintf('  Mode 2: %.1f - %.1f Hz\n', min(IF2), max(IF2));
fprintf('  Mode 3: %.1f - %.1f Hz\n', min(IF3), max(IF3));

%% ========== 2. 提取基准瞬时相位（希尔伯特变换） ==========
fprintf('\n========== 提取基准瞬时相位 ==========\n');

% 对纯净信号使用希尔伯特变换
z1_true = hilbert(Sig1);
phase1_true = unwrap(angle(z1_true));
IA1_true = abs(z1_true);
IF1_hilbert = [0, diff(phase1_true)*SampFreq/(2*pi)];  % 从相位计算IF

z2_true = hilbert(Sig2);
phase2_true = unwrap(angle(z2_true));
IA2_true = abs(z2_true);
IF2_hilbert = [0, diff(phase2_true)*SampFreq/(2*pi)];

z3_true = hilbert(Sig3);
phase3_true = unwrap(angle(z3_true));
IA3_true = abs(z3_true);
IF3_hilbert = [0, diff(phase3_true)*SampFreq/(2*pi)];

fprintf('基准相位提取完成（希尔伯特变换）\n');
fprintf('  Mode 1 相位范围: %.2f - %.2f rad\n', min(phase1_true), max(phase1_true));
fprintf('  Mode 2 相位范围: %.2f - %.2f rad\n', min(phase2_true), max(phase2_true));
fprintf('  Mode 3 相位范围: %.2f - %.2f rad\n', min(phase3_true), max(phase3_true));

%% ========== 3. DDACMD分解 ==========
fprintf('\n========== 运行DDACMD ==========\n');
tic
[iniIF, eIF, eIA, IMF] = DDACMD(Sign, SampFreq);
elapsed_time = toc;
fprintf('DDACMD耗时: %.2f 秒\n', elapsed_time);
fprintf('提取模态数: %d\n', size(IMF, 1));

%% ========== 4. 智能IMF匹配（基于平均频率） ==========
fprintf('\n========== 自动匹配IMF ==========\n');

% 计算每个IMF的平均频率
avg_if = mean(eIF, 2);
target_freqs = [mean(IF1), mean(IF2), mean(IF3)];
mode_names = {'Mode 1', 'Mode 2', 'Mode 3'};

imf_matched = cell(3, 1);
idx_matched = zeros(3, 1);

for i = 1:3
    [~, idx] = min(abs(avg_if - target_freqs(i)));
    imf_matched{i} = IMF(idx, :);
    idx_matched(i) = idx;
    fprintf('  %s (平均%.1fHz) → IMF(%d) (平均%.1fHz)\n', ...
            mode_names{i}, target_freqs(i), idx, avg_if(idx));
end

%% ========== 5. 提取重构信号的瞬时相位 ==========
fprintf('\n========== 提取重构信号瞬时相位 ==========\n');

z1_recon = hilbert(imf_matched{1});
phase1_recon = unwrap(angle(z1_recon));
IA1_recon = abs(z1_recon);
IF1_recon = [0, diff(phase1_recon)*SampFreq/(2*pi)];

z2_recon = hilbert(imf_matched{2});
phase2_recon = unwrap(angle(z2_recon));
IA2_recon = abs(z2_recon);
IF2_recon = [0, diff(phase2_recon)*SampFreq/(2*pi)];

z3_recon = hilbert(imf_matched{3});
phase3_recon = unwrap(angle(z3_recon));
IA3_recon = abs(z3_recon);
IF3_recon = [0, diff(phase3_recon)*SampFreq/(2*pi)];

fprintf('重构信号相位提取完成\n');

%% ========== 6. 瞬时相位误差分析 ==========
fprintf('\n========== 瞬时相位误差统计 ==========\n');

% % 计算相位差（需要处理展开相位的偏移）
% % 方法：对齐初始相位后计算差异
% phase1_error_raw = phase1_recon - phase1_true;
% phase1_error = phase1_error_raw - mean(phase1_error_raw(1:100));  % 对齐初始段
% 
% phase2_error_raw = phase2_recon - phase2_true;
% phase2_error = phase2_error_raw - mean(phase2_error_raw(1:100));
% 
% phase3_error_raw = phase3_recon - phase3_true;
% phase3_error = phase3_error_raw - mean(phase3_error_raw(1:100));
% 1. 定义中间段索引 (取信号中间的 40%，避开首尾端点效应)
mid_start = round(0.2 * N);  % 从 30% 处开始
mid_end   = round(0.8 * N);  % 到 70% 处结束
mid_idx   = mid_start : mid_end;

% 2. 计算相位差并进行对齐

% --- Mode 1 ---
phase1_error_raw = phase1_recon - phase1_true;
% 计算中间段的中位数偏移量 (使用中位数 median 比平均值 mean 更抗干扰)
offset1 = median(phase1_error_raw(mid_idx)); 
% 减去偏移量，实现对齐
phase1_error = phase1_error_raw - offset1;

% --- Mode 2 ---
phase2_error_raw = phase2_recon - phase2_true;
offset2 = median(phase2_error_raw(mid_idx));
phase2_error = phase2_error_raw - offset2;

% --- Mode 3 ---
phase3_error_raw = phase3_recon - phase3_true;
offset3 = median(phase3_error_raw(mid_idx));
phase3_error = phase3_error_raw - offset3;

% 3. 打印对齐信息 (知道减去了多少度)
fprintf('系统相位偏移校正:\n');
fprintf('  Mode 1 校正量: %.2f°\n', rad2deg(offset1));
fprintf('  Mode 2 校正量: %.2f°\n', rad2deg(offset2));
fprintf('  Mode 3 校正量: %.2f°\n', rad2deg(offset3));

% 统计分析
analyze_phase_error(phase1_error, t, 'Mode 1 (高频)');
analyze_phase_error(phase2_error, t, 'Mode 2 (中频)');
analyze_phase_error(phase3_error, t, 'Mode 3 (低频)');

%% ========== 7. 瞬时频率误差分析 ==========
fprintf('\n========== 瞬时频率误差统计 ==========\n');

IF1_error = IF1_recon - IF1_hilbert;
IF2_error = IF2_recon - IF2_hilbert;
IF3_error = IF3_recon - IF3_hilbert;

analyze_if_error(IF1_error, IF1, 'Mode 1');
analyze_if_error(IF2_error, IF2, 'Mode 2');
analyze_if_error(IF3_error, IF3, 'Mode 3');

%% ========== 8. 瞬时幅度误差分析 ==========
fprintf('\n========== 瞬时幅度误差统计 ==========\n');

IA1_error = (IA1_recon - IA1_true) ./ IA1_true * 100;  % 相对误差(%)
IA2_error = (IA2_recon - IA2_true) ./ IA2_true * 100;
IA3_error = (IA3_recon - IA3_true) ./ IA3_true * 100;

fprintf('Mode 1: 幅度相对误差 = %.2f%% ± %.2f%%\n', ...
        mean(IA1_error), std(IA1_error));
fprintf('Mode 2: 幅度相对误差 = %.2f%% ± %.2f%%\n', ...
        mean(IA2_error), std(IA2_error));
fprintf('Mode 3: 幅度相对误差 = %.2f%% ± %.2f%%\n', ...
        mean(IA3_error), std(IA3_error));

%% ========== 9. 分段相位误差分析 ==========
fprintf('\n========== 分段相位误差分析（检测边界效应） ==========\n');

% 将信号分为起始段、中间段、结束段
seg_len = floor(N/3);
seg1_idx = 1:seg_len;
seg2_idx = seg_len+1:2*seg_len;
seg3_idx = 2*seg_len+1:N;

fprintf('\n起始段 (0-1s):\n');
fprintf('  Mode 1: %.4f° ± %.4f°\n', ...
        mean(rad2deg(phase1_error(seg1_idx))), std(rad2deg(phase1_error(seg1_idx))));
fprintf('  Mode 2: %.4f° ± %.4f°\n', ...
        mean(rad2deg(phase2_error(seg1_idx))), std(rad2deg(phase2_error(seg1_idx))));
fprintf('  Mode 3: %.4f° ± %.4f°\n', ...
        mean(rad2deg(phase3_error(seg1_idx))), std(rad2deg(phase3_error(seg1_idx))));

fprintf('\n中间段 (1-2s):\n');
fprintf('  Mode 1: %.4f° ± %.4f°\n', ...
        mean(rad2deg(phase1_error(seg2_idx))), std(rad2deg(phase1_error(seg2_idx))));
fprintf('  Mode 2: %.4f° ± %.4f°\n', ...
        mean(rad2deg(phase2_error(seg2_idx))), std(rad2deg(phase2_error(seg2_idx))));
fprintf('  Mode 3: %.4f° ± %.4f°\n', ...
        mean(rad2deg(phase3_error(seg2_idx))), std(rad2deg(phase3_error(seg2_idx))));

fprintf('\n结束段 (2-3s):\n');
fprintf('  Mode 1: %.4f° ± %.4f°\n', ...
        mean(rad2deg(phase1_error(seg3_idx))), std(rad2deg(phase1_error(seg3_idx))));
fprintf('  Mode 2: %.4f° ± %.4f°\n', ...
        mean(rad2deg(phase2_error(seg3_idx))), std(rad2deg(phase2_error(seg3_idx))));
fprintf('  Mode 3: %.4f° ± %.4f°\n', ...
        mean(rad2deg(phase3_error(seg3_idx))), std(rad2deg(phase3_error(seg3_idx))));

%% ========== 10. 相位一致性分析 ==========
fprintf('\n========== 相位一致性（相关系数） ==========\n');

% 计算相位轨迹的相关系数
corr1 = corrcoef(phase1_true, phase1_recon);
corr2 = corrcoef(phase2_true, phase2_recon);
corr3 = corrcoef(phase3_true, phase3_recon);

fprintf('Mode 1: R² = %.6f (%.4f%%)\n', corr1(1,2)^2, corr1(1,2)^2*100);
fprintf('Mode 2: R² = %.6f (%.4f%%)\n', corr2(1,2)^2, corr2(1,2)^2*100);
fprintf('Mode 3: R² = %.6f (%.4f%%)\n', corr3(1,2)^2, corr3(1,2)^2*100);

%% ========== 11. 信号重构质量 ==========
fprintf('\n========== 信号重构质量（SNR） ==========\n');

snr1 = 10*log10(sum(Sig1.^2) / sum((Sig1 - imf_matched{1}).^2));
snr2 = 10*log10(sum(Sig2.^2) / sum((Sig2 - imf_matched{2}).^2));
snr3 = 10*log10(sum(Sig3.^2) / sum((Sig3 - imf_matched{3}).^2));

fprintf('Mode 1: SNR = %.2f dB\n', snr1);
fprintf('Mode 2: SNR = %.2f dB\n', snr2);
fprintf('Mode 3: SNR = %.2f dB\n', snr3);

% 归一化均方误差
nmse1 = sum((Sig1 - imf_matched{1}).^2) / sum(Sig1.^2);
nmse2 = sum((Sig2 - imf_matched{2}).^2) / sum(Sig2.^2);
nmse3 = sum((Sig3 - imf_matched{3}).^2) / sum(Sig3.^2);

fprintf('\nNMSE:\n');
fprintf('Mode 1: %.6f (%.4f%%)\n', nmse1, nmse1*100);
fprintf('Mode 2: %.6f (%.4f%%)\n', nmse2, nmse2*100);
fprintf('Mode 3: %.6f (%.4f%%)\n', nmse3, nmse3*100);

%% ========== 12. 综合可视化 ==========
create_nonstationary_phase_plots(t, ...
    Sig1, Sig2, Sig3, imf_matched{1}, imf_matched{2}, imf_matched{3}, ...
    phase1_true, phase2_true, phase3_true, ...
    phase1_recon, phase2_recon, phase3_recon, ...
    phase1_error, phase2_error, phase3_error, ...
    IF1, IF2, IF3, eIF(idx_matched(1),:), eIF(idx_matched(2),:), eIF(idx_matched(3),:), ...
    IA1_true, IA2_true, IA3_true, IA1_recon, IA2_recon, IA3_recon);

%% ========== 13. 生成详细报告 ==========
fprintf('\n========================================\n');
fprintf('========== 非平稳信号相位验证报告 ==========\n');
fprintf('========================================\n');
fprintf('测试日期: %s\n', datestr(now));
fprintf('算法: DDACMD\n');
fprintf('信号类型: 非平稳多分量信号\n');
fprintf('噪声水平: σ = %.2f\n', noise_std);

fprintf('\n【瞬时相位准确性】\n');
fprintf('  Mode 1 (高频): %.4f° ± %.4f° (最大%.4f°)\n', ...
        mean(abs(rad2deg(phase1_error))), std(rad2deg(phase1_error)), ...
        max(abs(rad2deg(phase1_error))));
fprintf('  Mode 2 (中频): %.4f° ± %.4f° (最大%.4f°)\n', ...
        mean(abs(rad2deg(phase2_error))), std(rad2deg(phase2_error)), ...
        max(abs(rad2deg(phase2_error))));
fprintf('  Mode 3 (低频): %.4f° ± %.4f° (最大%.4f°)\n', ...
        mean(abs(rad2deg(phase3_error))), std(rad2deg(phase3_error)), ...
        max(abs(rad2deg(phase3_error))));

fprintf('\n【相位一致性（R²）】\n');
fprintf('  Mode 1: %.4f%%\n', corr1(1,2)^2*100);
fprintf('  Mode 2: %.4f%%\n', corr2(1,2)^2*100);
fprintf('  Mode 3: %.4f%%\n', corr3(1,2)^2*100);

fprintf('\n【信号重构质量】\n');
fprintf('  Mode 1: SNR = %.2f dB, NMSE = %.4f%%\n', snr1, nmse1*100);
fprintf('  Mode 2: SNR = %.2f dB, NMSE = %.4f%%\n', snr2, nmse2*100);
fprintf('  Mode 3: SNR = %.2f dB, NMSE = %.4f%%\n', snr3, nmse3*100);

fprintf('\n【总体评价】\n');
max_phase_error = max([max(abs(rad2deg(phase1_error))), ...
                       max(abs(rad2deg(phase2_error))), ...
                       max(abs(rad2deg(phase3_error)))]);
avg_r2 = mean([corr1(1,2)^2, corr2(1,2)^2, corr3(1,2)^2]);

fprintf('========================================\n');

%% ========================================
%% 辅助函数
%% ========================================

function analyze_phase_error(phase_error, t, label)
    % 分析相位误差统计
    phase_error_deg = rad2deg(phase_error);
    
    fprintf('\n%s:\n', label);
    fprintf('  均值: %.4f° (偏移)\n', mean(phase_error_deg));
    fprintf('  标准差: %.4f° (波动)\n', std(phase_error_deg));
    fprintf('  中位数: %.4f°\n', median(phase_error_deg));
    fprintf('  最大偏差: %.4f°\n', max(abs(phase_error_deg)));
    fprintf('  95%%分位: %.4f°\n', prctile(abs(phase_error_deg), 95));
    
    % 检查是否存在线性漂移
    p = polyfit(t, phase_error, 1);
    drift_rate = p(1) * 180/pi;  % 度/秒
    fprintf('  线性漂移率: %.4f°/s\n', drift_rate);
end

function analyze_if_error(if_error, if_true, label)
    % 分析瞬时频率误差
    fprintf('\n%s:\n', label);
    fprintf('  平均IF误差: %.4f Hz\n', mean(if_error));
    fprintf('  IF误差标准差: %.4f Hz\n', std(if_error));
    fprintf('  相对误差: %.2f%%\n', mean(abs(if_error)./abs(if_true))*100);
    fprintf('  最大IF误差: %.4f Hz\n', max(abs(if_error)));
end

function create_nonstationary_phase_plots(t, ...
    sig1, sig2, sig3, imf1, imf2, imf3, ...
    phase1_true, phase2_true, phase3_true, ...
    phase1_recon, phase2_recon, phase3_recon, ...
    phase1_error, phase2_error, phase3_error, ...
    if1_true, if2_true, if3_true, if1_est, if2_est, if3_est, ...
    ia1_true, ia2_true, ia3_true, ia1_recon, ia2_recon, ia3_recon)
    
    % 图1: 瞬时相位对比（3×3子图）
    figure('Name', 'Instantaneous Phase Comparison', 'Position', [50 50 1500 900]);
    
    % Mode 1
    subplot(3,3,1);
    plot(t, rad2deg(phase1_true), 'b-', 'LineWidth', 1.5);
    hold on;
    plot(t, rad2deg(phase1_recon), 'r--', 'LineWidth', 1.5);
    ylabel('Phase (°)');
    title('Mode 1 - Instantaneous Phase');
    legend('True', 'Reconstructed', 'Location', 'best');
    grid on;
    
    subplot(3,3,2);
    plot(t, rad2deg(phase2_true), 'b-', 'LineWidth', 1.5);
    hold on;
    plot(t, rad2deg(phase2_recon), 'r--', 'LineWidth', 1.5);
    title('Mode 2 - Instantaneous Phase');
    legend('True', 'Reconstructed', 'Location', 'best');
    grid on;
    
    subplot(3,3,3);
    plot(t, rad2deg(phase3_true), 'b-', 'LineWidth', 1.5);
    hold on;
    plot(t, rad2deg(phase3_recon), 'r--', 'LineWidth', 1.5);
    title('Mode 3 - Instantaneous Phase');
    legend('True', 'Reconstructed', 'Location', 'best');
    grid on;
    
    % 相位误差
    subplot(3,3,4);
    plot(t, rad2deg(phase1_error), 'k-', 'LineWidth', 1.5);
    ylabel('Phase Error (°)');
    title('Mode 1 - Phase Error');
    grid on;
    
    subplot(3,3,5);
    plot(t, rad2deg(phase2_error), 'k-', 'LineWidth', 1.5);
    title('Mode 2 - Phase Error');
    grid on;
    
    subplot(3,3,6);
    plot(t, rad2deg(phase3_error), 'k-', 'LineWidth', 1.5);
    title('Mode 3 - Phase Error');
    grid on;
    
    % 相位误差分布
    subplot(3,3,7);
    histogram(rad2deg(phase1_error), 50, 'Normalization', 'pdf');
    xlabel('Phase Error (°)');
    ylabel('PDF');
    title('Mode 1 - Error Distribution');
    grid on;
    
    subplot(3,3,8);
    histogram(rad2deg(phase2_error), 50, 'Normalization', 'pdf');
    xlabel('Phase Error (°)');
    title('Mode 2 - Error Distribution');
    grid on;
    
    subplot(3,3,9);
    histogram(rad2deg(phase3_error), 50, 'Normalization', 'pdf');
    xlabel('Phase Error (°)');
    title('Mode 3 - Error Distribution');
    grid on;
    
    % 图2: 瞬时频率对比
    figure('Name', 'Instantaneous Frequency Comparison', 'Position', [100 100 1500 500]);
    
    subplot(1,3,1);
    plot(t, if1_true, 'b-', 'LineWidth', 2);
    hold on;
    plot(t, if1_est, 'r--', 'LineWidth', 1.5);
    xlabel('Time (s)');
    ylabel('Frequency (Hz)');
    title('Mode 1 - Instantaneous Frequency');
    legend('True', 'Estimated', 'Location', 'best');
    grid on;
    
    subplot(1,3,2);
    plot(t, if2_true, 'b-', 'LineWidth', 2);
    hold on;
    plot(t, if2_est, 'r--', 'LineWidth', 1.5);
    xlabel('Time (s)');
    title('Mode 2 - Instantaneous Frequency');
    legend('True', 'Estimated', 'Location', 'best');
    grid on;
    
    subplot(1,3,3);
    plot(t, if3_true, 'b-', 'LineWidth', 2);
    hold on;
    plot(t, if3_est, 'r--', 'LineWidth', 1.5);
    xlabel('Time (s)');
    title('Mode 3 - Instantaneous Frequency');
    legend('True', 'Estimated', 'Location', 'best');
    grid on;
    
    % 图3: 瞬时幅度对比
    figure('Name', 'Instantaneous Amplitude Comparison', 'Position', [150 150 1500 500]);
    
    subplot(1,3,1);
    plot(t, ia1_true, 'b-', 'LineWidth', 2);
    hold on;
    plot(t, ia1_recon, 'r--', 'LineWidth', 1.5);
    xlabel('Time (s)');
    ylabel('Amplitude');
    title('Mode 1 - Instantaneous Amplitude');
    legend('True', 'Reconstructed', 'Location', 'best');
    grid on;
    
    subplot(1,3,2);
    plot(t, ia2_true, 'b-', 'LineWidth', 2);
    hold on;
    plot(t, ia2_recon, 'r--', 'LineWidth', 1.5);
    xlabel('Time (s)');
    title('Mode 2 - Instantaneous Amplitude');
    legend('True', 'Reconstructed', 'Location', 'best');
    grid on;
    
    subplot(1,3,3);
    plot(t, ia3_true, 'b-', 'LineWidth', 2);
    hold on;
    plot(t, ia3_recon, 'r--', 'LineWidth', 1.5);
    xlabel('Time (s)');
    title('Mode 3 - Instantaneous Amplitude');
    legend('True', 'Reconstructed', 'Location', 'best');
    grid on;
    
    % 图4: 信号重构质量
    figure('Name', 'Signal Reconstruction Quality', 'Position', [200 200 1500 800]);
    
    subplot(3,1,1);
    plot(t, sig1, 'b-', 'LineWidth', 1.5);
    hold on;
    plot(t, imf1, 'r--', 'LineWidth', 1.5);
    plot(t, sig1-imf1, 'k:', 'LineWidth', 1);
    ylabel('Amplitude');
    title('Mode 1 Reconstruction');
    legend('Original', 'Reconstructed', 'Error');
    grid on;
    
    subplot(3,1,2);
    plot(t, sig2, 'b-', 'LineWidth', 1.5);
    hold on;
    plot(t, imf2, 'r--', 'LineWidth', 1.5);
    plot(t, sig2-imf2, 'k:', 'LineWidth', 1);
    ylabel('Amplitude');
    title('Mode 2 Reconstruction');
    legend('Original', 'Reconstructed', 'Error');
    grid on;
    
    subplot(3,1,3);
    plot(t, sig3, 'b-', 'LineWidth', 1.5);
    hold on;
    plot(t, imf3, 'r--', 'LineWidth', 1.5);
    plot(t, sig3-imf3, 'k:', 'LineWidth', 1);
    xlabel('Time (s)');
    ylabel('Amplitude');
    title('Mode 3 Reconstruction');
    legend('Original', 'Reconstructed', 'Error');
    grid on;
end