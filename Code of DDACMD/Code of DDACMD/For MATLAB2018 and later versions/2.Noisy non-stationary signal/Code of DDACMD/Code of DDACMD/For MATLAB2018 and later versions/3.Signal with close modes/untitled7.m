%%%%%%%%% 紧密模态信号 DDACMD 相位保持能力验证 %%%%%%%%%
clc; clear; close all;

%% ========== 1. 信号生成 ==========
SampFreq = 800;
t = 0:1/SampFreq:2-1/SampFreq;
N = length(t);

% 瞬时幅度（指数衰减）
a1 = exp(-0.1*t);
a2 = exp(-0.2*t);
a3 = exp(-0.3*t);

% 相位函数（二次调频）
phi1_func = @(t) 2*pi*(-60*t.^3+180*t.^2+100*t);
phi2_func = @(t) 2*pi*(-60*t.^3+180*t.^2+90*t);
phi3_func = @(t) 2*pi*(-60*t.^3+180*t.^2+80*t);

% 生成信号
Sig1 = a1.*cos(phi1_func(t));
Sig2 = a2.*cos(phi2_func(t));
Sig3 = a3.*cos(phi3_func(t));

% 理论瞬时频率（频率从高到低再到高的抛物线）
IF1 = -180*t.^2+360*t+100;  % 100Hz → 280Hz(t=1) → 100Hz
IF2 = -180*t.^2+360*t+90;   % 90Hz → 270Hz(t=1) → 90Hz
IF3 = -180*t.^2+360*t+80;   % 80Hz → 260Hz(t=1) → 80Hz

Sig = Sig1 + Sig2 + Sig3;
noise = addnoise(length(Sig), 0, 0);  % 无噪声测试
Sign = Sig + noise;

fprintf('========== 紧密模态信号参数 ==========\n');
fprintf('采样频率: %d Hz\n', SampFreq);
fprintf('信号长度: %d 点 (%.1f 秒)\n', N, N/SampFreq);
fprintf('模态间隔: 10 Hz (极端紧密！)\n');
fprintf('频率范围:\n');
fprintf('  Mode 1: %.1f - %.1f - %.1f Hz (抛物线)\n', IF1(1), max(IF1), IF1(end));
fprintf('  Mode 2: %.1f - %.1f - %.1f Hz\n', IF2(1), max(IF2), IF2(end));
fprintf('  Mode 3: %.1f - %.1f - %.1f Hz\n', IF3(1), max(IF3), IF3(end));
fprintf('幅度特征:\n');
fprintf('  Mode 1: %.3f → %.3f (衰减率0.1)\n', a1(1), a1(end));
fprintf('  Mode 2: %.3f → %.3f (衰减率0.2)\n', a2(1), a2(end));
fprintf('  Mode 3: %.3f → %.3f (衰减率0.3)\n', a3(1), a3(end));

% 计算频率交叉时刻
fprintf('\n频率交叉分析:\n');
freq_diff_12 = IF1 - IF2;  % 始终=10Hz
freq_diff_23 = IF2 - IF3;  % 始终=10Hz
fprintf('  Mode 1-2 间隔: 恒定 10 Hz (无交叉)\n');
fprintf('  Mode 2-3 间隔: 恒定 10 Hz (无交叉)\n');
fprintf('  ⚠️ 注意: 虽无交叉，但间隔极小，频谱高度重叠！\n');

%% ========== 2. 提取基准瞬时相位 ==========
fprintf('\n========== 提取基准瞬时相位 ==========\n');

% 对纯净信号使用希尔伯特变换
z1_true = hilbert(Sig1);
phase1_true = unwrap(angle(z1_true));
IA1_true = abs(z1_true);
IF1_hilbert = [0, diff(phase1_true)*SampFreq/(2*pi)];

z2_true = hilbert(Sig2);
phase2_true = unwrap(angle(z2_true));
IA2_true = abs(z2_true);
IF2_hilbert = [0, diff(phase2_true)*SampFreq/(2*pi)];

z3_true = hilbert(Sig3);
phase3_true = unwrap(angle(z3_true));
IA3_true = abs(z3_true);
IF3_hilbert = [0, diff(phase3_true)*SampFreq/(2*pi)];

fprintf('基准相位提取完成\n');
fprintf('  Mode 1 相位范围: %.2f - %.2f rad (%.1f圈)\n', ...
        min(phase1_true), max(phase1_true), max(phase1_true)/(2*pi));
fprintf('  Mode 2 相位范围: %.2f - %.2f rad (%.1f圈)\n', ...
        min(phase2_true), max(phase2_true), max(phase2_true)/(2*pi));
fprintf('  Mode 3 相位范围: %.2f - %.2f rad (%.1f圈)\n', ...
        min(phase3_true), max(phase3_true), max(phase3_true)/(2*pi));

%% ========== 3. DDACMD分解 ==========
fprintf('\n========== 运行DDACMD ==========\n');
tic
[iniIF, eIF, eIA, IMF] = DDACMD(Sign, SampFreq);
elapsed_time = toc;
fprintf('DDACMD耗时: %.2f 秒\n', elapsed_time);
fprintf('提取模态数: %d\n', size(IMF, 1));

%% ========== 4. 智能IMF匹配 ==========
fprintf('\n========== 自动匹配IMF (基于频率和幅度) ==========\n');

% 计算每个IMF的平均频率和初始幅度
num_imfs = size(IMF, 1);
imf_info = struct('idx', [], 'avg_freq', [], 'init_amp', [], 'score', []);

for i = 1:num_imfs
    imf_info(i).idx = i;
    imf_info(i).avg_freq = mean(eIF(i, :));
    imf_info(i).init_amp = abs(IMF(i, 1));
    fprintf('  IMF(%d): 平均频率=%.1fHz, 初始幅度=%.3f\n', ...
            i, imf_info(i).avg_freq, imf_info(i).init_amp);
end

% 匹配策略：综合考虑频率接近度和幅度衰减率
target_freqs = [mean(IF1), mean(IF2), mean(IF3)];
target_amps = [a1(1), a2(1), a3(1)];
mode_names = {'Mode 1 (最高频)', 'Mode 2 (中频)', 'Mode 3 (最低频)'};

imf_matched = cell(3, 1);
idx_matched = zeros(3, 1);

for i = 1:3
    best_score = inf;
    best_idx = -1;
    
    for j = 1:num_imfs
        % 已被匹配的跳过
        if any(idx_matched == j)
            continue;
        end
        
        % 计算匹配分数（频率误差 + 幅度误差）
        freq_error = abs(imf_info(j).avg_freq - target_freqs(i)) / target_freqs(i);
        amp_error = abs(imf_info(j).init_amp - target_amps(i)) / target_amps(i);
        score = freq_error + amp_error;
        
        if score < best_score
            best_score = score;
            best_idx = j;
        end
    end
    
    idx_matched(i) = best_idx;
    imf_matched{i} = IMF(best_idx, :);
    fprintf('  %s → IMF(%d) (频率%.1fHz, 幅度%.3f, 匹配分数%.4f)\n', ...
            mode_names{i}, best_idx, imf_info(best_idx).avg_freq, ...
            imf_info(best_idx).init_amp, best_score);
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

%% ========== 6. 瞬时相位误差分析（智能对齐） ==========
fprintf('\n========== 瞬时相位误差统计（智能对齐） ==========\n');

% 使用中间段对齐，避免边界效应
mid_start = round(0.3*N);
mid_end = round(0.7*N);
mid_idx = mid_start:mid_end;

% Mode 1
phase1_error_raw = phase1_recon - phase1_true;
offset1 = median(phase1_error_raw(mid_idx));
phase1_error = phase1_error_raw - offset1;

% Mode 2
phase2_error_raw = phase2_recon - phase2_true;
offset2 = median(phase2_error_raw(mid_idx));
phase2_error = phase2_error_raw - offset2;

% Mode 3
phase3_error_raw = phase3_recon - phase3_true;
offset3 = median(phase3_error_raw(mid_idx));
phase3_error = phase3_error_raw - offset3;

% 统计分析
stats1 = analyze_phase_error_detailed(phase1_error, t, 'Mode 1 (最高频)');
stats2 = analyze_phase_error_detailed(phase2_error, t, 'Mode 2 (中频)');
stats3 = analyze_phase_error_detailed(phase3_error, t, 'Mode 3 (最低频)');

%% ========== 7. 频率依赖的相位误差分析 ==========
fprintf('\n========== 频率依赖的相位误差分析 ==========\n');

% 将时间分为三段：低频段(0-0.5s)、高频段(0.5-1.5s)、低频段(1.5-2s)
% 将时间段用 t 向量确定索引（更稳健）
% 稳健地获得 0.5s 和 1.5s 对应样点索引
idx05 = find(t <= 0.5, 1, 'last');    % 最后一个小于等于0.5s的索引
if isempty(idx05), idx05 = 1; end

idx15 = find(t <= 1.5, 1, 'last');    % 最后一个小于等于1.5s的索引
if isempty(idx15), idx15 = N; end
seg1_idx = find(t >= 0 & t <= 0.5);        % 0 - 0.5s
seg2_idx = find(t > 0.5 & t <= 1.5);       % 0.5 - 1.5s
seg3_idx = find(t > 1.5 & t <= max(t));    % 1.5 - end (max(t) 应为 2s)

fprintf('\n频率上升段 (0-0.5s, IF: %.0f-%.0fHz):\n', IF1(1), IF1(idx05));
fprintf('  Mode 1: %.3f° ± %.3f°\n', ...
        mean(rad2deg(phase1_error(seg1_idx))), std(rad2deg(phase1_error(seg1_idx))));
fprintf('  Mode 2: %.3f° ± %.3f°\n', ...
        mean(rad2deg(phase2_error(seg1_idx))), std(rad2deg(phase2_error(seg1_idx))));
fprintf('  Mode 3: %.3f° ± %.3f°\n', ...
        mean(rad2deg(phase3_error(seg1_idx))), std(rad2deg(phase3_error(seg1_idx))));

fprintf('\n高频段 (0.5-1.5s, IF峰值: %.0fHz):\n', max(IF1));
fprintf('  Mode 1: %.3f° ± %.3f°\n', ...
        mean(rad2deg(phase1_error(seg2_idx))), std(rad2deg(phase1_error(seg2_idx))));
fprintf('  Mode 2: %.3f° ± %.3f°\n', ...
        mean(rad2deg(phase2_error(seg2_idx))), std(rad2deg(phase2_error(seg2_idx))));
fprintf('  Mode 3: %.3f° ± %.3f°\n', ...
        mean(rad2deg(phase3_error(seg2_idx))), std(rad2deg(phase3_error(seg2_idx))));

fprintf('\n频率下降段 (1.5-2s, IF: %.0f-%.0fHz):\n', IF1(idx15), IF1(end));
fprintf('  Mode 1: %.3f° ± %.3f°\n', ...
        mean(rad2deg(phase1_error(seg3_idx))), std(rad2deg(phase1_error(seg3_idx))));
fprintf('  Mode 2: %.3f° ± %.3f°\n', ...
        mean(rad2deg(phase2_error(seg3_idx))), std(rad2deg(phase2_error(seg3_idx))));
fprintf('  Mode 3: %.3f° ± %.3f°\n', ...
        mean(rad2deg(phase3_error(seg3_idx))), std(rad2deg(phase3_error(seg3_idx))));

%% ========== 8. 模态分离质量评估 ==========
fprintf('\n========== 模态分离质量评估 ==========\n');

% 信号重构SNR
snr1 = 10*log10(sum(Sig1.^2) / sum((Sig1 - imf_matched{1}).^2));
snr2 = 10*log10(sum(Sig2.^2) / sum((Sig2 - imf_matched{2}).^2));
snr3 = 10*log10(sum(Sig3.^2) / sum((Sig3 - imf_matched{3}).^2));

fprintf('重构信号SNR:\n');
fprintf('  Mode 1: %.2f dB\n', snr1);
fprintf('  Mode 2: %.2f dB\n', snr2);
fprintf('  Mode 3: %.2f dB\n', snr3);

% NMSE
nmse1 = sum((Sig1 - imf_matched{1}).^2) / sum(Sig1.^2);
nmse2 = sum((Sig2 - imf_matched{2}).^2) / sum(Sig2.^2);
nmse3 = sum((Sig3 - imf_matched{3}).^2) / sum(Sig3.^2);

fprintf('\nNMSE:\n');
fprintf('  Mode 1: %.6f (%.4f%%)\n', nmse1, nmse1*100);
fprintf('  Mode 2: %.6f (%.4f%%)\n', nmse2, nmse2*100);
fprintf('  Mode 3: %.6f (%.4f%%)\n', nmse3, nmse3*100);

% 相位一致性（R²）
corr1 = corrcoef(phase1_true, phase1_recon);
corr2 = corrcoef(phase2_true, phase2_recon);
corr3 = corrcoef(phase3_true, phase3_recon);

fprintf('\n相位轨迹一致性 (R²):\n');
fprintf('  Mode 1: %.6f (%.4f%%)\n', corr1(1,2)^2, corr1(1,2)^2*100);
fprintf('  Mode 2: %.6f (%.4f%%)\n', corr2(1,2)^2, corr2(1,2)^2*100);
fprintf('  Mode 3: %.6f (%.4f%%)\n', corr3(1,2)^2, corr3(1,2)^2*100);

%% ========== 9. 瞬时频率估计精度 ==========
fprintf('\n========== 瞬时频率估计精度 ==========\n');

IF1_error = eIF(idx_matched(1), :) - IF1;
IF2_error = eIF(idx_matched(2), :) - IF2;
IF3_error = eIF(idx_matched(3), :) - IF3;

fprintf('Mode 1: IF误差 = %.3f ± %.3f Hz (最大%.2fHz)\n', ...
        mean(IF1_error), std(IF1_error), max(abs(IF1_error)));
fprintf('Mode 2: IF误差 = %.3f ± %.3f Hz (最大%.2fHz)\n', ...
        mean(IF2_error), std(IF2_error), max(abs(IF2_error)));
fprintf('Mode 3: IF误差 = %.3f ± %.3f Hz (最大%.2fHz)\n', ...
        mean(IF3_error), std(IF3_error), max(abs(IF3_error)));

%% ========== 10. 幅度衰减跟踪精度 ==========
fprintf('\n========== 瞬时幅度估计精度 ==========\n');

IA1_error = (IA1_recon - IA1_true) ./ IA1_true * 100;
IA2_error = (IA2_recon - IA2_true) ./ IA2_true * 100;
IA3_error = (IA3_recon - IA3_true) ./ IA3_true * 100;

fprintf('Mode 1: IA相对误差 = %.2f%% ± %.2f%%\n', mean(IA1_error), std(IA1_error));
fprintf('Mode 2: IA相对误差 = %.2f%% ± %.2f%%\n', mean(IA2_error), std(IA2_error));
fprintf('Mode 3: IA相对误差 = %.2f%% ± %.2f%%\n', mean(IA3_error), std(IA3_error));

%% ========== 11. 模态混叠检测 ==========
fprintf('\n========== 模态混叠检测 ==========\n');

% 检查重构信号是否包含其他模态的成分
% 方法：计算IMF与其他原始信号的相关系数
cross_corr = zeros(3, 3);
for i = 1:3
    sigs = {Sig1, Sig2, Sig3};
    for j = 1:3
        c = corrcoef(imf_matched{i}, sigs{j});
        cross_corr(i, j) = abs(c(1, 2));
    end
end

fprintf('IMF与原始信号的相关矩阵（行=IMF，列=原始信号）:\n');
fprintf('        Sig1    Sig2    Sig3\n');
for i = 1:3
    fprintf('IMF%d:  %.4f  %.4f  %.4f\n', i, cross_corr(i, 1), cross_corr(i, 2), cross_corr(i, 3));
end

% 对角线应该接近1，非对角线应该接近0
diag_avg = mean(diag(cross_corr));
offdiag_avg = mean(cross_corr(~eye(3)));
fprintf('\n对角线平均: %.4f (理想=1.0)\n', diag_avg);
fprintf('非对角线平均: %.4f (理想=0.0)\n', offdiag_avg);
%% ========== 12. 综合可视化 ==========
create_close_modes_plots(t, ...
    Sig1, Sig2, Sig3, imf_matched{1}, imf_matched{2}, imf_matched{3}, ...
    phase1_true, phase2_true, phase3_true, ...
    phase1_recon, phase2_recon, phase3_recon, ...
    phase1_error, phase2_error, phase3_error, ...
    IF1, IF2, IF3, eIF(idx_matched(1),:), eIF(idx_matched(2),:), eIF(idx_matched(3),:), ...
    IA1_true, IA2_true, IA3_true, IA1_recon, IA2_recon, IA3_recon);

%% ========== 13. 生成详细报告 ==========
fprintf('\n==========================================================\n');
fprintf('========== 紧密模态信号相位验证报告 ==========\n');
fprintf('==========================================================\n');
fprintf('测试日期: %s\n', datestr(now));
fprintf('算法: DDACMD\n');
fprintf('信号特征: 紧密模态（10Hz间隔）+ 抛物线调频 + 指数衰减\n');
fprintf('噪声水平: 无噪声\n');

fprintf('\n【关键挑战】\n');
fprintf('  ✓ 模态间隔仅10Hz（Δf/f < 5%%）\n');
fprintf('  ✓ 频率时变（100-280Hz抛物线变化）\n');
fprintf('  ✓ 幅度差异大（衰减率0.1/0.2/0.3）\n');

fprintf('\n【瞬时相位准确性】\n');
fprintf('  Mode 1: %.3f° ± %.3f° (最大%.2f°, R²=%.4f%%)\n', ...
        stats1.mean_abs, stats1.std, stats1.max, corr1(1,2)^2*100);
fprintf('  Mode 2: %.3f° ± %.3f° (最大%.2f°, R²=%.4f%%)\n', ...
        stats2.mean_abs, stats2.std, stats2.max, corr2(1,2)^2*100);
fprintf('  Mode 3: %.3f° ± %.3f° (最大%.2f°, R²=%.4f%%)\n', ...
        stats3.mean_abs, stats3.std, stats3.max, corr3(1,2)^2*100);

fprintf('\n【信号重构质量】\n');
fprintf('  Mode 1: SNR=%.2fdB, NMSE=%.4f%%\n', snr1, nmse1*100);
fprintf('  Mode 2: SNR=%.2fdB, NMSE=%.4f%%\n', snr2, nmse2*100);
fprintf('  Mode 3: SNR=%.2fdB, NMSE=%.4f%%\n', snr3, nmse3*100);

fprintf('\n【模态分离性能】\n');
fprintf('  对角相关度: %.4f (越接近1越好)\n', diag_avg);
fprintf('  交叉污染度: %.4f (越接近0越好)\n', offdiag_avg);

fprintf('\n【频率估计精度】\n');
fprintf('  Mode 1: %.2f ± %.2f Hz\n', mean(abs(IF1_error)), std(IF1_error));
fprintf('  Mode 2: %.2f ± %.2f Hz\n', mean(abs(IF2_error)), std(IF2_error));
fprintf('  Mode 3: %.2f ± %.2f Hz\n', mean(abs(IF3_error)), std(IF3_error));

fprintf('\n【总体评价】\n');
avg_phase_error = mean([stats1.mean_abs, stats2.mean_abs, stats3.mean_abs]);
avg_r2 = mean([corr1(1,2)^2, corr2(1,2)^2, corr3(1,2)^2]);
avg_snr = mean([snr1, snr2, snr3]);

fprintf('\n【相比非紧密模态的性能变化】\n');
fprintf('  相位误差变化: [参考基准] → [当前%.2f°]\n', avg_phase_error);
fprintf('  分离难度增加: 约%.0f倍（基于频率间隔比）\n', 50/10);  % 假设非紧密间隔50Hz

fprintf('==========================================================\n');

%% ========================================
%% 辅助函数
%% ========================================

function stats = analyze_phase_error_detailed(phase_error, t, label)
    phase_error_deg = rad2deg(phase_error);
    
    stats.mean = mean(phase_error_deg);
    stats.mean_abs = mean(abs(phase_error_deg));
    stats.std = std(phase_error_deg);
    stats.median = median(phase_error_deg);
    stats.max = max(abs(phase_error_deg));
    stats.p95 = prctile(abs(phase_error_deg), 95);
    
    % 检查线性漂移
    p = polyfit(t, phase_error, 1);
    stats.drift_rate = p(1) * 180/pi;  % 度/秒
    
    fprintf('\n%s:\n', label);
    fprintf('  均值: %.3f° (偏移)\n', stats.mean);
    fprintf('  |误差|均值: %.3f°\n', stats.mean_abs);
    fprintf('  标准差: %.3f° (波动)\n', stats.std);
    fprintf('  中位数: %.3f°\n', stats.median);
    fprintf('  最大偏差: %.3f°\n', stats.max);
    fprintf('  95%%分位: %.3f°\n', stats.p95);
    fprintf('  漂移率: %.4f°/s\n', stats.drift_rate);
end

function create_close_modes_plots(t, ...
    sig1, sig2, sig3, imf1, imf2, imf3, ...
    phase1_true, phase2_true, phase3_true, ...
    phase1_recon, phase2_recon, phase3_recon, ...
    phase1_error, phase2_error, phase3_error, ...
    if1_true, if2_true, if3_true, if1_est, if2_est, if3_est, ...
    ia1_true, ia2_true, ia3_true, ia1_recon, ia2_recon, ia3_recon)
    
    % 图1: 瞬时相位对比（重点：检测交叉区域）
    figure('Name', 'Instantaneous Phase - Close Modes', 'Position', [50 50 1500 900]);
    
    % 顶行：瞬时相位
    subplot(3,3,1);
    plot(t, rad2deg(phase1_true), 'b-', 'LineWidth', 2);
    hold on;
    plot(t, rad2deg(phase1_recon), 'r--', 'LineWidth', 1.5);
    ylabel('Phase (°)', 'FontSize', 12);
    title('Mode 1 (100→280→100Hz)', 'FontSize', 13);
    legend('True', 'Recon', 'Location', 'northwest', 'FontSize', 10);
    grid on;
    
    subplot(3,3,2);
    plot(t, rad2deg(phase2_true), 'b-', 'LineWidth', 2);
    hold on;
    plot(t, rad2deg(phase2_recon), 'r--', 'LineWidth', 1.5);
    title('Mode 2 (90→270→90Hz)', 'FontSize', 13);
    legend('True', 'Recon', 'Location', 'northwest', 'FontSize', 10);
    grid on;
    
    subplot(3,3,3);
    plot(t, rad2deg(phase3_true), 'b-', 'LineWidth', 2);
    hold on;
    plot(t, rad2deg(phase3_recon), 'r--', 'LineWidth', 1.5);
    title('Mode 3 (80→260→80Hz)', 'FontSize', 13);
    legend('True', 'Recon', 'Location', 'northwest', 'FontSize', 10);
    grid on;
    
    % 中行：相位误差
    subplot(3,3,4);
    plot(t, rad2deg(phase1_error), 'k-', 'LineWidth', 1.5);
    hold on;
    yline(0, 'r--', 'LineWidth', 1);
    ylabel('Phase Error (°)', 'FontSize', 12);
    title(sprintf('Mode 1 Error (μ=%.2f°, σ=%.2f°)', ...
          mean(rad2deg(phase1_error)), std(rad2deg(phase1_error))));
    grid on;
    
    subplot(3,3,5);
    plot(t, rad2deg(phase2_error), 'k-', 'LineWidth', 1.5);
    hold on;
    yline(0, 'r--', 'LineWidth', 1);
    title(sprintf('Mode 2 Error (μ=%.2f°, σ=%.2f°)', ...
          mean(rad2deg(phase2_error)), std(rad2deg(phase2_error))));
    grid on;
    
    subplot(3,3,6);
    plot(t, rad2deg(phase3_error), 'k-', 'LineWidth', 1.5);
    hold on;
    yline(0, 'r--', 'LineWidth', 1);
    title(sprintf('Mode 3 Error (μ=%.2f°, σ=%.2f°)', ...
          mean(rad2deg(phase3_error)), std(rad2deg(phase3_error))));
    grid on;
    
    % 底行：误差分布
    subplot(3,3,7);
    histogram(rad2deg(phase1_error), 50, 'Normalization', 'pdf', 'FaceColor', [0.3 0.7 0.9]);
    xlabel('Phase Error (°)', 'FontSize', 11);
    ylabel('PDF', 'FontSize', 11);
    title('Error Distribution - Mode 1', 'FontSize', 12);
    grid on;
    
    subplot(3,3,8);
    histogram(rad2deg(phase2_error), 50, 'Normalization', 'pdf', 'FaceColor', [0.3 0.7 0.9]);
    xlabel('Phase Error (°)', 'FontSize', 11);
    title('Error Distribution - Mode 2', 'FontSize', 12);
    grid on;
    
    subplot(3,3,9);
    histogram(rad2deg(phase3_error), 50, 'Normalization', 'pdf', 'FaceColor', [0.3 0.7 0.9]);
    xlabel('Phase Error (°)', 'FontSize', 11);
    title('Error Distribution - Mode 3', 'FontSize', 12);
    grid on;
    
    sgtitle('Instantaneous Phase Comparison: Close Modes (10Hz Spacing)', ...
            'FontSize', 16, 'FontWeight', 'bold');
    
    % 图2: 频率时变特性（重点：检测频率交叉影响）
    figure('Name', 'IF and IA Time-Varying Characteristics', 'Position', [100 100 1500 800]);
    
    % 上半部分：瞬时频率
    subplot(2,2,1);
    plot(t, if1_true, 'b-', 'LineWidth', 2.5);
    hold on;
    plot(t, if2_true, 'g-', 'LineWidth', 2.5);
    plot(t, if3_true, 'm-', 'LineWidth', 2.5);
    xlabel('Time (s)', 'FontSize', 12);
    ylabel('Frequency (Hz)', 'FontSize', 12);
    title('True Instantaneous Frequencies', 'FontSize', 14);
    legend('Mode 1', 'Mode 2', 'Mode 3', 'Location', 'best');
    grid on;
    ylim([70 300]);
    % 标注10Hz间隔
    text(1, 280, '\Delta f = 10 Hz', 'FontSize', 11, 'Color', 'r', 'FontWeight', 'bold');
    
    subplot(2,2,2);
    plot(t, if1_est, 'b--', 'LineWidth', 2);
    hold on;
    plot(t, if2_est, 'g--', 'LineWidth', 2);
    plot(t, if3_est, 'm--', 'LineWidth', 2);
    plot(t, if1_true, 'b-', 'LineWidth', 1, 'Color', [0.7 0.7 1]);
    plot(t, if2_true, 'g-', 'LineWidth', 1, 'Color', [0.7 1 0.7]);
    plot(t, if3_true, 'm-', 'LineWidth', 1, 'Color', [1 0.7 1]);
    xlabel('Time (s)', 'FontSize', 12);
    ylabel('Frequency (Hz)', 'FontSize', 12);
    title('Estimated vs True IFs', 'FontSize', 14);
    legend('Est Mode 1', 'Est Mode 2', 'Est Mode 3', ...
           'True 1', 'True 2', 'True 3', 'Location', 'best', 'FontSize', 9);
    grid on;
    ylim([70 300]);
    
    % 下半部分：瞬时幅度
    subplot(2,2,3);
    semilogy(t, ia1_true, 'b-', 'LineWidth', 2.5);
    hold on;
    semilogy(t, ia2_true, 'g-', 'LineWidth', 2.5);
    semilogy(t, ia3_true, 'm-', 'LineWidth', 2.5);
    xlabel('Time (s)', 'FontSize', 12);
    ylabel('Amplitude (log scale)', 'FontSize', 12);
    title('True Instantaneous Amplitudes (Exponential Decay)', 'FontSize', 14);
    legend('Mode 1 (e^{-0.1t})', 'Mode 2 (e^{-0.2t})', 'Mode 3 (e^{-0.3t})', ...
           'Location', 'northeast');
    grid on;
    
    subplot(2,2,4);
    plot(t, ia1_true, 'b-', 'LineWidth', 2);
    hold on;
    plot(t, ia1_recon, 'b--', 'LineWidth', 1.5);
    plot(t, ia2_true, 'g-', 'LineWidth', 2);
    plot(t, ia2_recon, 'g--', 'LineWidth', 1.5);
    plot(t, ia3_true, 'm-', 'LineWidth', 2);
    plot(t, ia3_recon, 'm--', 'LineWidth', 1.5);
    xlabel('Time (s)', 'FontSize', 12);
    ylabel('Amplitude', 'FontSize', 12);
    title('IA: Estimated vs True', 'FontSize', 14);
    legend('True 1', 'Recon 1', 'True 2', 'Recon 2', 'True 3', 'Recon 3', ...
           'Location', 'northeast', 'FontSize', 9);
    grid on;
    
    % 图3: 信号重构质量（时域+频域）
    figure('Name', 'Signal Reconstruction Quality', 'Position', [150 150 1500 900]);
    
    % 时域重构
    for i = 1:3
        subplot(3,2,2*i-1);
        sigs = {sig1, sig2, sig3};
        imfs = {imf1, imf2, imf3};
        
        plot(t, sigs{i}, 'b-', 'LineWidth', 1.5);
        hold on;
        plot(t, imfs{i}, 'r--', 'LineWidth', 1.5);
        
        error_sig = sigs{i} - imfs{i};
        snr = 10*log10(sum(sigs{i}.^2) / sum(error_sig.^2));
        
        ylabel('Amplitude', 'FontSize', 11);
        title(sprintf('Mode %d Reconstruction (SNR=%.1fdB)', i, snr), 'FontSize', 12);
        legend('Original', 'Reconstructed', 'Location', 'best', 'FontSize', 9);
        grid on;
        
        if i == 3
            xlabel('Time (s)', 'FontSize', 11);
        end
    end
    
    % 频域对比（FFT）
    for i = 1:3
        subplot(3,2,2*i);
        sigs = {sig1, sig2, sig3};
        imfs = {imf1, imf2, imf3};
        
        N = length(t);
        fs = 800;
        
        % FFT of original
        X_true = fft(sigs{i});
        f_axis = (0:N-1)*fs/N;
        mag_true = abs(X_true(1:floor(N/2)));
        f_half = f_axis(1:floor(N/2));
        
        % FFT of reconstructed
        X_recon = fft(imfs{i});
        mag_recon = abs(X_recon(1:floor(N/2)));
        
        plot(f_half, mag_true, 'b-', 'LineWidth', 1.5);
        hold on;
        plot(f_half, mag_recon, 'r--', 'LineWidth', 1.5);
        
        xlabel('Frequency (Hz)', 'FontSize', 11);
        ylabel('Magnitude', 'FontSize', 11);
        title(sprintf('Mode %d Spectrum', i), 'FontSize', 12);
        legend('Original', 'Reconstructed', 'Location', 'best', 'FontSize', 9);
        grid on;
        xlim([0 350]);
    end
    
    sgtitle('Signal Reconstruction: Time & Frequency Domain', ...
            'FontSize', 16, 'FontWeight', 'bold');
    
    % 图4: 频率依赖的误差分析
    figure('Name', 'Frequency-Dependent Error Analysis', 'Position', [200 200 1400 500]);
    
    % 将相位误差按频率分段统计
    N = length(t);
    seg_size = round(N/10);  % 分成10段
    
    for mode_idx = 1:3
        subplot(1,3,mode_idx);
        
        phase_errors = {phase1_error, phase2_error, phase3_error};
        if_trues = {if1_true, if2_true, if3_true};
        
        phase_err = phase_errors{mode_idx};
        if_val = if_trues{mode_idx};
        
        seg_means = zeros(1, 10);
        seg_stds = zeros(1, 10);
        seg_freqs = zeros(1, 10);
        
        for seg = 1:10
            idx_start = (seg-1)*seg_size + 1;
            idx_end = min(seg*seg_size, N);
            seg_idx = idx_start:idx_end;
            
            seg_means(seg) = mean(abs(rad2deg(phase_err(seg_idx))));
            seg_stds(seg) = std(rad2deg(phase_err(seg_idx)));
            seg_freqs(seg) = mean(if_val(seg_idx));
        end
        
        errorbar(seg_freqs, seg_means, seg_stds, 'o-', ...
                 'LineWidth', 2, 'MarkerSize', 8, 'MarkerFaceColor', 'auto');
        
        xlabel('Average Frequency (Hz)', 'FontSize', 12);
        ylabel('|Phase Error| (°)', 'FontSize', 12);
        title(sprintf('Mode %d: Error vs Frequency', mode_idx), 'FontSize', 13);
        grid on;
        
        % 添加趋势线
        hold on;
        p = polyfit(seg_freqs, seg_means, 1);
        freq_fit = linspace(min(seg_freqs), max(seg_freqs), 100);
        error_fit = polyval(p, freq_fit);
        plot(freq_fit, error_fit, 'r--', 'LineWidth', 1.5);
        
        if p(1) > 0.01
            trend_text = '↗ 高频误差增大';
        elseif p(1) < -0.01
            trend_text = '↘ 低频误差增大';
        else
            trend_text = '→ 误差稳定';
        end
        
        text(mean(seg_freqs), max(seg_means)*0.8, trend_text, ...
             'FontSize', 11, 'Color', 'r', 'FontWeight', 'bold');
    end
    
    sgtitle('Phase Error Dependency on Instantaneous Frequency', ...
            'FontSize', 16, 'FontWeight', 'bold');
end