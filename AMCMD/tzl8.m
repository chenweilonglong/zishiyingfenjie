%% 阵列信号AMCMD相位保持性验证脚本（改进版）
% 研究背景：水下被动声纳信号处理
% 验证目标：AMCMD处理前后通道间相位关系是否保持
clc; clear; close all;

%% ==================== 第一部分：参数设置 ====================
fprintf('=== AMCMD阵列信号相位保持性验证 ===\n\n');

% 阵列参数
num_channels = 10;
c = 1500;
f_max = 800;
lambda = c / f_max;
d = lambda / 2;

% 信号参数
SampFreq = 2000;
N = 2000;
t = (0:N-1) / SampFreq;
SNR_dB = 5;

% DOA
doa = [1, 25, 36, 49];
num_sources = length(doa);

% 中心频率（用于DOA估计）
f_center = [200, 350, 550, 800];

%% ==================== 第二部分：生成信号 ====================
fprintf('1. 生成多通道阵列信号.. .\n');

MultiSig = zeros(num_channels, N);
true_components = zeros(num_sources, num_channels, N);

for ch = 1:num_channels
    tau1 = (ch-1) * d * sind(doa(1)) / c;
    tau2 = (ch-1) * d * sind(doa(2)) / c;
    tau3 = (ch-1) * d * sind(doa(3)) / c;
    tau4 = (ch-1) * d * sind(doa(4)) / c;
    
    Sig1 = exp(-0.3*t) .* cos(2*pi*(200*(t-tau1) - 1/(2*pi)*cos(50*pi*(t-tau1))));
    Sig2 = exp(-0.6*t) .* cos(2*pi*(350*(t-tau2) - 1/(2*pi)*cos(40*pi*(t-tau2))));
    Sig3 = exp(-0.35*t) .* cos(2*pi*(550*(t-tau3) - 1/(2*pi)*cos(80*pi*(t-tau3))));
    Sig4 = exp(-0.5*t) .* cos(2*pi*(800*(t-tau4) - 1/(2*pi)*cos(30*pi*(t-tau4))));
    
    MultiSig(ch,: ) = Sig1 + Sig2 + Sig3 + Sig4;
    
    true_components(1,ch,:) = Sig1;
    true_components(2,ch,:) = Sig2;
    true_components(3,ch,:) = Sig3;
    true_components(4,ch,: ) = Sig4;
end

% 保存无噪声信号用于对比
MultiSig_clean = MultiSig;

% 添加噪声
MultiSig = awgn(MultiSig, SNR_dB, 'measured');
fprintf('   已添加 %d dB 高斯白噪声\n', SNR_dB);

% 真实IF
true_IFs = {200 + 25*sin(50*pi*t), ...
            350 + 20*sin(40*pi*t), ...
            550 + 40*sin(80*pi*t), ...
            800 + 15*sin(30*pi*t)};

%% ==================== 第三部分：AMCMD分解 ====================
fprintf('\n2. 执行AMCMD模态分解...\n');

alpha0 = 5e-4;
beta = 5e-8;
tol = 1e-8;
k_max = 6;
corr_threshold = 0.9;
delta = 20;

residue = MultiSig;
recon = zeros(size(MultiSig));
sest_all = {};
IFest_all = {};

for i = 1:k_max
    [TFSpec, f] = STFT(residue(1,: )', SampFreq, 1024, 512);
    index1 = findridges(TFSpec, delta);
    iniIF = curvesmooth(f(index1), beta);
    
    fprintf('   模态%d: 初始IF ≈ %.1f Hz\n', i, mean(iniIF));
    
    [IFest, IAest, sest, iter] = AMCMD(residue, SampFreq, iniIF, alpha0, beta, tol);
    
    sest_all{i} = sest;
    IFest_all{i} = IFest;
    
    residue = residue - sest;
    recon = recon + sest;
    
    corr_coef = corr(MultiSig(: ), recon(:));
    fprintf('         迭代=%d, 相关系数=%.4f\n', iter, corr_coef);
    
    if corr_coef >= corr_threshold
        break;
    end
end
k = i;

%% ==================== 第四部分：模态匹配 ====================
fprintf('\n3. 模态匹配...\n');

correlation_matrix = zeros(k, num_sources);
for i = 1:k
    for j = 1:num_sources
        est_sig = sest_all{i}(1,: );
        true_sig = squeeze(true_components(j,1,:))';
        correlation_matrix(i,j) = abs(corr(est_sig', true_sig'));
    end
end

matched_pairs = zeros(1, k);
used_true = zeros(1, num_sources);
for i = 1:k
    temp_corr = correlation_matrix(i,: ).* (1 - used_true);
    [~, best] = max(temp_corr);
    matched_pairs(i) = best;
    used_true(best) = 1;
end

for i = 1:k
    fprintf('   估计模态%d <-> 真实源%d (%. 0fHz, DOA=%.0f°)\n', ... 
        i, matched_pairs(i), f_center(matched_pairs(i)), doa(matched_pairs(i)));
end

%% ==================== 第五部分：相位保持性分析 ====================
fprintf('\n4. 通道间相位差分析...\n\n');

ref_ch = 1;
edge = 50;  % 边界裁剪
valid_idx = (1+edge):(N-edge);

% 存储结果
phase_diff_error_all = cell(1, k);
phase_diff_rmse = zeros(k, num_channels);

figure('Name', '通道间相位差分析', 'Position', [50 50 1600 900], 'Color', 'w');

for i = 1:min(k, 4)  % 最多显示4个模态
    j = matched_pairs(i);
    
    Xest = sest_all{i};
    Xtrue = squeeze(true_components(j,: ,: ));
    
    % Hilbert变换得到解析信号
    Zest = hilbert(Xest.').';
    Ztrue = hilbert(Xtrue.').';
    
    % 提取瞬时相位
    phase_est = unwrap(angle(Zest), [], 2);
    phase_true = unwrap(angle(Ztrue), [], 2);
    
    % 计算通道间相位差（相对于参考通道）
    phase_diff_est = phase_est - phase_est(ref_ch, :);
    phase_diff_true = phase_true - phase_true(ref_ch, :);
    
    % 相位差误差（wrap到±π）
    phase_diff_err = angle(exp(1j * (phase_diff_est - phase_diff_true)));
    phase_diff_error_all{i} = phase_diff_err;
    
    % 能量掩膜
    amp_true = abs(Ztrue);
    mask = amp_true > (0.1 * max(amp_true, [], 2));
    mask(:, 1:edge) = false;
    mask(:, end-edge+1:end) = false;
    
    % 计算各通道的相位差RMSE
    for ch = 1:num_channels
        valid = mask(ch, :);
        if sum(valid) > 10
            phase_diff_rmse(i, ch) = sqrt(mean(phase_diff_err(ch, valid).^2));
        else
            phase_diff_rmse(i, ch) = NaN;
        end
    end
    
    % 绘图：通道间相位差对比
    subplot(4, min(k,4), i)
    ch_plot = 5;  % 选择一个中间通道展示时间序列
    plot(t(valid_idx), rad2deg(phase_diff_true(ch_plot, valid_idx)), 'b-', 'LineWidth', 1.5);
    hold on;
    plot(t(valid_idx), rad2deg(phase_diff_est(ch_plot, valid_idx)), 'r--', 'LineWidth', 1.5);
    grid on;
    xlabel('时间 (s)');
    ylabel('相位差 (°)');
    title(sprintf('模态%d (%.0fHz) - 通道%d vs 参考通道', i, f_center(j), ch_plot));
    legend('真实', 'AMCMD估计', 'Location', 'best');
    
    % 绘图：各通道相位差对比（某一时刻）
    subplot(4, min(k,4), min(k,4) + i)
    t_idx = round(N/3);  % 选择1/3时刻
    bar_data = [rad2deg(phase_diff_true(: , t_idx)), rad2deg(phase_diff_est(: , t_idx))];
    bar(1:num_channels, bar_data);
    grid on;
    xlabel('通道编号');
    ylabel('相位差 (°)');
    title(sprintf('t=%.2fs 时各通道相位差', t(t_idx)));
    legend('真实', 'AMCMD估计');
    
    % 绘图：相位差误差
    subplot(4, min(k,4), 2*min(k,4) + i)
    plot(t(valid_idx), rad2deg(phase_diff_err(ch_plot, valid_idx)), 'k-', 'LineWidth', 1);
    grid on;
    xlabel('时间 (s)');
    ylabel('误差 (°)');
    title(sprintf('相位差误差 (RMSE=%.2f°)', rad2deg(phase_diff_rmse(i, ch_plot))));
    ylim([-30 30]);
    
    % 绘图：各通道RMSE
    subplot(4, min(k,4), 3*min(k,4) + i)
    bar(1:num_channels, rad2deg(phase_diff_rmse(i, : )));
    grid on;
    xlabel('通道编号');
    ylabel('RMSE (°)');
    title('各通道相位差RMSE');
    ylim([0 15]);
end

sgtitle('AMCMD处理前后通道间相位差对比', 'FontSize', 16, 'FontWeight', 'bold');

%% ==================== 第六部分：DOA估计验证 ====================
fprintf('5. DOA估计验证...\n\n');

theta_scan = -90:0.5:90;
num_angles = length(theta_scan);

doa_est_true = zeros(1, k);
doa_est_amcmd = zeros(1, k);
doa_error = zeros(1, k);

figure('Name', 'DOA估计验证', 'Position', [100 100 1400 350], 'Color', 'w');

for i = 1:min(k, 4)
    j = matched_pairs(i);
    f0 = f_center(j);
    
    Xest = sest_all{i};
    Xtrue = squeeze(true_components(j,: ,:));
    
    % 常规波束形成
    P_true = zeros(1, num_angles);
    P_est = zeros(1, num_angles);
    
    % 使用解析信号
    Zest = hilbert(Xest.').';
    Ztrue = hilbert(Xtrue.').';
    
    for idx = 1:num_angles
        theta = theta_scan(idx);
        a = exp(-1j * 2 * pi * f0 * (0:num_channels-1)' * d * sind(theta) / c);
        
        % 协方差矩阵
        R_true = Ztrue * Ztrue' / N;
        R_est = Zest * Zest' / N;
        
        P_true(idx) = real(a' * R_true * a);
        P_est(idx) = real(a' * R_est * a);
    end
    
    % 归一化
    P_true_dB = 10*log10(P_true / max(P_true));
    P_est_dB = 10*log10(P_est / max(P_est));
    
    % 找峰值
    [~, idx_true] = max(P_true);
    [~, idx_est] = max(P_est);
    doa_est_true(i) = theta_scan(idx_true);
    doa_est_amcmd(i) = theta_scan(idx_est);
    doa_error(i) = abs(doa_est_amcmd(i) - doa(j));
    
    % 绘图
    subplot(1, min(k,4), i)
    plot(theta_scan, P_true_dB, 'b-', 'LineWidth', 2);
    hold on;
    plot(theta_scan, P_est_dB, 'r--', 'LineWidth', 2);
    xline(doa(j), 'g-', 'LineWidth', 2);
    xline(doa_est_amcmd(i), 'm:', 'LineWidth', 1.5);
    grid on;
    xlabel('方位角 (°)');
    ylabel('空间谱 (dB)');
    title(sprintf('模态%d:  真实=%.0f°, 估计=%.1f°, 误差=%.1f°', ... 
        i, doa(j), doa_est_amcmd(i), doa_error(i)));
    legend('真实信号', 'AMCMD估计', '真实DOA', '估计DOA', 'Location', 'best');
    xlim([doa(j)-30, doa(j)+30]);
    ylim([-15, 0]);
end

sgtitle('常规波束形成DOA估计对比', 'FontSize', 16, 'FontWeight', 'bold');

%% ==================== 第七部分：结果汇总 ====================
fprintf('\n==================== 结果汇总 ====================\n\n');

fprintf('【通道间相位差RMSE】\n');
fprintf('%-8s %-12s %-10s %-15s %-15s\n', '模态', '频率(Hz)', 'DOA(°)', '平均RMSE(°)', '最大RMSE(°)');
fprintf('----------------------------------------------------------------\n');
for i = 1:k
    j = matched_pairs(i);
    mean_rmse = rad2deg(nanmean(phase_diff_rmse(i, 2:end)));  % 排除参考通道
    max_rmse = rad2deg(nanmax(phase_diff_rmse(i, 2:end)));
    fprintf('%-8d %-12.0f %-10.0f %-15.2f %-15.2f\n', i, f_center(j), doa(j), mean_rmse, max_rmse);
end

fprintf('\n【DOA估计误差】\n');
fprintf('%-8s %-12s %-12s %-15s %-12s\n', '模态', '真实DOA(°)', '估计DOA(°)', '误差(°)', '评价');
fprintf('----------------------------------------------------------------\n');
for i = 1:k
    j = matched_pairs(i);
    if doa_error(i) < 1
        eval_str = '优秀';
    elseif doa_error(i) < 3
        eval_str = '良好';
    elseif doa_error(i) < 5
        eval_str = '可接受';
    else
        eval_str = '较差';
    end
    fprintf('%-8d %-12.0f %-12.1f %-15.2f %-12s\n', i, doa(j), doa_est_amcmd(i), doa_error(i), eval_str);
end

% 总体评价
mean_phase_rmse = rad2deg(nanmean(phase_diff_rmse(: )));
mean_doa_error = mean(doa_error);

fprintf('\n【总体评价】\n');
fprintf('平均相位差RMSE: %.2f°\n', mean_phase_rmse);
fprintf('平均DOA误差: %.2f°\n', mean_doa_error);

if mean_phase_rmse < 5 && mean_doa_error < 2
    fprintf('\n✓ 结论:  AMCMD处理后相位保持良好，适合用于阵列信号预处理\n');
elseif mean_phase_rmse < 10 && mean_doa_error < 5
    fprintf('\n△ 结论:  AMCMD处理后相位基本保持，需根据具体精度要求评估\n');
else
    fprintf('\n✗ 结论: AMCMD处理后相位保持较差，建议调整参数或考虑其他方法\n');
end

fprintf('\n=================================================\n');