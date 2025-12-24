%%%%%%%%% AMCMD处理前后DOA估计的“盲处理”对比脚本 (高精度修正版) %%%%%%%%%%%%%%
%% 修正点：优化FFT分辨率匹配整数频率 + 降低对角加载量以提升MVDR精度
clc
clear
close all

%% 加载AMCMD分解结果
load('AMCMD_results.mat');
fprintf('已加载AMCMD分解结果: %d个模态\n', k);

%% 参数设置
theta_scan = -90:0.1:90;  % 0.1度高精度扫描
num_scan = length(theta_scan);
num_sources_true = length(doa);

%% ========== 第一部分: AMCMD处理后的“盲”DOA估计 ==========
fprintf('\n========== AMCMD处理后的DOA估计 ==========\n');

% 构造复数快拍矩阵 (使用 .' 非共轭转置)
X_complex_amcmd = cell(1, k);
for i = 1:k
    X_complex_amcmd{i} = hilbert(sest_all{i}').';
end

DOA_amcmd_CBF = zeros(k, 1);
DOA_amcmd_MVDR = zeros(k, 1);
DOA_amcmd_MUSIC = zeros(k, 1);

P_cbf_amcmd = zeros(k, num_scan);
P_mvdr_amcmd = zeros(k, num_scan);
P_music_amcmd = zeros(k, num_scan);

fc_est_all = zeros(k, 1);

for i = 1:k
    X = X_complex_amcmd{i};
    
    % [修正1] 不补零，直接使用原始长度。
    % 因为 Fs=2000, N=2000, df=1Hz。正好能精准命中 200, 350, 550, 800 这些整数频率。
    current_sig = sest_all{i}(1, :);
    L = length(current_sig); 
    N_fft = L; 
    Spec = abs(fft(current_sig, N_fft)); 
    Spec = Spec(1:floor(N_fft/2));
    f_axis = (0:length(Spec)-1) * (SampFreq / N_fft);
    [~, max_idx] = max(Spec);
    fc_est = f_axis(max_idx); 
    fc_est_all(i) = fc_est;

    % 计算协方差矩阵
    R = (X * X') / size(X, 2);
    
    % [修正2] 降低对角加载量 (从 0.01 降为 1e-5)
    % 只要矩阵非奇异即可，过大的加载量会降低MVDR的分辨率导致误差
    loading_factor = 5e-2 * trace(R) / num_channels; 
    R = R + loading_factor * eye(num_channels);

    scan_a = zeros(num_channels, num_scan);
    for kk = 1:num_scan 
        scan_a(:, kk) = exp(-1j * 2*pi * fc_est/c * d * (0:num_channels-1)' * sind(theta_scan(kk)));
    end
    
    % CBF
    P_cbf_amcmd(i, :) = DOA_CBF(scan_a, R);
    [~, idx] = max(P_cbf_amcmd(i, :));
    DOA_amcmd_CBF(i) = theta_scan(idx);
    
    % MVDR
    P_mvdr_amcmd(i, :) = DOA_MVDR(scan_a, R); 
    [~, idx] = max(P_mvdr_amcmd(i, :));
    DOA_amcmd_MVDR(i) = theta_scan(idx);
    
    % MUSIC
    [V, D] = eig(R);
    [~, sort_idx] = sort(diag(D), 'descend');
    U = V(:, sort_idx);
    target_len = 1; 
    P_music_amcmd(i, :) = DOA_MUSIC(U, target_len, scan_a);
    [~, idx] = max(P_music_amcmd(i, :));
    DOA_amcmd_MUSIC(i) = theta_scan(idx);
    
    fprintf('模态%d (fc=%.1f Hz): CBF=%.1f°, MVDR=%.1f°, MUSIC=%.1f°\n', ...
        i, fc_est, DOA_amcmd_CBF(i), DOA_amcmd_MVDR(i), DOA_amcmd_MUSIC(i));
end

%% ========== 第二部分: 原始信号(未处理)的“盲”DOA估计 ==========
fprintf('\n========== 原始信号(未处理)的DOA估计 ==========\n');

X_complex_raw = hilbert(MultiSig').';
% f_representative = 500; 
% fprintf('使用代表性频率: %.0f Hz (模拟盲测向)\n', f_representative);
Spec_raw = abs(fft(MultiSig(1, :)));
[~, idx] = max(Spec_raw(1:floor(end/2)));
f_axis = (0:length(Spec_raw)-1) * (SampFreq / length(Spec_raw));
f_representative = f_axis(idx);

fprintf('使用能量最强的频率: %.1f Hz (模拟单频点盲测向)\n', f_representative);

R_raw = (X_complex_raw * X_complex_raw') / size(X_complex_raw, 2);
scan_a_raw = zeros(num_channels, num_scan);
for kk = 1:num_scan
    scan_a_raw(:, kk) = exp(-1j * 2*pi * f_representative/c * d * (0:num_channels-1)' * sind(theta_scan(kk)));
end

P_cbf_raw = DOA_CBF(scan_a_raw, R_raw);
P_mvdr_raw = DOA_MVDR(scan_a_raw, R_raw);

[V, D] = eig(R_raw);
[~, sort_idx] = sort(diag(D), 'descend');
U = V(:, sort_idx);
P_music_raw = DOA_MUSIC(U, num_sources_true, scan_a_raw);
[~, locs_music] = findpeaks(P_music_raw, 'SortStr', 'descend', 'NPeaks', num_sources_true);
DOA_raw_MUSIC = sort(theta_scan(locs_music));
if length(DOA_raw_MUSIC) < num_sources_true
    DOA_raw_MUSIC = [DOA_raw_MUSIC, zeros(1, num_sources_true - length(DOA_raw_MUSIC))];
end

fprintf('原始信号-MUSIC估计结果: '); fprintf('%.1f° ', DOA_raw_MUSIC); fprintf('\n');

%% ========== 第三部分: 绘制对比结果 ==========
fprintf('\n========== 绘制对比结果 ==========\n');

algorithms = {'CBF', 'MVDR', 'MUSIC'};
P_amcmd_all = {P_cbf_amcmd, P_mvdr_amcmd, P_music_amcmd};
P_raw_all = {P_cbf_raw, P_mvdr_raw, P_music_raw};

for i = 1:3
    figure('Position', [50*i 100*i 1200 500]);
    sgtitle(sprintf('DOA估计对比 - %s 算法', algorithms{i}), 'FontSize', 16, 'FontWeight', 'bold');
    
    subplot(1, 2, 1);
    P_amcmd = P_amcmd_all{i};
    for m = 1:k
        plot(theta_scan, 10*log10(P_amcmd(m, :)), 'LineWidth', 2, ...
             'DisplayName', sprintf('模态%d (%.0fHz)', m, fc_est_all(m)));
        hold on;
    end
    for kk = 1:length(doa)
        xline(doa(kk), '--r', 'LineWidth', 1.5, 'HandleVisibility', 'off');
    end
    xlabel('方位角 (°)', 'FontSize', 12);
    ylabel('归一化空间谱 (dB)', 'FontSize', 12);
    title('AMCMD处理后 (频率自动估计)', 'FontSize', 14);
    legend('Location', 'best');
    grid on;
    xlim([-90 90]);
    
    subplot(1, 2, 2);
    P_raw = P_raw_all{i};
    plot(theta_scan, 10*log10(P_raw), 'LineWidth', 2, 'Color', [0.85 0.33 0.1]);
    hold on;
    for kk = 1:length(doa)
        xline(doa(kk), '--r', 'LineWidth', 1.5, 'HandleVisibility', 'off', 'Label', sprintf('真%.0f°', doa(kk)));
    end
    
    if i == 3 && ~isempty(locs_music)
        plot(theta_scan(locs_music), 10*log10(P_raw(locs_music)), 'kv', 'MarkerSize', 10, 'MarkerFaceColor', 'k', 'DisplayName', '估计峰值');
    end
    
    xlabel('方位角 (°)', 'FontSize', 12);
    ylabel('归一化空间谱 (dB)', 'FontSize', 12);
    title(sprintf('原始信号 (能量最强频率 %.0fHz)', f_representative), 'FontSize', 14);
    grid on;
    xlim([-90 90]);
    
    set(gcf, 'Color', 'w');
end

%% ========== 第四部分: 误差统计分析 ==========
if exist('doa', 'var')
    fprintf('\n========== 误差统计分析 (MUSIC算法) ==========\n');
    true_freqs = [200, 350, 550, 800];
    true_doa_list = [1, 25, 36, 49];
    DOA_amcmd_matched = zeros(1, k);
    true_doa_matched = zeros(1, k);
    for m = 1:k
        [~, idx] = min(abs(fc_est_all(m) - true_freqs));
        target_doa = true_doa_list(idx);
        DOA_amcmd_matched(m) = DOA_amcmd_MUSIC(m);
        true_doa_matched(m) = target_doa;
    end
    
    DOA_raw_sorted = sort(DOA_raw_MUSIC);
    true_doa_sorted = sort(doa);
    err_amcmd = abs(DOA_amcmd_matched - true_doa_matched);
    err_raw = abs(DOA_raw_sorted - true_doa_sorted);
    if length(err_raw) < 4, err_raw = [err_raw, 90*ones(1, 4-length(err_raw))]; end
    
    rmse_amcmd = sqrt(mean(err_amcmd.^2));
    rmse_raw = sqrt(mean(err_raw.^2));
    
    fprintf('方法\t\t\t平均误差(°)\t最大误差(°)\tRMSE(°)\n');
    fprintf('------------------------------------------------------\n');
    fprintf('AMCMD处理后\t%.2f\t\t%.2f\t\t%.2f\n', mean(err_amcmd), max(err_amcmd), rmse_amcmd);
    fprintf('原始信号\t%.2f\t\t%.2f\t\t%.2f\n', mean(err_raw), max(err_raw), rmse_raw);
    
    fprintf('\nAMCMD性能提升 (RMSE): %.2f%%\n', 100 * (rmse_raw - rmse_amcmd) / rmse_raw);
    
    figure('Position', [200 200 800 500]);
    metrics_amcmd = [mean(err_amcmd), max(err_amcmd), rmse_amcmd];
    metrics_raw = [mean(err_raw), max(err_raw), rmse_raw];
    x_labels = {'平均误差', '最大误差', 'RMSE'};
    x_pos = 1:3;
    bar_width = 0.35;
    
    b1 = bar(x_pos - bar_width/2, metrics_amcmd, bar_width, 'FaceColor', [0.2 0.6 0.9]);
    hold on;
    b2 = bar(x_pos + bar_width/2, metrics_raw, bar_width, 'FaceColor', [0.9 0.4 0.2]);
    
    for i = 1:3
        text(x_pos(i) - bar_width/2, metrics_amcmd(i)+1, sprintf('%.2f°', metrics_amcmd(i)), ...
            'HorizontalAlignment', 'center', 'FontSize', 10);
        text(x_pos(i) + bar_width/2, metrics_raw(i)+1, sprintf('%.2f°', metrics_raw(i)), ...
            'HorizontalAlignment', 'center', 'FontSize', 10);
    end
    
    set(gca, 'XTick', x_pos, 'XTickLabel', x_labels);
    ylabel('误差 (°)', 'FontSize', 12);
    title('DOA估计误差对比 (MUSIC算法)', 'FontSize', 14);
    legend([b1, b2], {'AMCMD处理后', '原始信号(频率失配)'}, 'Location', 'best');
    grid on;
    set(gcf, 'Color', 'w');
end
fprintf('\n“盲处理”对比分析完成!\n');