%%%%%%%%% AMCMD处理前后的DOA估计对比脚本 (带FFT频谱检测版) %%%%%%%%%%%%%%
%% AMCMD部分: 使用 IFest_all (非盲)。<br>原始信号部分: 使用预知的 true_frequencies (非盲，"开天眼")。
clc
clear
close all

%% 加载AMCMD分解结果
load('AMCMD_results.mat');
fprintf('已加载AMCMD分解结果: %d个模态\n', k);

%% 参数设置
theta_scan = -90:0.1:90;  % 扫描角度
num_scan = length(theta_scan);

%% ========== 新增: AMCMD分解模态的频谱检测 (验货环节) ==========
fprintf('\n========== 正在绘制分解模态的FFT频谱 ========== \n');
figure('Position', [50 100 800 600]);
sgtitle('AMCMD分解模态的FFT频谱检测 (bo2.m)', 'FontSize', 16, 'FontWeight', 'bold');

fft_peak_freqs = zeros(k, 1); % 存储FFT测得的频率

for i = 1:k
    subplot(k, 1, i);
    % 取参考通道做FFT
    L = size(sest_all{i}, 2);
    f = (0:L-1)*(SampFreq/L);
    Spec = abs(fft(sest_all{i}(1,:)));
    Spec = Spec(1:floor(L/2));
    f_axis = f(1:floor(L/2));
    
    % 找峰值
    [max_val, max_idx] = max(Spec);
    fft_peak_freqs(i) = f_axis(max_idx);
    
    plot(f_axis, Spec, 'LineWidth', 1.5);
    hold on;
    plot(f_axis(max_idx), max_val, 'rv', 'MarkerFaceColor', 'r');
    text(f_axis(max_idx), max_val*1.1, sprintf('Peak: %.1f Hz', fft_peak_freqs(i)), ...
         'FontSize', 10, 'FontWeight', 'bold', 'Color', 'r');
    
    % 对比一下 IFest 的均值
    if_mean = mean(IFest_all{i});
    xline(if_mean, '--g', 'LineWidth', 1.5);
    if i == 1
        legend('FFT频谱', 'FFT峰值', 'IF均值(mean(IFest))', 'Location', 'best');
    end
    
    title(sprintf('模态%d (IF均值: %.1f Hz vs FFT峰值: %.1f Hz)', i, if_mean, fft_peak_freqs(i)));
    xlim([0 1000]); % 根据您的信号范围调整
    ylabel('幅度');
    grid on;
end
xlabel('频率 (Hz)');
fprintf('频谱检测完成。请观察弹出的图形窗口，对比IF均值和FFT峰值。\n');


%% ========== 第一部分: AMCMD处理后的DOA估计 ==========
fprintf('\n========== AMCMD处理后的DOA估计 ==========\n');

% 步骤1: 构造复数快拍矩阵
X_complex_amcmd = cell(1, k);
for i = 1:k
    % [修正] 使用 .' (非共轭转置) 确保相位符号正确
    X_complex_amcmd{i} = hilbert(sest_all{i}').';  % [num_channels x N]
end

% 步骤2: 对每个AMCMD模态进行DOA估计
DOA_amcmd_CBF = zeros(k, 1);
DOA_amcmd_MVDR = zeros(k, 1); % [重命名]
DOA_amcmd_MUSIC = zeros(k, 1);

P_cbf_amcmd = zeros(k, num_scan);
P_mvdr_amcmd = zeros(k, num_scan); % [重命名]
P_music_amcmd = zeros(k, num_scan);

for i = 1:k
    X = X_complex_amcmd{i};

    % [关键] 这里您可以选择用哪个频率做 DOA！
    % 选项A: 使用 AMCMD 输出的瞬时频率均值 (bo2 原逻辑)
    % fc = mean(IFest_all{i});  
    % 选项B: 使用刚才 FFT 测出来的峰值频率 (如果您觉得这个更准)
    % fc = fft_peak_freqs(i); 
    % 1. 取出当前模态的参考通道数据
    current_sig = sest_all{i}(1, :); 
    L = length(current_sig);

% 2. 做 FFT
    Spec = abs(fft(current_sig));
    Spec = Spec(1:floor(L/2)); % 取单边谱
    L = length(current_sig);
% 频率分辨率 df = Fs / L
    f_axis = (0:length(Spec)-1) * (SampFreq / L);

% 3. 找最大值的索引
    [~, max_idx] = max(Spec);

% 4. 锁定最强频率
    fc = f_axis(max_idx); 

% 打印出来看看差异
    fprintf('模态%d: IF均值=%.1f Hz -> 修正为 FFT峰值=%.1f Hz\n', ...
        i, mean(IFest_all{i}), fc);
    % 计算协方差矩阵
    R = (X * X') / size(X, 2);
    loading_factor = 5e-2 * trace(R) / num_channels; 
    R = R + loading_factor * eye(num_channels);
    % 对角加载 (可选，增强MVDR鲁棒性)
    % R = R + 0.01 * trace(R)/num_channels * eye(num_channels);

    % 构造导向矢量矩阵
    scan_a = zeros(num_channels, num_scan);
    for kk = 1:num_scan
        scan_a(:, kk) = exp(-1j * 2*pi * fc/c * d * (0:num_channels-1)' * sind(theta_scan(kk)));
    end
    
    % CBF算法
    P_cbf_amcmd(i, :) = DOA_CBF(scan_a, R);
    [~, idx_cbf] = max(P_cbf_amcmd(i, :));
    DOA_amcmd_CBF(i) = theta_scan(idx_cbf);
    
    % MVDR算法 (原Capon)
    P_mvdr_amcmd(i, :) = DOA_MVDR(scan_a, R); % [调用 DOA_MVDR]
    [~, idx_mvdr] = max(P_mvdr_amcmd(i, :));
    DOA_amcmd_MVDR(i) = theta_scan(idx_mvdr);
    
    % MUSIC算法
    [V, D] = eig(R);
    [~, idx] = sort(diag(D), 'descend');
    U = V(:, idx);
    target_len = 1;
    P_music_amcmd(i, :) = DOA_MUSIC(U, target_len, scan_a);
    [~, idx_music] = max(P_music_amcmd(i, :));
    DOA_amcmd_MUSIC(i) = theta_scan(idx_music);
    
    fprintf('模态%d (fc=%.1f Hz): CBF=%.1f°, MVDR=%.1f°, MUSIC=%.1f°\n', ...
        i, fc, DOA_amcmd_CBF(i), DOA_amcmd_MVDR(i), DOA_amcmd_MUSIC(i));
end

%% ========== 第二部分: 未经AMCMD处理的原始信号DOA估计 ==========
fprintf('\n========== 原始信号(未处理)的DOA估计 ==========\n');

% 对原始多通道信号直接进行DOA估计
true_frequencies = [200, 350, 550, 800];
num_sources = length(true_frequencies);

% 构造原始信号的复数快拍矩阵
fprintf('构造原始信号的复数快拍矩阵...\n');
% [修正] 务必使用 .'
X_complex_raw = hilbert(MultiSig').';  % [num_channels x N]

DOA_raw_CBF = zeros(num_sources, 1);
DOA_raw_MVDR = zeros(num_sources, 1); % [重命名]
DOA_raw_MUSIC = zeros(num_sources, 1);

P_cbf_raw = zeros(num_sources, num_scan);
P_mvdr_raw = zeros(num_sources, num_scan); % [重命名]
P_music_raw = zeros(num_sources, num_scan);

% 对每个真实频率分量进行DOA估计
for i = 1:num_sources
    fc = true_frequencies(i);
    
    R = (X_complex_raw * X_complex_raw') / size(X_complex_raw, 2);
    
    scan_a = zeros(num_channels, num_scan);
    for kk = 1:num_scan
        scan_a(:, kk) = exp(-1j * 2*pi * fc/c * d * (0:num_channels-1)' * sind(theta_scan(kk)));
    end
    
    % CBF
    P_cbf_raw(i, :) = DOA_CBF(scan_a, R);
    [~, idx_cbf] = max(P_cbf_raw(i, :));
    DOA_raw_CBF(i) = theta_scan(idx_cbf);
    
    % MVDR (原Capon)
    P_mvdr_raw(i, :) = DOA_MVDR(scan_a, R); % [调用 DOA_MVDR]
    [~, idx_mvdr] = max(P_mvdr_raw(i, :));
    DOA_raw_MVDR(i) = theta_scan(idx_mvdr);
    
    % MUSIC
    [V, D] = eig(R);
    [~, idx] = sort(diag(D), 'descend');
    U = V(:, idx);
    P_music_raw(i, :) = DOA_MUSIC(U, num_sources, scan_a);
    [~, idx_music] = max(P_music_raw(i, :));
    DOA_raw_MUSIC(i) = theta_scan(idx_music);
    
    fprintf('频率%d (%.0f Hz): CBF=%.1f°, MVDR=%.1f°, MUSIC=%.1f°\n', ...
        i, fc, DOA_raw_CBF(i), DOA_raw_MVDR(i), DOA_raw_MUSIC(i));
end

%% ========== 第三部分: 绘制对比结果 ==========
fprintf('\n========== 绘制对比结果 ==========\n');

% 图1: CBF算法对比
figure('Position', [50 100 1600 500]);
sgtitle('CBF算法: AMCMD处理前后对比', 'FontSize', 16, 'FontWeight', 'bold');

% 子图1: AMCMD处理后
subplot(1, 3, 1)
for i = 1:k
    plot(theta_scan, 10*log10(P_cbf_amcmd(i, :)), 'LineWidth', 2, ...
        'DisplayName', sprintf('模态%d (%.0fHz)', i, mean(IFest_all{i})));
    hold on;
end
if exist('doa', 'var')
    for kk = 1:length(doa)
        xline(doa(kk), '--r', 'LineWidth', 1.5, 'HandleVisibility', 'off');
    end
end
xlabel('方位角 (°)', 'FontSize', 12);
ylabel('归一化空间谱 (dB)', 'FontSize', 12);
title('AMCMD处理后 - CBF', 'FontSize', 14);
legend('Location', 'best');
grid on;
xlim([-90 90]);

% 子图2: 原始信号
subplot(1, 3, 2)
for i = 1:num_sources
    plot(theta_scan, 10*log10(P_cbf_raw(i, :)), 'LineWidth', 2, ...
        'DisplayName', sprintf('频率%.0fHz', true_frequencies(i)));
    hold on;
end
if exist('doa', 'var')
    for kk = 1:length(doa)
        xline(doa(kk), '--r', 'LineWidth', 1.5, 'HandleVisibility', 'off');
    end
end
xlabel('方位角 (°)', 'FontSize', 12);
ylabel('归一化空间谱 (dB)', 'FontSize', 12);
title('原始信号(未处理) - CBF', 'FontSize', 14);
legend('Location', 'best');
grid on;
xlim([-90 90]);

% 子图3: DOA估计值对比
subplot(1, 3, 3)
if exist('doa', 'var')
    x_pos = 1:length(doa);
    bar_width = 0.35;
    bar(x_pos - bar_width/2, DOA_amcmd_CBF, bar_width, 'FaceColor', [0.2 0.6 0.9], 'DisplayName', 'AMCMD处理后');
    hold on;
    bar(x_pos + bar_width/2, DOA_raw_CBF, bar_width, 'FaceColor', [0.9 0.4 0.2], 'DisplayName', '原始信号');
    for kk = 1:length(doa)
        yline(doa(kk), '--k', 'LineWidth', 1.5, 'HandleVisibility', 'off');
    end
    xlabel('目标序号', 'FontSize', 12);
    ylabel('估计方位角 (°)', 'FontSize', 12);
    title('CBF估计结果对比', 'FontSize', 14);
    legend('Location', 'best');
    grid on;
    ylim([-90 90]);
end
set(gcf, 'Color', 'w');

% 图2: MVDR算法对比
figure('Position', [50 150 1600 500]);
sgtitle('MVDR算法: AMCMD处理前后对比', 'FontSize', 16, 'FontWeight', 'bold');

% 子图1: AMCMD处理后
subplot(1, 3, 1)
for i = 1:k
    plot(theta_scan, 10*log10(P_mvdr_amcmd(i, :)), 'LineWidth', 2, ...
        'DisplayName', sprintf('模态%d (%.0fHz)', i, mean(IFest_all{i})));
    hold on;
end
if exist('doa', 'var')
    for kk = 1:length(doa)
        xline(doa(kk), '--r', 'LineWidth', 1.5, 'HandleVisibility', 'off');
    end
end
xlabel('方位角 (°)', 'FontSize', 12);
ylabel('归一化空间谱 (dB)', 'FontSize', 12);
title('AMCMD处理后 - MVDR', 'FontSize', 14);
legend('Location', 'best');
grid on;
xlim([-90 90]);

% 子图2: 原始信号
subplot(1, 3, 2)
for i = 1:num_sources
    plot(theta_scan, 10*log10(P_mvdr_raw(i, :)), 'LineWidth', 2, ...
        'DisplayName', sprintf('频率%.0fHz', true_frequencies(i)));
    hold on;
end
if exist('doa', 'var')
    for kk = 1:length(doa)
        xline(doa(kk), '--r', 'LineWidth', 1.5, 'HandleVisibility', 'off');
    end
end
xlabel('方位角 (°)', 'FontSize', 12);
ylabel('归一化空间谱 (dB)', 'FontSize', 12);
title('原始信号(未处理) - MVDR', 'FontSize', 14);
legend('Location', 'best');
grid on;
xlim([-90 90]);

% 子图3: DOA估计值对比
subplot(1, 3, 3)
if exist('doa', 'var')
    bar(x_pos - bar_width/2, DOA_amcmd_MVDR, bar_width, 'FaceColor', [0.2 0.6 0.9], 'DisplayName', 'AMCMD处理后');
    hold on;
    bar(x_pos + bar_width/2, DOA_raw_MVDR, bar_width, 'FaceColor', [0.9 0.4 0.2], 'DisplayName', '原始信号');
    for kk = 1:length(doa)
        yline(doa(kk), '--k', 'LineWidth', 1.5, 'HandleVisibility', 'off');
    end
    xlabel('目标序号', 'FontSize', 12);
    ylabel('估计方位角 (°)', 'FontSize', 12);
    title('MVDR估计结果对比', 'FontSize', 14);
    legend('Location', 'best');
    grid on;
    ylim([-90 90]);
end
set(gcf, 'Color', 'w');

% 图3: MUSIC算法对比
figure('Position', [50 200 1600 500]);
sgtitle('MUSIC算法: AMCMD处理前后对比', 'FontSize', 16, 'FontWeight', 'bold');

% 子图1: AMCMD处理后
subplot(1, 3, 1)
for i = 1:k
    plot(theta_scan, 10*log10(P_music_amcmd(i, :)), 'LineWidth', 2, ...
        'DisplayName', sprintf('模态%d (%.0fHz)', i, mean(IFest_all{i})));
    hold on;
end
if exist('doa', 'var')
    for kk = 1:length(doa)
        xline(doa(kk), '--r', 'LineWidth', 1.5, 'HandleVisibility', 'off');
    end
end
xlabel('方位角 (°)', 'FontSize', 12);
ylabel('归一化空间谱 (dB)', 'FontSize', 12);
title('AMCMD处理后 - MUSIC', 'FontSize', 14);
legend('Location', 'best');
grid on;
xlim([-90 90]);

% 子图2: 原始信号
subplot(1, 3, 2)
for i = 1:num_sources
    plot(theta_scan, 10*log10(P_music_raw(i, :)), 'LineWidth', 2, ...
        'DisplayName', sprintf('频率%.0fHz', true_frequencies(i)));
    hold on;
end
if exist('doa', 'var')
    for kk = 1:length(doa)
        xline(doa(kk), '--r', 'LineWidth', 1.5, 'HandleVisibility', 'off');
    end
end
xlabel('方位角 (°)', 'FontSize', 12);
ylabel('归一化空间谱 (dB)', 'FontSize', 12);
title('原始信号(未处理) - MUSIC', 'FontSize', 14);
legend('Location', 'best');
grid on;
xlim([-90 90]);

% 子图3: DOA估计值对比
subplot(1, 3, 3)
if exist('doa', 'var')
    bar(x_pos - bar_width/2, DOA_amcmd_MUSIC, bar_width, 'FaceColor', [0.2 0.6 0.9], 'DisplayName', 'AMCMD处理后');
    hold on;
    bar(x_pos + bar_width/2, DOA_raw_MUSIC, bar_width, 'FaceColor', [0.9 0.4 0.2], 'DisplayName', '原始信号');
    for kk = 1:length(doa)
        yline(doa(kk), '--k', 'LineWidth', 1.5, 'HandleVisibility', 'off');
    end
    xlabel('目标序号', 'FontSize', 12);
    ylabel('估计方位角 (°)', 'FontSize', 12);
    title('MUSIC估计结果对比', 'FontSize', 14);
    legend('Location', 'best');
    grid on;
    ylim([-90 90]);
end
set(gcf, 'Color', 'w');


%% ==========================================================================================================================
