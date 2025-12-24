%%%%%%%%% 方法三：基于STFT的高能量时频点筛选DOA估计 %%%%%%%%%%%%%%
% 原理：只利用时频图上能量超过阈值的点构造导向矢量进行非相干累加
clc; clear; close all;

%% 1. 加载与设置 (保持与您的一致)
load('AMCMD_results.mat'); % 获取 MultiSig, SampFreq, c, d, doa等
theta_scan = -90:0.1:90;   % 扫描角度
num_scan = length(theta_scan);
num_sources = 4;

%% 2. STFT 时频变换
fprintf('正在计算 STFT 时频分布...\n');
% 设置 STFT 参数
window_len = 256;    % 窗口长度 (时间分辨率)
noverlap = 128;      % 重叠长度
nfft = 512;          % FFT 点数 (频率分辨率)

% 存储所有通道的 STFT 结果
% 维度: [频率点数 x 时间点数 x 通道数]
% 我们先算第一个通道来确定尺寸
[S_ref, F, T] = spectrogram(MultiSig(1,:), window_len, noverlap, nfft, SampFreq);
[n_freqs, n_times] = size(S_ref);
STFT_data = zeros(n_freqs, n_times, num_channels);

for ch = 1:num_channels
    STFT_data(:,:,ch) = spectrogram(MultiSig(ch,:), window_len, noverlap, nfft, SampFreq);
end

%% 3. 筛选高能量时频点 (TF-Selection)
fprintf('正在筛选高能量时频点...\n');

% 计算参考通道的能量谱
Energy_Map = abs(STFT_data(:,:,1)).^2;
Max_Energy = max(Energy_Map(:));

% 【关键参数】能量阈值
% 只选取能量大于最大值 5% 的点（这些点认为是信号，其他是噪声）
threshold = 0.05 * Max_Energy; 
[row_idx, col_idx] = find(Energy_Map > threshold);

num_selected = length(row_idx);
fprintf('共筛选出 %d 个高信噪比时频点 (占比 %.2f%%)\n', ...
    num_selected, (num_selected/numel(Energy_Map))*100);

% 可视化筛选结果 (可选)
figure;
imagesc(T, F, 10*log10(Energy_Map)); axis xy; colormap jet; colorbar;
hold on;
plot(T(col_idx), F(row_idx), 'k.', 'MarkerSize', 1);
title('STFT时频图与筛选点 (黑点)');
xlabel('时间 (s)'); ylabel('频率 (Hz)');

%% 4. 针对筛选点的 DOA 估计 (累加空间谱)
fprintf('正在进行 TF-DOA 空间谱累加...\n');

P_tf_accum = zeros(1, num_scan); % 初始化累加谱

% 遍历每一个选中的高能量点
for k = 1:num_selected
    f_curr = F(row_idx(k)); % 当前点的频率
    
    % 提取该时频点上的所有通道数据 (单快拍数据 vector)
    % squeeze 也就是取出了一个 10x1 的向量 [x1, x2, ..., x10].'
    x_tf = squeeze(STFT_data(row_idx(k), col_idx(k), :));
    
    % 构造该频率对应的导向矢量
    % 注意：这里频率 f_curr 是动态变化的！这就是它比固定频率强的原因
    scan_a = exp(1j * 2*pi * f_curr/c * d * (0:num_channels-1)' * sind(theta_scan));
    
    % 计算该点的空间谱贡献
    % 这里使用 CBF (常规波束形成) 即可，因为单点单快拍无法求逆做 MVDR/MUSIC
    % P = |a^H * x|^2
    P_inst = abs(scan_a' * x_tf).^2;
    
    % 累加到总谱中
    P_tf_accum = P_tf_accum + P_inst.'; 
end

% 归一化
P_tf_final = P_tf_accum / max(P_tf_accum);

%% 5. 找峰值与绘图
[~, locs] = findpeaks(P_tf_final, 'SortStr', 'descend', 'NPeaks', num_sources);
DOA_tf_est = sort(theta_scan(locs));

fprintf('\n========== 方法三 (TF-DOA) 结果 ==========\n');
fprintf('真实 DOA: '); fprintf('%.1f° ', sort(doa)); fprintf('\n');
fprintf('估计 DOA: '); fprintf('%.1f° ', DOA_tf_est); fprintf('\n');

% 计算误差
if length(DOA_tf_est) < 4
    DOA_tf_est = [DOA_tf_est, 90*ones(1, 4-length(DOA_tf_est))]; % 补齐
end
err_tf = mean(abs(DOA_tf_est - sort(doa)));
fprintf('平均误差: %.2f°\n', err_tf);

% 绘图
figure;
plot(theta_scan, 10*log10(P_tf_final), 'LineWidth', 2, 'Color', [0.4 0.2 0.6]);
hold on;
for k = 1:length(doa)
    xline(doa(k), '--r', 'LineWidth', 1.5);
end
title('方法三: STFT时频筛选 DOA 估计谱');
xlabel('方位角 (°)'); ylabel('归一化谱 (dB)');
grid on; xlim([-90 90]);
legend('TF-DOA谱', '真实方向');