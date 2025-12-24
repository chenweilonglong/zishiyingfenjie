%%%%%%%%% AMCMD vs ISSM (宽带非相干子空间) 对比脚本 %%%%%%%%%%%%%%
% 包含：方位历程图 + 宽带ISSM算法实现 + 误差对比
clc
clear
close all

%% 1. 加载数据与参数设置
load('AMCMD_results.mat');
fprintf('已加载数据: %d个阵元, %d个模态\n', num_channels, k);

theta_scan = -90:0.1:90;  % 高精度扫描
num_scan = length(theta_scan);
true_doa = [1, 25, 36, 49]; % 真实DOA

%% ==============================================================
%% 第一部分: AMCMD处理后的 DOA (含方位历程)
%% ==============================================================
fprintf('\n========== 1. AMCMD处理: 静态DOA + 方位历程 ==========\n');

% 1.1 构造复数数据 (修正转置符号)
X_amcmd = cell(1, k);
fc_est = zeros(k, 1);
for i = 1:k
    X_amcmd{i} = hilbert(sest_all{i}').';
    
    % FFT 测频 (使用全长数据)
    L = size(X_amcmd{i}, 2);
    f_axis = (0:L-1)*(SampFreq/L);
    Spec = abs(fft(sest_all{i}(1,:))); 
    [~, idx] = max(Spec(1:floor(L/2)));
    fc_est(i) = f_axis(idx);
end

% 1.2 静态 MUSIC (带对角加载)
P_music_amcmd = zeros(k, num_scan);
DOA_amcmd = zeros(k, 1);

for i = 1:k
    R = (X_amcmd{i} * X_amcmd{i}') / size(X_amcmd{i}, 2);
    R = R + 1e-5 * trace(R)/num_channels * eye(num_channels); % 对角加载
    
    scan_a = zeros(num_channels, num_scan);
    for kk = 1:num_scan
        scan_a(:, kk) = exp(-1j * 2*pi * fc_est(i)/c * d * (0:num_channels-1)' * sind(theta_scan(kk)));
    end
    
    [V, D] = eig(R);
    [~, idx] = sort(diag(D), 'descend');
    U = V(:, idx);
    P_music_amcmd(i, :) = DOA_MUSIC(U, 1, scan_a);
    [~, peak_idx] = max(P_music_amcmd(i, :));
    DOA_amcmd(i) = theta_scan(peak_idx);
    
    fprintf('  模态%d (%.1f Hz): MUSIC = %.1f°\n', i, fc_est(i), DOA_amcmd(i));
end

% 1.3 方位历程 (Time-Varying DOA)
fprintf('  计算AMCMD方位历程...\n');
win_len = 200; % 0.1秒窗口
win_step = 50; 
n_wins = floor((size(MultiSig, 2) - win_len)/win_step) + 1;
t_axis = ((0:n_wins-1)*win_step + win_len/2) / SampFreq;

DOA_traj_amcmd = zeros(k, n_wins);

for i = 1:k
    fc = fc_est(i);
    % 预计算该频率的导向矢量 (加速)
    scan_a = zeros(num_channels, num_scan);
    for kk = 1:num_scan
        scan_a(:, kk) = exp(-1j * 2*pi * fc/c * d * (0:num_channels-1)' * sind(theta_scan(kk)));
    end
    
    for w = 1:n_wins
        idx_start = (w-1)*win_step + 1;
        idx_end = idx_start + win_len - 1;
        X_win = X_amcmd{i}(:, idx_start:idx_end);
        
        R = X_win * X_win' / win_len;
        R = R + 1e-4 * trace(R)/num_channels * eye(num_channels); % 动态加载
        
        [V, D] = eig(R);
        [~, sort_idx] = sort(diag(D), 'descend');
        P_win = DOA_MUSIC(V(:, sort_idx), 1, scan_a);
        [~, max_idx] = max(P_win);
        DOA_traj_amcmd(i, w) = theta_scan(max_idx);
    end
end

%% ==============================================================
%% 第二部分: 原始信号宽带 ISSM (非相干子空间方法)
%% ==============================================================
fprintf('\n========== 2. 原始信号 ISSM 处理 (宽带MUSIC) ==========\n');

% 2.1 STFT 参数设置
nfft = 512;
overlap = 256;
% 关注频率范围 (覆盖 200-800Hz)
freq_idx = find(linspace(0, SampFreq/2, nfft/2+1) >= 150 & ...
                linspace(0, SampFreq/2, nfft/2+1) <= 850);
freqs_issm = linspace(0, SampFreq/2, nfft/2+1);
freqs_issm = freqs_issm(freq_idx);

% 2.2 静态 ISSM
P_issm_accum = zeros(1, num_scan); % 累加谱

% 对每个通道做 STFT
% X_stft 维度: [freq x time x channels]
X_stft = zeros(length(freq_idx), n_wins, num_channels); % 简化对齐时间轴
% 重新计算STFT以匹配时间轴略显复杂，这里使用简单的分段FFT循环
% 为了公平对比，我们遍历所有频点，对每个频点计算R并累加MUSIC谱

fprintf('  频域积分中 (共%d个频点)...\n', length(freq_idx));
for f_i = 1:length(freq_idx)
    f_curr = freqs_issm(f_i);
    bin_idx = freq_idx(f_i);
    
    % 提取该频率下所有时间段的快拍
    % 使用 spectrogram 提取该频点的时频数据
    X_f = zeros(num_channels, n_wins); 
    for ch = 1:num_channels
        [s, ~, ~] = spectrogram(MultiSig(ch,:), win_len, win_len-win_step, nfft, SampFreq);
        % s 维度 [freq x time], 我们需要确保列数一致，这里做个简单截断或补零
        len_min = min(size(s,2), n_wins);
        X_f(ch, 1:len_min) = s(bin_idx, 1:len_min);
    end
    
    % 计算该频率的协方差矩阵 (基于所有时间段的平均)
    R_f = (X_f * X_f') / size(X_f, 2);
    R_f = R_f + 1e-5 * trace(R_f)/num_channels * eye(num_channels); % 加载
    
    % 导向矢量
    scan_a_f = zeros(num_channels, num_scan);
    for kk = 1:num_scan
        scan_a_f(:, kk) = exp(-1j * 2*pi * f_curr/c * d * (0:num_channels-1)' * sind(theta_scan(kk)));
    end
    
    % MUSIC (假设有4个源，因为是宽带混合)
    % 注意：ISSM在单个频点可能只看到1个源(如200Hz只对应源1)，也可能看到多个
    % 这里设为 1 或 4 均可，设为 1 更稳健，依靠叠加出峰
    [V, D] = eig(R_f);
    [~, sort_idx] = sort(diag(D), 'descend');
    % 技巧：窄带频点往往秩为1(只有一个源在该频率)，所以信号子空间设为1
    P_k = DOA_MUSIC(V(:, sort_idx), 1, scan_a_f); 
    
    % 非相干累加
    P_issm_accum = P_issm_accum + P_k;
end
P_issm_norm = P_issm_accum / max(P_issm_accum); % 归一化

% 2.3 ISSM 方位历程 (Time-Varying ISSM)
% 这计算量巨大，我们简化为：对每个时间窗口，对所有关注频点做MUSIC并平均
fprintf('  计算ISSM方位历程 (可能较慢)...\n');
DOA_traj_issm = zeros(n_wins, 4); % 存储前4个峰值

for w = 1:n_wins
    P_win_accum = zeros(1, num_scan);
    
    % 提取当前窗口的时域数据
    idx_start = (w-1)*win_step + 1;
    idx_end = idx_start + win_len - 1;
    sig_win = MultiSig(:, idx_start:idx_end);
    
    % 对该窗口做FFT
    Sig_fft = fft(sig_win, nfft, 2); 
    
    for f_i = 1:length(freq_idx)
        bin = freq_idx(f_i);
        f_c = freqs_issm(f_i);
        
        X_snapshot = Sig_fft(:, bin); % [10 x 1] 单快拍
        R = X_snapshot * X_snapshot'; % 秩1矩阵
        R = R + 1e-4 * trace(R) * eye(num_channels); % 必须加载
        
        % 导向矢量
        scan_a = exp(-1j * 2*pi * f_c/c * d * (0:num_channels-1)' * sind(theta_scan));
        
        % CBF (单快拍下CBF比MUSIC稳) 或者 MUSIC
        % 这里用 Capon 也就是 MVDR，因为它介于两者之间
        P_bin = DOA_MVDR(scan_a, R);
        P_win_accum = P_win_accum + P_bin;
    end
    
    % 找峰值
    [~, locs] = findpeaks(P_win_accum, 'SortStr', 'descend', 'NPeaks', 4);
    peaks = theta_scan(locs);
    % 补齐
    if length(peaks) < 4, peaks = [peaks, nan(1, 4-length(peaks))]; end
    DOA_traj_issm(w, :) = sort(peaks);
end

%% ==============================================================
%% 第三部分: 绘图对比
%% ==============================================================

% 1. 空间谱对比 (AMCMD vs ISSM)
figure('Position', [100 100 1000 600]);
subplot(2,1,1);
% 绘制AMCMD的合成谱(为了直观，把4个模态的谱叠加显示)
P_amcmd_sum = sum(P_music_amcmd, 1);
P_amcmd_sum = P_amcmd_sum / max(P_amcmd_sum);
plot(theta_scan, 10*log10(P_amcmd_sum), 'b-', 'LineWidth', 2); 
hold on;
xline(true_doa, '--r', 'LineWidth', 1.5);
title('AMCMD 处理后合成 MUSIC 谱 (解耦清晰)');
ylabel('归一化谱 (dB)'); grid on; xlim([-90 90]);
legend('AMCMD合成谱', '真实DOA');

subplot(2,1,2);
plot(theta_scan, 10*log10(P_issm_norm), 'k-', 'LineWidth', 2);
hold on;
xline(true_doa, '--r', 'LineWidth', 1.5);
title('原始信号 ISSM (宽带非相干) 谱 (可能模糊或有伪峰)');
ylabel('归一化谱 (dB)'); xlabel('方位角 (°)'); grid on; xlim([-90 90]);
legend('ISSM宽带谱', '真实DOA');

% 2. 方位历程图对比
figure('Position', [150 150 1200 500]);

% AMCMD 轨迹
subplot(1,2,1);
colors = lines(4);
for i = 1:k
    plot(t_axis, DOA_traj_amcmd(i, :), '.-', 'Color', colors(i,:), 'LineWidth', 1.5, 'MarkerSize', 8);
    hold on;
end
for d = true_doa
    yline(d, '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.5);
end
title('AMCMD 方位历程图 (稳定跟踪)');
xlabel('时间 (s)'); ylabel('角度 (°)');
grid on; ylim([-10 60]);
legend('模态1', '模态2', '模态3', '模态4', '真实值');

% ISSM 轨迹
subplot(1,2,2);
plot(t_axis, DOA_traj_issm, 'k.', 'MarkerSize', 5); 
hold on;
for d = true_doa
    yline(d, '--', 'Color', 'r', 'LineWidth', 2);
end
title('原始信号 ISSM 方位历程 (杂乱/多峰)');
xlabel('时间 (s)'); ylabel('角度 (°)');
grid on; ylim([-10 60]);

fprintf('\n运行完成。请对比 Figure 1 (谱峰锐度) 和 Figure 2 (跟踪稳定性)。\n');