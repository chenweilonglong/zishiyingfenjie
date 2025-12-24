% 验证AMCMD的模态对齐特性和多通道分解性能 时频脊线+零相位
clc
clear
close all

%% 参数设置
SampFreq = 2000;
t = 0:1/SampFreq:2;
num_channels = 3;  % 通道数

%% 生成多通道信号
% 4个模态的真实瞬时频率(所有通道共享)
IF1 = 200 - 25*sin(50*pi*t); 
IF2 = 350 - 20*sin(40*pi*t); 
IF3 = 550 - 40*sin(80*pi*t); 
IF4 = 800 - 15*sin(30*pi*t);

% 为每个通道生成不同振幅的信号分量
% 通道1: 标准振幅
Sig1_ch1 = exp(-0.3*t).*cos(2*pi*(200*t + 1/2/pi*cos(2*pi*25*t)));
Sig2_ch1 = exp(-0.6*t).*cos(2*pi*(350*t + 1/2/pi*cos(2*pi*20*t)));
Sig3_ch1 = exp(-0.35*t).*cos(2*pi*(550*t + 1/2/pi*cos(2*pi*40*t)));
Sig4_ch1 = exp(-0.5*t).*cos(2*pi*(800*t + 1/2/pi*cos(2*pi*15*t)));

% 通道2: 不同振幅系数
Sig1_ch2 = 1.5*exp(-0.3*t).*cos(2*pi*(200*t + 1/2/pi*cos(2*pi*25*t))+pi/8);
Sig2_ch2 = 0.8*exp(-0.6*t).*cos(2*pi*(350*t + 1/2/pi*cos(2*pi*20*t))+pi/6);
Sig3_ch2 = 1.2*exp(-0.35*t).*cos(2*pi*(550*t + 1/2/pi*cos(2*pi*40*t))+pi/4);
Sig4_ch2 = 0.6*exp(-0.5*t).*cos(2*pi*(800*t + 1/2/pi*cos(2*pi*15*t))+pi/2);

% 通道3: 不同振幅系数
Sig1_ch3 = 0.7*exp(-0.3*t).*cos(2*pi*(200*t + 1/2/pi*cos(2*pi*25*t))+pi/9);
Sig2_ch3 = 1.3*exp(-0.6*t).*cos(2*pi*(350*t + 1/2/pi*cos(2*pi*20*t))+pi/7);
Sig3_ch3 = 0.9*exp(-0.35*t).*cos(2*pi*(550*t + 1/2/pi*cos(2*pi*40*t))+pi/5);
Sig4_ch3 = 1.1*exp(-0.5*t).*cos(2*pi*(800*t + 1/2/pi*cos(2*pi*15*t))+pi/3);

true_components = zeros(4, num_channels, length(t));
true_components(1,1,:) = Sig1_ch1; true_components(1,2,:) = Sig1_ch2; true_components(1,3,:) = Sig1_ch3;
true_components(2,1,:) = Sig2_ch1; true_components(2,2,:) = Sig2_ch2; true_components(2,3,:) = Sig2_ch3;
true_components(3,1,:) = Sig3_ch1; true_components(3,2,:) = Sig3_ch2; true_components(3,3,:) = Sig3_ch3;
true_components(4,1,:) = Sig4_ch1; true_components(4,2,:) = Sig4_ch2; true_components(4,3,:) = Sig4_ch3;

% 合成多通道信号 [3 × N]
MultiSig = zeros(num_channels, length(t));
MultiSig(1,:) = Sig1_ch1 + Sig2_ch1 + Sig3_ch1 + Sig4_ch1;
MultiSig(2,:) = Sig1_ch2 + Sig2_ch2 + Sig3_ch2 + Sig4_ch2;
MultiSig(3,:) = Sig1_ch3 + Sig2_ch3 + Sig3_ch3 + Sig4_ch3;

%% 绘制原始多通道信号
figure('Position',[20 100 1200 600]);
for ch = 1:num_channels
    subplot(num_channels,1,ch)
    plot(t, MultiSig(ch,:), 'linewidth', 1.5);
    ylabel(['通道' num2str(ch)], 'FontSize', 16);
    if ch == 1
        title('多通道合成信号', 'FontSize', 18);
    end
    if ch == num_channels
        xlabel('时间 (s)', 'FontSize', 16);
    end
    grid on
    set(gca, 'FontSize', 14);
end
set(gcf, 'Color', 'w');

%% 多通道频谱分析
figure('Position',[50 150 1200 600]);
Freqbin = linspace(0, SampFreq/2, floor(length(t)/2));
for ch = 1:num_channels
    Spec = 2*abs(fft(MultiSig(ch,:)))/length(MultiSig(ch,:));
    Spec = Spec(1:floor(end/2));
    
    subplot(num_channels,1,ch)
    plot(Freqbin, Spec, 'linewidth', 1.5);
    ylabel(['通道' num2str(ch)], 'FontSize', 16);
    xlim([50 500])
    if ch == 1
        title('多通道频谱', 'FontSize', 18);
    end
    if ch == num_channels
        xlabel('频率 (Hz)', 'FontSize', 16);
    end
    grid on
    set(gca, 'FontSize', 14);
end
set(gcf, 'Color', 'w');

%% AMCMD参数设置
alpha0 = 2e-4;  % 带宽控制参数 
beta = 5e-6;   % IF平滑参数
tol = 1e-8;     % 收敛容差

% --- 迭代控制参数 ---
k_max = 10;  % 最大分解模态数
corr_threshold = 0.9;  % 整体相关系数停止阈值
delta = 20; % 时频脊线搜索参数

%% ============ 3. 改进的AMCMD迭代分解流程 ============
% 初始化
residue = MultiSig;
recon = zeros(size(MultiSig));

% 使用元胞数组动态存储结果
sest_all = {}; 
IFest_all = {};
IAest_all = {};

fprintf('\n开始AMCMD迭代分解 (时频脊线 + 相关系数停止)...\n');
for i = 1:k_max
    % 1. 对参考通道(通道1)的残差信号计算时频脊线，作为所有通道的联合初始IF
    %    确保残差信号是行向量输入给STFT
    [TFSpec, f] = STFT(residue(1,:)', SampFreq, 3120, 256);
    index1 = findridges(TFSpec, delta);
    iniIF = curvesmooth(f(index1), beta);
    
    fprintf('第%d次迭代: 初始IF中心频率约为 %.2f Hz\n', i, mean(iniIF));
    
    % 2. 调用多通道AMCMD函数进行分解
    [IFest, IAest, sest, ~] = AMCMD(residue, SampFreq, iniIF, alpha0, beta, tol);

    % 3. 动态存储该模态的分解结果
    sest_all{i} = sest;
    IFest_all{i} = IFest;
    IAest_all{i} = IAest;
    
    % 4. 更新残差信号和重构信号
    residue = residue - sest;
    recon = recon + sest;

    % 5. 计算并检查总体相关系数作为停止准则
    %    使用(:)将矩阵展平为向量，计算所有通道的总体相关性
    corr_coef = corr(MultiSig(:), recon(:));
    fprintf('  -> 总体相关系数: %.4f\n', corr_coef);
    
    if corr_coef >= corr_threshold
        fprintf('\n达到收敛阈值 (%.2f)，停止分解。共提取了 %d 个分量。\n', corr_threshold, i);
        break;
    end
end

if i == k_max
    fprintf('\n达到最大分解数 (%d)，停止分解。\n', k_max);
end

num_components_est = i; % 实际提取的分量数
final_residue = residue;

fprintf('最终残差能量比: %.4f%%\n', 100 * sum(final_residue(:).^2) / sum(MultiSig(:).^2));

%% ============ 4. 动态分量匹配与排序 (替换为这个版本) ============
fprintf('\n开始动态分量匹配...\n');
num_components_true = size(true_components, 1);

% 将估计分量从元胞数组整理到矩阵中，便于计算
estimated_components = zeros(num_components_est, num_channels, length(t));
for i = 1:num_components_est
    estimated_components(i,:,:) = sest_all{i};
end

% 计算相关性矩阵
correlation_matrix = zeros(num_components_est, num_components_true);
for i = 1:num_components_est
    for j = 1:num_components_true
        corr_sum = 0;
        for ch = 1:num_channels
            est_sig = squeeze(estimated_components(i,ch,:));
            true_sig = squeeze(true_components(j,ch,:));
            corr_sum = corr_sum + corr(est_sig, true_sig);
        end
        correlation_matrix(i,j) = corr_sum / num_channels;
    end
end

% 找到最佳匹配
matched_pairs = zeros(1,num_components_est);
used_true = zeros(1,num_components_true);
for i = 1:num_components_est
    [~, best_match] = max(correlation_matrix(i,:) .* (1-used_true));
    matched_pairs(i) = best_match;
    used_true(best_match) = 1;
end

% 创建排序后的元胞数组
sest_sorted = cell(1,num_components_true);
IFest_sorted = cell(1,num_components_true);
IAest_sorted = cell(1,num_components_true);

fprintf('\n匹配结果:\n');
for i = 1:num_components_est
    true_idx = matched_pairs(i);
    IFest_sorted{true_idx} = IFest_all{i};
    sest_sorted{true_idx} = sest_all{i};
    IAest_sorted{true_idx} = IAest_all{i};
    fprintf('估计模态%d ←→ 真实模态%d (平均相关性: %.4f)\n', ...
            i, true_idx, correlation_matrix(i, true_idx));
end

%% ============ 5. 性能评估与可视化 (替换为这个版本) ============
% 此部分代码现在可以安全地处理任意数量的匹配结果

% --- 真实IF定义 ---
IF1 = 200 - 25*sin(50*pi*t); 
IF2 = 350 - 20*sin(40*pi*t); 
IF3 = 550 - 40*sin(80*pi*t); 
IF4 = 800 - 15*sin(30*pi*t);
true_IFs = {IF1, IF2, IF3, IF4};

% --- 联合IF估计对比 ---
figure('Position',[100 200 1200 800]);
set(gcf, 'Color', 'w');
for mode = 1:num_components_true
    if ~isempty(IFest_sorted{mode})
        subplot(2,2,mode)
        plot(t, true_IFs{mode}, 'k-', 'linewidth', 2.5, 'DisplayName', '真实IF');
        hold on
        plot(t, IFest_sorted{mode}, 'r--', 'linewidth', 1.5, 'DisplayName', 'AMCMD估计IF');
        xlabel('时间 (s)'); ylabel('频率 (Hz)');
        title(sprintf('模态%d 联合IF估计', mode));
        legend; grid on; set(gca, 'FontSize', 12);
        rmse_val = sqrt(mean((IFest_sorted{mode} - true_IFs{mode}).^2));
        text(0.05, 0.9, sprintf('RMSE: %.2f Hz', rmse_val), ...
             'Units', 'normalized', 'FontSize', 12, 'BackgroundColor', 'w');
    end
end
sgtitle('联合瞬时频率(IF)估计性能', 'FontSize', 16, 'FontWeight', 'bold');


% --- 重构信号对比 ---
figure('Position',[150 250 1400 900]);
set(gcf, 'Color', 'w');
for mode = 1:num_components_true
    if ~isempty(sest_sorted{mode})
        for ch = 1:num_channels
            subplot(num_components_true, num_channels, (mode-1)*num_channels + ch)
            true_sig = squeeze(true_components(mode, ch, :));
            est_sig = sest_sorted{mode}(ch,:);
            plot(t, true_sig, 'k-', 'linewidth', 1);
            hold on
            plot(t, est_sig, 'r--', 'linewidth', 1);
            if ch == 1, ylabel(sprintf('M%d', mode), 'FontSize', 12); end
            if mode == 1, title(sprintf('通道%d', ch), 'FontSize', 14); end
            if mode == num_components_true, xlabel('时间 (s)'); end
            grid on;
        end
    end
end
sgtitle('多通道信号重构对比 (黑色:真实, 红色虚线:AMCMD重构)', 'FontSize', 16);

% ... (如果您需要SNR和相位分析，也可以从之前的脚本中复制过来，它们同样是动态的) ...
%%
fprintf('\n========== FFT相位分析 ==========\n');
%% 对原始多通道合成信号进行FFT相位分析
%相位是信号在频域中各个频率成分的相对时间偏移量
fprintf('\n=== 原始多通道合成信号的FFT相位分析 ===\n');

target_freqs = [200, 350, 550, 800]; % 4个模态的中心频率

for ch = 1:num_channels
    fprintf('\n--- 通道%d ---\n', ch);
    
    N = length(MultiSig(ch,:));
    X = fft(MultiSig(ch,:));
    
    % 取单边频谱
    X_single = X(1:floor(N/2)+1);
    f_single = (0:floor(N/2))*SampFreq/N;
    
    % 相位
    phase_single = angle(X_single);
    
    % 显示主要频率成分的相位
    for i = 1:length(target_freqs)
        [~, idx] = min(abs(f_single - target_freqs(i)));
        fprintf('%dHz成分的相位: %.4f 弧度 (%.2f°)\n', ...
                target_freqs(i), phase_single(idx), rad2deg(phase_single(idx)));
    end
end

%%
fprintf('\n=== AMCMD分解后多通道信号的FFT相位分析 ===\n');

% 模态到频率的映射(根据匹配结果)
mode_to_freq = zeros(1,4);
for i = 1:4
    true_idx = matched_pairs(i);
    mode_to_freq(true_idx) = target_freqs(true_idx);
end

for mode = 1:4
    fprintf('\n--- 模态%d (中心频率约 %dHz) ---\n', mode, round(mean(true_IFs{mode})));
    
    sest_current = sest_sorted{mode};
    target_freq = round(mean(true_IFs{mode}));
    
    for ch = 1:num_channels
        N = length(sest_current(ch,:));
        X = fft(sest_current(ch,:));
        X_single = X(1:floor(N/2)+1);
        f_single = (0:floor(N/2))*SampFreq/N;
        phase_single = angle(X_single);
        
        [~, idx] = min(abs(f_single - target_freq));
        fprintf('  通道%d: %.4f 弧度 (%.2f°)\n', ...
                ch, phase_single(idx), rad2deg(phase_single(idx)));
    end
end

%%
fprintf('\n=== 相位保持性验证 ===\n');
fprintf('(对比原始信号分量与AMCMD重构分量的相位差异)\n');

% 真实信号分量的FFT相位
true_phases = zeros(4, num_channels, floor(length(t)/2)+1);
for mode = 1:4
    for ch = 1:num_channels
        true_sig = squeeze(true_components(mode, ch, :));
        X = fft(true_sig);
        X_single = X(1:floor(length(X)/2)+1);
        true_phases(mode, ch, :) = angle(X_single);
    end
end

% AMCMD重构信号的FFT相位
est_phases = zeros(4, num_channels, floor(length(t)/2)+1);
for mode = 1:4
    sest_current = sest_sorted{mode};
    for ch = 1:num_channels
        X = fft(sest_current(ch,:));
        X_single = X(1:floor(length(X)/2)+1);
        est_phases(mode, ch, :) = angle(X_single);
    end
end

% 计算主频处的相位差
f_single = (0:floor(length(t)/2))*SampFreq/length(t);

fprintf('\n各模态主频处的相位对比:\n');
fprintf('模态  频率(Hz)  通道  原始相位(°)  重构相位(°)  相位差(°)\n');
fprintf('----------------------------------------------------------\n');

for mode = 1:4
    target_freq = round(mean(true_IFs{mode}));
    [~, freq_idx] = min(abs(f_single - target_freq));
    
    for ch = 1:num_channels
        true_phase_val = squeeze(true_phases(mode, ch, freq_idx));
        est_phase_val = squeeze(est_phases(mode, ch, freq_idx));
        phase_diff = rad2deg(angdiff(est_phase_val, true_phase_val));
        
        fprintf('%2d    %4d      %d      %7.2f       %7.2f      %6.2f\n', ...
                mode, target_freq, ch, ...
                rad2deg(true_phase_val), rad2deg(est_phase_val), phase_diff);
    end
end

%% 绘制相位对比图
figure('Position',[200 300 1400 900]);
set(gcf, 'Color', 'w');

for mode = 1:4
    target_freq = round(mean(true_IFs{mode}));
    [~, freq_idx] = min(abs(f_single - target_freq));
    
    for ch = 1:num_channels
        subplot(4, num_channels, (mode-1)*num_channels + ch)
        
        % 绘制频率-相位曲线的局部区域
        freq_range = (target_freq-50):(target_freq+50);
        [~, idx_start] = min(abs(f_single - (target_freq-50)));
        [~, idx_end] = min(abs(f_single - (target_freq+50)));
        
        true_phase_curve = squeeze(true_phases(mode, ch, idx_start:idx_end));
        est_phase_curve = squeeze(est_phases(mode, ch, idx_start:idx_end));
        f_range = f_single(idx_start:idx_end);
        
        plot(f_range, rad2deg(true_phase_curve), 'k-', 'linewidth', 1.5);
        hold on
        plot(f_range, rad2deg(est_phase_curve), 'r--', 'linewidth', 1.5);
        
        % 标记主频点
        plot(target_freq, rad2deg(squeeze(true_phases(mode, ch, freq_idx))), ...
             'ko', 'MarkerSize', 8, 'MarkerFaceColor', 'k');
        plot(target_freq, rad2deg(squeeze(est_phases(mode, ch, freq_idx))), ...
             'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
        
        xlabel('频率 (Hz)', 'FontSize', 10);
        ylabel('相位 (°)', 'FontSize', 10);
        
        if ch == 1
            ylabel(['M' num2str(mode) ' 相位(°)'], 'FontSize', 11);
        end
        if mode == 1
            title(['通道' num2str(ch)], 'FontSize', 12);
        end
        
        grid on
        set(gca, 'FontSize', 9);
        xlim([target_freq-50, target_freq+50]);
        
        if mode == 1 && ch == 1
            legend('原始', 'AMCMD重构', 'Location', 'best', 'FontSize', 8);
        end
    end
end

sgtitle('FFT相位对比 (黑色:原始, 红色虚线:AMCMD重构)', 'FontSize', 16);

%% === 瞬时相位保持性（Hilbert 逐样本） ===
fprintf('\n=== 瞬时相位保持性 (Hilbert) ===\n');

num_modes_true = size(true_components, 1); % =4
inst_phase_true = cell(1, num_modes_true);
inst_phase_est  = cell(1, num_modes_true);
phase_err       = cell(1, num_modes_true);
rmse_phase      = nan(num_modes_true, num_channels);

for mode = 1:num_modes_true
    if mode <= numel(sest_sorted) && ~isempty(sest_sorted{mode})
        est_sig = sest_sorted{mode};              % [num_channels x N]
    else
        est_sig = nan(num_channels, numel(t));    % 若无估计结果，填 NaN
    end
    true_sig = squeeze(true_components(mode, :, :)); % [num_channels x N]

    inst_phase_true{mode} = zeros(num_channels, numel(t));
    inst_phase_est{mode}  = zeros(num_channels, numel(t));
    phase_err{mode}       = nan(num_channels, numel(t));

    for ch = 1:num_channels
        % Hilbert 瞬时相位（unwrap 以去除 2π 跳变）
        ht_true = hilbert(true_sig(ch, :));
        ht_est  = hilbert(est_sig(ch, :));

        phi_true = unwrap(angle(ht_true));
        phi_est  = unwrap(angle(ht_est));

        inst_phase_true{mode}(ch, :) = phi_true;
        inst_phase_est{mode}(ch, :)  = phi_est;

        % 相位误差（wrap 到 [-pi, pi]）
        dphi = angle(exp(1j*(phi_est - phi_true)));
        phase_err{mode}(ch, :) = dphi; %#ok<AGROW>
        rmse_phase(mode, ch)   = sqrt(mean(dphi.^2, 'omitnan'));
    end
end

% 打印 RMSE（弧度）
fprintf('模态 | 通道 | 相位RMSE(rad)\n');
fprintf('--------------------------\n');
for mode = 1:num_modes_true
    for ch = 1:num_channels
        if ~isnan(rmse_phase(mode, ch))
            fprintf(' %d   |  %d   |   %.4f\n', mode, ch, rmse_phase(mode, ch));
        else
            fprintf(' %d   |  %d   |   N/A (no est)\n', mode, ch);
        end
    end
end

% 可选：绘制某个模态的相位轨迹与误差
% 可选：绘制所有模态的相位轨迹与误差
figure('Position',[100 100 1600 900], 'Color','w');
tiledlayout(num_modes_true, 2*num_channels, 'Padding','compact', 'TileSpacing','compact');

for mode = 1:num_modes_true
    if isempty(inst_phase_est{mode}), continue; end
    for ch = 1:num_channels
        % 相位轨迹
        tile_phase = (mode-1)*2*num_channels + 2*(ch-1) + 1;
        nexttile(tile_phase);
        plot(t, inst_phase_true{mode}(ch, :), 'k', 'LineWidth', 1); hold on;
        plot(t, inst_phase_est{mode}(ch, :), 'r--', 'LineWidth', 1);
        grid on; xlabel('Time (s)'); ylabel('Phase (rad)');
        title(sprintf('Mode %d, Ch %d Phase', mode, ch));
        if mode == 1 && ch == 1, legend('True','AMCMD'); end

        % 相位误差
        tile_err = tile_phase + 1;
        nexttile(tile_err);
        plot(t, phase_err{mode}(ch, :), 'b', 'LineWidth', 1);
        grid on; xlabel('Time (s)'); ylabel('Phase err (rad)');
        title('Phase Error');
    end
end

%% ============ 7. 改进版对比分析：误差对比图 ============
% 本节旨在通过绘制误差曲线，更清晰、定量地对比传统滤波与AMCMD的性能
fprintf('\n========== 改进版对比分析: 误差对比图 ==========\n');

% --- 1. 参数设置与滤波 (与之前相同) ---
filter_bandwidth = 60; % 所有滤波器的带宽统一为30Hz
filter_order = 200;    % 滤波器阶数
center_freqs = [200, 350, 550, 800]; % 四个模态的中心频率
nyquist_freq = SampFreq / 2;

filtered_results = cell(1, num_components_true);
error_filter = cell(1, num_components_true);
error_amcmd = cell(1, num_components_true);
rmse_values = zeros(num_components_true, num_channels, 2); % 存储RMSE [mode, channel, method(1=filt, 2=amcmd)]

fprintf('正在为每个模态进行滤波并计算误差...\n');

% --- 2. 循环计算误差 ---
for mode = 1:num_components_true
    % a. 设计并应用带通滤波器
    center_freq = center_freqs(mode);
    lower_cutoff = (center_freq - filter_bandwidth/2) / nyquist_freq;
    upper_cutoff = (center_freq + filter_bandwidth/2) / nyquist_freq;
    b = fir1(filter_order, [lower_cutoff, upper_cutoff], 'bandpass');
    filtered_sig_transposed = filtfilt(b, 1, MultiSig');
    filtered_sig_all_channels = filtered_sig_transposed';
    
    % b. 准备用于计算误差的信号
    true_sig_all_channels = squeeze(true_components(mode, :, :));
    if mode <= length(sest_sorted) && ~isempty(sest_sorted{mode})
        amcmd_sig_all_channels = sest_sorted{mode};
    else
        % 如果AMCMD未分解出此模态，则用NaN填充，误差图中不显示
        amcmd_sig_all_channels = nan(num_channels, length(t));
    end

    % c. 计算点对点误差
    error_filter{mode} = filtered_sig_all_channels - true_sig_all_channels;
    error_amcmd{mode} = amcmd_sig_all_channels - true_sig_all_channels;
    
    % d. 计算均方根误差 (RMSE) 用于定量评估
    for ch = 1:num_channels
        % 滤波方法的RMSE
        rmse_values(mode, ch, 1) = sqrt(mean(error_filter{mode}(ch, :).^2));
        % AMCMD方法的RMSE
        rmse_values(mode, ch, 2) = sqrt(mean(error_amcmd{mode}(ch, :).^2));
    end
    fprintf('  模态%d 误差计算完成。\n', mode);
end

% --- 3. 可视化误差对比图 ---
fprintf('正在生成误差对比图...\n');
figure('Position',[50 50 1600 900]);
set(gcf, 'Color', 'w');

for mode = 1:num_components_true
    for ch = 1:num_channels
        % 定位子图
        subplot_idx = (mode-1)*num_channels + ch;
        subplot(num_components_true, num_channels, subplot_idx);
        
        % 绘制两种方法的误差曲线
        plot(t, error_filter{mode}(ch, :), 'b-', 'LineWidth', 1);
        hold on;
        plot(t, error_amcmd{mode}(ch, :), 'r-', 'LineWidth', 1.2);
        hold off;
        
        grid on;
        xlim([0, max(t)]);
        
        % 设置标题和标签
        if ch == 1
            ylabel(sprintf('模态 %d 误差', mode), 'FontSize', 12, 'FontWeight', 'bold');
        end
        
        if mode == 1
            title(sprintf('通道 %d', ch), 'FontSize', 14);
        end
        
        if mode == num_components_true
            xlabel('时间 (s)');
        end
        
        % 在每个子图上标注RMSE值
        legend_text_filt = sprintf('滤波 RMSE: %.4f', rmse_values(mode, ch, 1));
        legend_text_amcmd = sprintf('AMCMD RMSE: %.4f', rmse_values(mode, ch, 2));
        legend(legend_text_filt, legend_text_amcmd, 'Location', 'northwest', 'FontSize', 8);
        
        % 统一Y轴范围以便于比较
        max_err = max(abs([error_filter{mode}(ch, :), error_amcmd{mode}(ch, :)]));
        if max_err > 0
            ylim([-max_err*1.1, max_err*1.1]);
        end
    end
end

% 添加一个全局的总标题
sgtitle('方法性能对比: 重构误差 (重构信号 - 真实信号)', 'FontSize', 18, 'FontWeight', 'bold');
fprintf('对比分析完成。\n');

% --- 4. 在命令行窗口打印RMSE总结表格 ---
fprintf('\n========== 均方根误差 (RMSE) 总结 ==========\n');
fprintf('模态 | 通道 | 带通滤波 RMSE | AMCMD RMSE\n');
fprintf('-------------------------------------------\n');
for mode = 1:num_components_true
    for ch = 1:num_channels
        fprintf(' %d   |  %d   |    %.6f   |  %.6f\n', ...
            mode, ch, rmse_values(mode, ch, 1), rmse_values(mode, ch, 2));
    end
    fprintf('-------------------------------------------\n');
end

%% ============================================================
%% 新增功能: 论文级模态对齐展示 (分通道独立子图)
%% ============================================================
fprintf('\n正在生成论文级模态对齐图 (4行3列布局)...\n');

figure('Position', [100, 50, 1200, 900], 'Color', 'w');
% sgtitle('AMCMD 多通道模态分解详情 (局部放大)', 'FontSize', 16, 'FontWeight', 'bold', 'FontName', 'Times New Roman');

% 定义局部放大的时间区间 (选取中间一段稳定的波形)
zoom_start = 0.4; 
zoom_end = 0.5; % 取0.1秒长度，能看清波形细节
zoom_idx = (t >= zoom_start) & (t <= zoom_end);
t_zoom = t(zoom_idx);

% 定义字体，符合论文规范
font_name = 'Times New Roman'; 

for i = 1:4 % 遍历 4 个模态 (行)
    
    if i <= length(sest_sorted) && ~isempty(sest_sorted{i})
        mode_data = sest_sorted{i}; % [3 x N] 矩阵
        
        % 获取该模态的中心频率，用于标注
        center_freq = mean(true_IFs{i});
        
        for ch = 1:num_channels % 遍历 3 个通道 (列)
            
            % 计算子图编号: (行-1)*列数 + 列
            sub_idx = (i-1)*num_channels + ch;
            subplot(4, num_channels, sub_idx);
            
            % 获取波形数据
            sig = mode_data(ch, zoom_idx);
            
            % 绘制波形 (黑色实线，简洁风格)
            plot(t_zoom, sig, 'k', 'LineWidth', 1.2);
            
            % === 图表美化 (Paper Style) ===
            grid on;
            set(gca, 'FontName', font_name, 'FontSize', 10);
            xlim([zoom_start, zoom_end]);
            
            % 仅在第一行添加通道标题
            if i == 1
                title(sprintf('Channel %d', ch), 'FontSize', 12, 'FontWeight', 'bold', 'FontName', font_name);
            end
            
            % 仅在第一列添加模态Y轴标签
            if ch == 1
                ylabel(sprintf('Mode %d\n(~%d Hz)', i, round(center_freq)), ...
                       'FontSize', 11, 'FontWeight', 'bold', 'FontName', font_name);
            end
            
            % 仅在最后一行添加时间X轴标签
            if i == 4
                xlabel('Time (s)', 'FontSize', 11, 'FontName', font_name);
            else
                set(gca, 'XTickLabel', []); % 隐藏非底部的X轴刻度，减少杂乱
            end
            
            % 统一Y轴范围 (可选：为了美观，让每行的Y轴范围一致)
            % ylim([-1.5 1.5]); 
        end
    end
end