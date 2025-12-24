%%%%%%%%% 基于AMCMD分解的DOA估计脚本 (最终完整修正版) %%%%%%%%%%%%%%
%% 集成特性：FFT精准测频 + MVDR对角加载修复 + 相位符号修正 + 时变DOA分析
clc
clear
close all

%% 加载AMCMD分解结果
load('AMCMD_results.mat');
fprintf('已加载AMCMD分解结果: %d个模态\n', k);

%% 参数设置
theta_scan = -90:0.1:90;  % [优化] 扫描步长设为0.1度以获得更高精度
num_scan = length(theta_scan);

%% 步骤1: 构造复数快拍矩阵
fprintf('\n构造复数快拍矩阵...\n');
X_complex = cell(1, k);
for i = 1:k
    % [关键修正] 使用 .' (非共轭转置) 确保相位符号正确，得到正角度
    X_complex{i} = hilbert(sest_all{i}').';  
    fprintf('  模态%d: [%d x %d]\n', i, size(X_complex{i}, 1), size(X_complex{i}, 2));
end

%% 步骤2: 对每个模态进行DOA估计
fprintf('\n开始DOA估计...\n');
DOA_estimates_CBF = zeros(k, 1);
DOA_estimates_MVDR = zeros(k, 1); % [重命名] Capon -> MVDR
DOA_estimates_MUSIC = zeros(k, 1);

P_cbf_all = zeros(k, num_scan);
P_mvdr_all = zeros(k, num_scan);
P_music_all = zeros(k, num_scan);

% 存储修正后的频率用于后续显示
fc_corrected = zeros(k, 1);

for i = 1:k
    X = X_complex{i};
    
    % [核心优化] 使用 FFT 峰值代替 IF 均值，频率更准
    current_sig = sest_all{i}(1, :);
    L = length(current_sig);
    
    % 补零到 4096 点以获得更高的频率分辨率
    N_fft = 2048; 
    Spec = abs(fft(current_sig, N_fft)); 
    Spec = Spec(1:floor(N_fft/2));
    
    % 生成精准的频率轴
    f_axis = (0:length(Spec)-1) * (SampFreq / N_fft);
    [~, max_idx] = max(Spec);
    fc = f_axis(max_idx); % 锁定能量最强的频率点
    fc_corrected(i) = fc; % 记录下来
    
    % 计算协方差矩阵
    R = (X * X') / size(X, 2);
    
    % [核心修复] 添加对角加载，拯救 MVDR 算法
    % 引入约为信号总能量 1% 的虚拟白噪声，使矩阵满秩且稳定
    loading_factor = 0.01 * trace(R) / num_channels; 
    R = R + loading_factor * eye(num_channels);
    
    % 构造导向矢量矩阵 scan_a [num_channels x num_scan]
    scan_a = zeros(num_channels, num_scan);
    % [修复] 循环变量改为 kk，防止覆盖外层变量 k
    for kk = 1:num_scan
        scan_a(:, kk) = exp(-1j * 2*pi * fc/c * d * (0:num_channels-1)' * sind(theta_scan(kk)));
    end
    
    % CBF算法
    P_cbf_all(i, :) = DOA_CBF(scan_a, R);
    [~, idx_cbf] = max(P_cbf_all(i, :));
    DOA_estimates_CBF(i) = theta_scan(idx_cbf);
    
    % MVDR/Capon算法
    P_mvdr_all(i, :) = DOA_MVDR(scan_a, R); % 确保您有 DOA_MVDR.m
    [~, idx_mvdr] = max(P_mvdr_all(i, :));
    DOA_estimates_MVDR(i) = theta_scan(idx_mvdr);
    
    % MUSIC算法
    [V, D] = eig(R);
    [~, idx] = sort(diag(D), 'descend');
    U = V(:, idx);
    target_len = 1;  % AMCMD 分解后每个模态对应 1 个目标
    P_music_all(i, :) = DOA_MUSIC(U, target_len, scan_a);
    [~, idx_music] = max(P_music_all(i, :));
    DOA_estimates_MUSIC(i) = theta_scan(idx_music);
    
    fprintf('模态%d (%.1f Hz): CBF=%.1f°, MVDR=%.1f°, MUSIC=%.1f°\n', ...
        i, fc, DOA_estimates_CBF(i), DOA_estimates_MVDR(i), DOA_estimates_MUSIC(i));
end

%% 步骤3: 绘制DOA估计结果对比
figure('Position', [100 100 1600 900]);

algorithms = {'CBF', 'MVDR', 'MUSIC'};
spectrums = {P_cbf_all, P_mvdr_all, P_music_all};

% 子图1-3: 各算法的空间谱
for alg_idx = 1:3
    subplot(2, 3, alg_idx)
    for i = 1:k
        plot(theta_scan, 10*log10(spectrums{alg_idx}(i, :)), 'LineWidth', 2, ...
            'DisplayName', sprintf('模态%d (%.0fHz)', i, fc_corrected(i)));
        hold on;
    end
    
    % 标注真实DOA
    if exist('doa', 'var')
        for kk = 1:length(doa)
            xline(doa(kk), '--r', 'LineWidth', 1.5, 'HandleVisibility', 'off');
        end
    end
    
    xlabel('方位角 (°)', 'FontSize', 12);
    ylabel('归一化空间谱 (dB)', 'FontSize', 12);
    title([algorithms{alg_idx} ' 空间谱'], 'FontSize', 14);
    legend('Location', 'best');
    grid on;
    xlim([-90 90]);
end

% 子图4: 三种算法的DOA估计对比
subplot(2, 3, [4 5 6])
x_pos = 1:k;
bar_width = 0.25;

bar(x_pos - bar_width, DOA_estimates_CBF, bar_width, 'FaceColor', [0.2 0.6 0.9]);
hold on;
bar(x_pos, DOA_estimates_MVDR, bar_width, 'FaceColor', [0.9 0.6 0.2]);
bar(x_pos + bar_width, DOA_estimates_MUSIC, bar_width, 'FaceColor', [0.3 0.8 0.3]);

% 绘制真实DOA参考线
if exist('doa', 'var')
    % 为了正确画线，需要找到模态对应的真实DOA
    freq_centers = [200 350 550 800];
    doa_map = [1 25 36 49];
    
    for i = 1:k
       % 匹配频率
       [~, min_idx] = min(abs(fc_corrected(i) - freq_centers));
       target_doa = doa_map(min_idx);
       
       % 在对应的柱子位置画横线
       line([i-0.4, i+0.4], [target_doa, target_doa], 'Color', 'r', 'LineWidth', 2);
       text(i, target_doa + 3, sprintf('真%.0f°', target_doa), 'FontSize', 10, 'HorizontalAlignment', 'center', 'Color', 'r');
    end
end

xlabel('模态序号', 'FontSize', 12);
ylabel('估计方位角 (°)', 'FontSize', 12);
title('DOA估计结果对比 (红线为真实值)', 'FontSize', 14);
legend('CBF', 'MVDR', 'MUSIC', 'Location', 'best');
grid on;
ylim([-10 60]); % 调整视角以便观察
set(gcf, 'Color', 'w');

%% 步骤4: 计算估计误差（如果有真实DOA）
if exist('doa', 'var')
    fprintf('\n=== DOA估计误差分析 (修正版) ===\n');
    fprintf('模态\t频率(Hz)\t真实DOA\tCBF误差\tMVDR误差\tMUSIC误差\n');
    
    freq_centers = [200 350 550 800];
    doa_map = [1 25 36 49];
    
    for i = 1:k
        [~, true_idx] = min(abs(fc_corrected(i) - freq_centers));
        true_doa_val = doa_map(true_idx);
        
        err_cbf = abs(DOA_estimates_CBF(i) - true_doa_val);
        err_mvdr = abs(DOA_estimates_MVDR(i) - true_doa_val);
        err_music = abs(DOA_estimates_MUSIC(i) - true_doa_val);
        
        fprintf('%d\t%.1f\t\t%.1f°\t\t%.2f°\t\t%.2f°\t\t%.2f°\n', ...
            i, fc_corrected(i), true_doa_val, err_cbf, err_mvdr, err_music);
    end
end

%% 步骤5: 时变DOA估计（方位历程图）
fprintf('\n计算时变DOA估计...\n');
window_length = 200;
window_step = 50;
num_windows = floor((size(X_complex{1}, 2) - window_length) / window_step) + 1;

DOA_trajectory_CBF = zeros(k, num_windows);
DOA_trajectory_MVDR = zeros(k, num_windows);
DOA_trajectory_MUSIC = zeros(k, num_windows);

for i = 1:k
    X = X_complex{i};
    fc = fc_corrected(i); % 使用修正后的频率
    
    for w = 1:num_windows
        start_idx = (w-1) * window_step + 1;
        end_idx = start_idx + window_length - 1;
        
        X_window = X(:, start_idx:end_idx);
        R = (X_window * X_window') / window_length;
        
        % [核心修复] 时变分析同样需要对角加载！
        R = R + 0.01 * trace(R)/num_channels * eye(num_channels);
        
        % 构造导向矢量
        scan_a = zeros(num_channels, num_scan);
        for kk = 1:num_scan
            scan_a(:, kk) = exp(-1j * 2*pi * fc/c * d * (0:num_channels-1)' * sind(theta_scan(kk)));
        end
        
        % CBF
        P_cbf = DOA_CBF(scan_a, R);
        [~, idx] = max(P_cbf);
        DOA_trajectory_CBF(i, w) = theta_scan(idx);
        
        % MVDR
        P_mvdr = DOA_MVDR(scan_a, R);
        [~, idx] = max(P_mvdr);
        DOA_trajectory_MVDR(i, w) = theta_scan(idx);
        
        % MUSIC
        [V, D] = eig(R);
        [~, idx] = sort(diag(D), 'descend');
        U = V(:, idx);
        P_music = DOA_MUSIC(U, 1, scan_a);
        [~, idx] = max(P_music);
        DOA_trajectory_MUSIC(i, w) = theta_scan(idx);
    end
    fprintf('  模态%d 时变DOA计算完成\n', i);
end

%% 步骤6: 绘制方位历程图
t_windows = linspace(0, t(end), num_windows);
colors = lines(k);

% MUSIC方位历程图
figure('Position', [100 100 1200 600]);
for i = 1:k
    plot(t_windows, DOA_trajectory_MUSIC(i, :), 'o-', 'LineWidth', 2, ...
        'Color', colors(i, :), 'MarkerSize', 4, 'MarkerFaceColor', colors(i, :), ...
        'DisplayName', sprintf('模态%d (%.0fHz)', i, fc_corrected(i)));
    hold on;
end

if exist('doa', 'var')
    freq_centers = [200 350 550 800];
    doa_map = [1 25 36 49];
    for i = 1:k
        [~, min_idx] = min(abs(fc_corrected(i) - freq_centers));
        target_doa = doa_map(min_idx);
        yline(target_doa, '--', 'LineWidth', 1.5, 'Color', [0.5 0.5 0.5]);
        text(t(end)*0.96, target_doa + 2, sprintf('%.0f°', target_doa), ...
            'FontSize', 11, 'FontWeight', 'bold');
    end
end

xlabel('时间 (s)', 'FontSize', 14);
ylabel('估计方位角 (°)', 'FontSize', 14);
title('目标方位历程图 - MUSIC算法 (修正版)', 'FontSize', 16);
legend('Location', 'bestoutside');
ylim([-10 90]);
grid on;
set(gcf, 'Color', 'w');

% 三种算法对比图
figure('Position', [100 100 1600 800]);
for i = 1:k
    subplot(2, ceil(k/2), i)
    
    plot(t_windows, DOA_trajectory_CBF(i, :), 'o-', 'LineWidth', 1.5, ...
        'DisplayName', 'CBF', 'MarkerSize', 3);
    hold on;
    plot(t_windows, DOA_trajectory_MVDR(i, :), 's-', 'LineWidth', 1.5, ...
        'DisplayName', 'MVDR', 'MarkerSize', 3);
    plot(t_windows, DOA_trajectory_MUSIC(i, :), '^-', 'LineWidth', 1.5, ...
        'DisplayName', 'MUSIC', 'MarkerSize', 3);
    
    if exist('doa', 'var')
        [~, min_idx] = min(abs(fc_corrected(i) - freq_centers));
        target_doa = doa_map(min_idx);
        yline(target_doa, '--r', 'LineWidth', 2, 'HandleVisibility', 'off');
    end
    
    xlabel('时间 (s)', 'FontSize', 11);
    ylabel('方位角 (°)', 'FontSize', 11);
    title(sprintf('模态%d (%.0f Hz)', i, fc_corrected(i)), 'FontSize', 12);
    legend('Location', 'best');
    ylim([-10 90]);
    grid on;
end
set(gcf, 'Color', 'w');

figure('Position', [100, 100, 1200, 800]); 
sgtitle('各模态的静态MUSIC空间谱', 'FontSize', 16, 'FontWeight', 'bold');

[T_mesh, Theta_mesh] = meshgrid(t_windows, theta_scan);

% 计算动态布局行列数
plot_cols = 2;
plot_rows = ceil(k / plot_cols); 

for i = 1:k
    subplot(plot_rows, plot_cols, i); % [修复] 使用动态行列数
    Z_data = 10*log10(P_music_all(i, :)' * ones(1, num_windows));
    surf(T_mesh, Theta_mesh, Z_data);
    shading interp;
    xlabel('时间 (s)');
    ylabel('方位角 (°)');
    zlabel('MUSIC谱 (dB)');
    title(sprintf('模态 %d', i));
    view(2); 
    colorbar;
end

%% =============================================================
%% 步骤5: 计算全时段的时变空间谱 (为3D绘图准备数据)
%% =============================================================
fprintf('\n计算全时段时变空间谱 (3D矩阵)...\n');

window_length = 200;
window_step = 50;
num_windows = floor((size(X_complex{1}, 2) - window_length) / window_step) + 1;

% 这里的元胞数组用于存储每个模态随时间变化的空间谱矩阵
% 矩阵维度: [扫描角度数 x 时间窗口数]
Spectrum_History = cell(1, k); 

for i = 1:k
    X = X_complex{i};
    fc = fc_corrected(i); % 使用修正后的频率
    
    % 初始化该模态的谱矩阵
    Spectrum_History{i} = zeros(num_scan, num_windows);
    
    % 预计算导向矢量 (提升速度)
    scan_a = zeros(num_channels, num_scan);
    for kk = 1:num_scan
        scan_a(:, kk) = exp(-1j * 2*pi * fc/c * d * (0:num_channels-1)' * sind(theta_scan(kk)));
    end
    
    for w = 1:num_windows
        start_idx = (w-1) * window_step + 1;
        end_idx = start_idx + window_length - 1;
        
        X_window = X(:, start_idx:end_idx);
        R = (X_window * X_window') / window_length;
        
        % 对角加载 (标配)
        R = R + 0.01 * trace(R)/num_channels * eye(num_channels);
        
        % MUSIC 算法
        [V, D] = eig(R);
        [~, idx] = sort(diag(D), 'descend');
        U = V(:, idx);
        
        % 计算当前窗口的空间谱
        P_music = DOA_MUSIC(U, 1, scan_a);
        
        % 存入历史矩阵 (转为dB)
        Spectrum_History{i}(:, w) = 10*log10(P_music + eps); 
    end
    fprintf('  模态%d 3D谱计算完成\n', i);
end

%% =============================================================
%% 步骤6: 绘制超酷炫的 3D 山脉图
%% =============================================================
figure('Position', [50, 50, 1400, 900], 'Color', 'w');
sgtitle('各模态的时变空间谱 (3D视图)', 'FontSize', 18, 'FontWeight', 'bold');

% 生成网格
t_axis = linspace(0, 1, num_windows); 
[T_Mesh, Theta_Mesh] = meshgrid(t_axis, theta_scan);
colormap jet; 

% 计算动态布局行列数
plot_cols = 2;
plot_rows = ceil(k / plot_cols); 

for i = 1:k
    subplot(plot_rows, plot_cols, i); % [修复] 使用动态行列数
    
    Z_Data = Spectrum_History{i};
    h = surf(T_Mesh, Theta_Mesh, Z_Data);
    
    % === 3D 美化设置 ===
    shading interp;
    view(-45, 45);
    camlight left; 
    lighting gouraud;
    material shiny;
    
    xlim([0 1]);
    ylim([-90 90]);
    zlim([-60 0]);
    
    xlabel('时间 (s)', 'FontSize', 10, 'FontWeight', 'bold');
    ylabel('方位角 (°)', 'FontSize', 10, 'FontWeight', 'bold');
    zlabel('谱 (dB)', 'FontSize', 10, 'FontWeight', 'bold');
    
    if exist('doa', 'var')
        freq_centers = [200 350 550 800];
        doa_map = [1 25 36 49];
        [~, min_idx] = min(abs(fc_corrected(i) - freq_centers));
        target_doa = doa_map(min_idx);
        
        title(sprintf('模态%d (%.0f Hz) - 真: %.0f°', i, fc_corrected(i), target_doa), 'FontSize', 12);
        hold on;
        plot3([0 1], [target_doa target_doa], [-60 -60], 'r--', 'LineWidth', 2);
    end
    grid on; box on;
end

% 添加颜色条
h = colorbar;
set(h, 'Position', [0.92 0.1 0.02 0.8]); % 放在最右边
ylabel(h, '归一化谱峰强度 (dB)', 'FontSize', 12);

% %% 保存DOA估计结果
% save('DOA_results.mat', 'DOA_estimates_CBF', 'DOA_estimates_MVDR', ...
%      'DOA_estimates_MUSIC', 'DOA_trajectory_CBF', 'DOA_trajectory_MVDR', ...
%      'DOA_trajectory_MUSIC', 't_windows', 'theta_scan');
% fprintf('\nDOA估计结果已保存到 DOA_results.mat\n');






