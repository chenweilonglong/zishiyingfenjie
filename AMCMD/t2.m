%%%%%%%%% the signal with fast oscillating IF %%%%%%%%%%%%%%
% Chen S, Yang Y, Peng Z, et al, Detection of Rub-Impact Fault for Rotor-Stator Systems: A Novel Method Based on Adaptive Chirp Mode Decomposition, Journal of Sound and Vibration, 2018.
% instantaneous frequency initialization by finding peaks of Fourier spectrum
clc
clear
close all

%% ============ 1. 信号生成与定义 ============
SampFreq = 2000;
t = 0:1/SampFreq:2;

% --- 生成4个分量 ---
Sig1 = exp(-0.3*t).*cos(2*pi*(200*t + 1/2/pi*cos(2*pi*25*t)));
IF1 = 200 - 25*sin(50*pi*t); % instantaneous frequency (IF) 1
Sig2 = exp(-0.6*t).*cos(2*pi*(350*t + 1/2/pi*cos(2*pi*20*t)));
IF2 = 350 - 20*sin(40*pi*t); % IF 2
Sig3 = exp(-0.35*t).*cos(2*pi*(550*t + 1/2/pi*cos(2*pi*40*t)));
IF3 = 550 - 40*sin(2*40*pi*t); 
Sig4 = exp(-0.5*t).*cos(2*pi*(800*t + 1/2/pi*cos(2*pi*15*t))); 
IF4 = 800 - 15*sin(2*15*pi*t);
Sig = Sig1 + Sig2 + Sig3 + Sig4;

% --- (重构关键) 使用元胞数组存储真实信号 ---
% 这样做可以消除后续评估中的所有硬编码
true_signals = {Sig1, Sig2, Sig3, Sig4};
true_IFs = {IF1, IF2, IF3, IF4};
f_centers = [200, 350, 550, 800]; % 每个分量的中心频率
num_components_true = length(true_signals); % 真实分量的数量

fprintf('已生成 %d 个分量的合成信号。\n', num_components_true);

% --- 绘制合成信号 ---
figure
set(gcf,'Position',[20 100 640 500]);	    
set(gcf,'Color','w'); 
plot(t,Sig,'linewidth',2);
xlabel('Time / Sec','FontSize',24,'FontName','Times New Roman');
ylabel('Amplitude / AU','FontSize',24,'FontName','Times New Roman');
set(gca,'FontSize',24)
set(gca,'linewidth',2);
title(sprintf('%d分量合成信号', num_components_true));

%% Fourier spectrum
Spec = 2*abs(fft(Sig))/length(Sig);
Spec = Spec(1:round(end/2));
Freqbin = linspace(0,SampFreq/2,length(Spec));
figure
set(gcf,'Position',[20 100 640 500]);	    
set(gcf,'Color','w'); 
plot(Freqbin,Spec,'linewidth',2);
xlabel('Frequency / Hz','FontSize',24,'FontName','Times New Roman');
ylabel('Amplitude / AU','FontSize',24,'FontName','Times New Roman');
set(gca,'FontSize',24)
set(gca,'linewidth',2);
axis([100 900 0 1.1*max(Spec)]) % 调整X轴范围以显示所有分量
title(sprintf('%d分量信号频谱', num_components_true));
	
%% ============ 2. ACMD参数设置 ============
alpha0 = 1e-3; % or 1e-3  
beta = 1e-4; % 1e-4 
tol = 1e-8;%

%% ============ 3. ACMD迭代 ============
k_max = 10;  % 最大分解数
corr_threshold = 0.9;  % 重构相关系数阈值
delta = 20;

% 初始化
Sig_original = Sig;
Sig_residue = Sig;
Sig_recon = zeros(size(Sig));
original_energy = sum(Sig.^2);

% 使用矩阵存储所有分解结果
subbands_all = []; % (time, component)
IFest_all = [];    % (component, time)
IAest_all = [];    % (component, time)

fprintf('开始ACMD迭代分解\n');
for i = 1:k_max
    [TFSpec, f] = STFT(Sig_residue', SampFreq, 3120, 256);
    index1 = findridges(TFSpec, delta);
    iniIF = curvesmooth(f(index1), beta);
    [IFest, IAest, sest] = ACMD(Sig_residue, SampFreq, iniIF, alpha0, beta, tol);
    
    Sig_residue = Sig_residue - sest;
    Sig_recon = Sig_recon + sest;
    sest = sest'; % 确保sest是列向量
    
    subbands_all(:, i) = sest;
    IFest_all(i, :) = IFest;
    IAest_all(i, :) = IAest;
    
    corr_coef = corr(Sig_original(:), Sig_recon(:));
    fprintf('第%d次: 相关系数 %.4f\n', i, corr_coef);
    
    if corr_coef >= corr_threshold
        fprintf('分解完成: 提取%d个分量\n', i);
        break;
    end
end
num_components_est = size(subbands_all, 2); % 实际分解出的分量数
final_residue = Sig_residue;

% 检查分量数量是否匹配
if num_components_est ~= num_components_true
    warning('分解的分量数 (%d) 与真实分量数 (%d) 不匹配！评估可能不准确。', ...
            num_components_est, num_components_true);
    % 为避免后续出错，强行截断
    num_components_est = min(num_components_est, num_components_true);
    subbands_all = subbands_all(:, 1:num_components_est);
    IFest_all = IFest_all(1:num_components_est, :);
    IAest_all = IAest_all(1:num_components_est, :);
end

fprintf('\n最终相关系数: %.4f\n', corr(Sig_original(:), Sig_recon(:)));

%% ============ 4. (重构) 动态分量匹配与排序 ============
% 此部分不再硬编码，而是动态匹配
fprintf('\n开始动态分量匹配...\n');
correlation_matrix = zeros(num_components_est, num_components_true);

% 计算相关性矩阵
for i = 1:num_components_est  % 遍历估计分量
    for j = 1:num_components_true % 遍历真实分量
        correlation_matrix(i,j) = corr(subbands_all(:,i), true_signals{j}');
    end
end

% 找到最佳匹配 (贪心算法，适用于多数情况)
matched_pairs_est_to_true = zeros(1, num_components_est);
used_true_idx = zeros(1, num_components_true);
temp_corr = correlation_matrix;

for i = 1:num_components_est
    [~, max_idx] = max(temp_corr(:));
    [est_idx, true_idx] = ind2sub(size(temp_corr), max_idx);
    
    matched_pairs_est_to_true(est_idx) = true_idx;
    
    % 标记已使用
    temp_corr(est_idx, :) = -Inf; % 估计分量i不再使用
    temp_corr(:, true_idx) = -Inf; % 真实分量j不再使用
end

% --- (重构关键) 创建排序后的元胞数组 ---
sest_matched = cell(1, num_components_true);
IFest_matched = cell(1, num_components_true);
IAest_matched = cell(1, num_components_true);

fprintf('\n匹配结果:\n');
for i = 1:num_components_est
    true_idx = matched_pairs_est_to_true(i);
    if true_idx > 0
        % 按真实分量的顺序(1,2,3,4)存入元胞数组
        sest_matched{true_idx} = subbands_all(:, i);
        IFest_matched{true_idx} = IFest_all(i, :);
        IAest_matched{true_idx} = IAest_all(i, :);
        
        fprintf('估计分量%d 匹配到 真实分量%d (相关性: %.4f)\n', ...
                i, true_idx, correlation_matrix(i, true_idx));
    else
        fprintf('估计分量%d 未能匹配到真实分量。\n', i);
    end
end

%% ============ 5. (重构) 动态性能评估 ============

%% estimated IF估计IF (动态绘图)
figure
set(gcf,'Position',[40 200 1280 1000]);
colors_true = lines(num_components_true); % 为真实IF生成颜色
colors_est = hsv(num_components_true); % 为估计IF生成颜色
legend_entries = {};
hold on;
% 绘制真实IF
for i = 1:num_components_true
    plot(t, true_IFs{i}, '--', 'Color', colors_true(i,:), 'linewidth', 2.5);
    legend_entries{end+1} = sprintf('trueIF%d', i);
end
% 绘制估计IF
for i = 1:num_components_true
    if ~isempty(IFest_matched{i})
        plot(t, IFest_matched{i}, '-', 'Color', colors_est(i,:), 'linewidth', 1.5);
        legend_entries{end+1} = sprintf('estiIF%d', i);
    end
end
hold off;

xlabel('Time / Sec','FontSize',24,'FontName','Times New Roman');
ylabel('Frequency / Hz','FontSize',24,'FontName','Times New Roman');
set(gca,'YDir','normal')
set(gca,'FontSize',24);
set(gca,'linewidth',2);
set(gca,'FontName','Times New Roman')   
axis([0 1 100 900]); % 调整Y轴范围
legend(legend_entries, 'Location','northeastoutside','NumColumns',2);
title(sprintf('%d分量瞬时频率估计', num_components_true));
set(gcf,'Color','w');	

%% Reconstructed modes重构模态 (动态绘图)
figure
set(gcf,'Position',[20 100 640 500*num_components_true/2]);	  
set(gcf,'Color','w');
for i = 1:num_components_true
    subplot(num_components_true, 1, i);
    plot(t, true_signals{i}, 'k', 'linewidth', 2);
    hold on;
    if ~isempty(sest_matched{i})
        plot(t, sest_matched{i}, 'b--', 'linewidth', 2);
    end
    ylabel(sprintf('C%d', i), 'FontSize', 24, 'FontName', 'Times New Roman');
    set(gca, 'YDir', 'normal');
    set(gca, 'FontSize', 24);
    set(gca, 'linewidth', 2);
    axis([0 1 -1 1]);
    if i == 1
        legend('原始', 'ACMD重构', 'Location', 'best');
    end
    if i == num_components_true
        xlabel('Time / Sec', 'FontSize', 24, 'FontName', 'Times New Roman');
    end
    grid on;
end
sgtitle('信号重构对比', 'FontSize', 16, 'FontWeight', 'bold');

%% adaptive time-frequency spectrum自适应时频谱
band = [0 SampFreq/2];
% (重构关键) 动态构建矩阵
IFmulti = cell2mat(IFest_matched');
IAmulti = cell2mat(IAest_matched');
[ASpec fbin] = TFspec(IFmulti,IAmulti,band);
figure
imagesc(t,fbin,abs(ASpec)); 
axis([0 1 100 900]);
set(gcf,'Position',[20 100 640 500]);	 
xlabel('Time / Sec','FontSize',24,'FontName','Times New Roman');
ylabel('Frequency / Hz','FontSize',24,'FontName','Times New Roman');
set(gca,'YDir','normal')
set(gca,'FontSize',24);
set(gcf,'Color','w');	
colorbar('YTickLabel',{' '})
title(sprintf('%d分量自适应时频谱', num_components_true));

%% (重构) 动态SNR计算
fprintf('\n=== %d分量分解性能评估 ===\n', num_components_true);
for i = 1:num_components_true
    if ~isempty(sest_matched{i})
        current_snr = SNR(true_signals{i}, sest_matched{i});
        fprintf('分量%d (%.0fHz) SNR: %.2f dB\n', i, f_centers(i), current_snr);
    else
        fprintf('分量%d (%.0fHz) 未匹配到，SNR计算跳过。\n', i, f_centers(i));
    end
end

%% ============ 6. (保留) FFT相位分析 ============
fprintf('\n=== 原始合成信号的FFT相位分析 ===\n');
N = length(Sig);
X = fft(Sig);
X_single = X(1:floor(N/2)+1);
f_single = (0:floor(N/2))*SampFreq/N;
phase_single_original = angle(X_single); % 存储原始相位

fprintf('频率(Hz)   原始相位(rad)   原始相位(deg)\n');
fprintf('----------------------------------------\n');
for i = 1:length(f_centers)
    [~, idx] = min(abs(f_single - f_centers(i)));
    fprintf('%4d      %7.4f       %7.2f\n', ...
            f_centers(i), phase_single_original(idx), rad2deg(phase_single_original(idx)));
end

%% 对ACMD分解后的分量进行FFT相位分析
fprintf('\n=== ACMD分解信号的FFT相位分析 ===\n');
fprintf('频率(Hz)   ACMD相位(rad)   ACMD相位(deg)\n');
fprintf('----------------------------------------\n');

% (重构关键) 使用动态匹配后的元胞数组
phase_acmd_dynamic = zeros(1, num_components_true); % 存储ACMD相位
for i = 1:num_components_true
    N_comp = length(sest_matched{i});
    X_comp = fft(sest_matched{i});
    f_comp = (0:floor(N_comp/2))*SampFreq/N_comp;
    Phase_comp = angle(X_comp(1:floor(N_comp/2)+1));
    [~, idx] = min(abs(f_comp - f_centers(i)));
    
    phase_acmd_dynamic(i) = Phase_comp(idx); % 存储ACMD相位值
    
    fprintf('%4d      %7.4f       %7.2f\n', ...
            f_centers(i), Phase_comp(idx), rad2deg(Phase_comp(idx)));
end

%% ============ 7. (保留) 滤波器验证实验：验证ACMD相位保持特性 ============
fprintf('\n=== 滤波器验证实验：验证ACMD相位保持特性 ===\n');
bandwidth = 30;  % 带宽 ±15Hz

%% 设计带通滤波器组
fprintf('\n设计带通滤波器组 (带宽: %.0f Hz):\n', bandwidth);
b = cell(1, num_components_true);
a = cell(1, num_components_true);
for i = 1:num_components_true
    fc = f_centers(i);
    f_low = fc - bandwidth/2;
    f_high = fc + bandwidth/2;
    fprintf('滤波器%d: 中心频率=%dHz, 通带=[%.0f-%.0f]Hz\n', i, fc, f_low, f_high);
    [b{i}, a{i}] = butter(4, [f_low, f_high]/(SampFreq/2), 'bandpass');
end

%% 零相位滤波（作为理想参考）
fprintf('\n--- 零相位滤波结果 ---\n');
phase_zero_filter = zeros(1, num_components_true); % 存储零相位滤波相位
for i = 1:num_components_true
    sig_filtered_zero = filtfilt(b{i}, a{i}, Sig);
    N = length(sig_filtered_zero);
    X = fft(sig_filtered_zero);
    X_single_filt = X(1:floor(N/2)+1);
    f_single_filt = (0:floor(N/2))*SampFreq/N;
    phase_filtered = angle(X_single_filt);
    
    [~, idx] = min(abs(f_single_filt - f_centers(i)));
    phase_zero_filter(i) = phase_filtered(idx); % 存储
    
    fprintf('%dHz成分的相位: %.4f 弧度 (%.2f°)\n', ...
            f_centers(i), phase_filtered(idx), rad2deg(phase_filtered(idx)));
end

%% 相位对比分析
fprintf('\n=== 相位对比分析 ===\n');
fprintf('频率(Hz)   原始信号   零相位滤波   ACMD分解\n');
fprintf('--------------------------------------------------------\n');
for i = 1:num_components_true
    fc = f_centers(i);
    [~, idx] = min(abs(f_single - fc)); % 使用原始信号的频率轴
    phase_original_val = phase_single_original(idx);
    
    fprintf('%4d      %7.4f     %7.4f     %7.4f\n', ...
            fc, phase_original_val, phase_zero_filter(i), phase_acmd_dynamic(i));
end

%% 相位误差计算
fprintf('\n=== 相位误差分析（相对于原始信号） ===\n');
fprintf('频率(Hz)   零相位滤波误差   ACMD误差\n');
fprintf('----------------------------------------\n');
errors_zero = zeros(1, num_components_true);
errors_acmd = zeros(1, num_components_true);
for i = 1:num_components_true
    fc = f_centers(i);
    [~, idx] = min(abs(f_single - fc));
    phase_original_val = phase_single_original(idx);
    
    errors_zero(i) = abs(phase_zero_filter(i) - phase_original_val);
    errors_acmd(i) = abs(phase_acmd_dynamic(i) - phase_original_val);
    
    fprintf('%4d        %8.4f        %8.4f\n', ...
            fc, errors_zero(i), errors_acmd(i));
end

%% 可视化对比（修正版）
figure('Position', [100, 100, 1200, 800]);
set(gcf, 'Color', 'w');
% (重构) 动态选择第一个模态 (i=1) 进行详细分析
i_plot = 1;
fc_plot = f_centers(i_plot);

% 原始信号
subplot(2,3,1);
plot(t, Sig, 'b', 'LineWidth', 1);
title('原始混合信号');
xlabel('时间 (s)'); ylabel('幅值'); grid on;

% 零相位滤波结果
sig_zero = filtfilt(b{i_plot}, a{i_plot}, Sig);
subplot(2,3,2);
plot(t, sig_zero, 'g', 'LineWidth', 1);
title(sprintf('零相位滤波结果 (%.0fHz)', fc_plot));
xlabel('时间 (s)'); ylabel('幅值'); grid on;

% ACMD分解结果 (重构)
subplot(2,3,3);
plot(t, sest_matched{i_plot}, 'm', 'LineWidth', 1);
title(sprintf('ACMD分解结果 (%.0fHz)', fc_plot));
xlabel('时间 (s)'); ylabel('幅值'); grid on;

% 相位对比（局部）
subplot(2,3,4);
t_zoom = 0.1:0.001:0.2;
idx_zoom = find(t >= 0.1 & t <= 0.2);
% 归一化
sig_zero_norm = sig_zero(idx_zoom) / max(abs(sig_zero(idx_zoom)));
sest_norm = sest_matched{i_plot}(idx_zoom) / max(abs(sest_matched{i_plot}(idx_zoom)));
plot(t(idx_zoom), sig_zero_norm, 'g-', 'LineWidth', 2);
hold on;
plot(t(idx_zoom), sest_norm, 'm:', 'LineWidth', 2);
title('相位对比（局部放大）');
xlabel('时间 (s)'); ylabel('归一化幅值');
legend('零相位滤波', 'ACMD分解', 'Location', 'best'); grid on;

% 相位误差柱状图
subplot(2,3,5);
avg_error_zero = mean(errors_zero);
avg_error_acmd = mean(errors_acmd);
bar([avg_error_zero, avg_error_acmd]);
set(gca, 'XTickLabel', {'零相位滤波', 'ACMD分解'});
ylabel('平均相位误差 (弧度)');
title('平均相位误差对比'); grid on;

% FFT相位对比图
subplot(2,3,6);
range = 30;
[~, idx_start] = min(abs(f_single - (fc_plot - range)));
[~, idx_end] = min(abs(f_single - (fc_plot + range)));
% 原始信号相位
plot(f_single(idx_start:idx_end), phase_single_original(idx_start:idx_end), 'b-', 'LineWidth', 1.5);
hold on;
% 零相位滤波相位
X_zero_plot = fft(sig_zero);
phase_zero_plot = angle(X_zero_plot(1:floor(N/2)+1));
plot(f_single(idx_start:idx_end), phase_zero_plot(idx_start:idx_end), 'g--', 'LineWidth', 1.5);
% ACMD相位
N_acmd_plot = length(sest_matched{i_plot});
X_acmd_plot = fft(sest_matched{i_plot});
X_acmd_single_plot = X_acmd_plot(1:floor(N_acmd_plot/2)+1);
f_acmd_single_plot = (0:floor(N_acmd_plot/2))*SampFreq/N_acmd_plot;
phase_acmd_plot = angle(X_acmd_single_plot);
[~, idx_start_acmd] = min(abs(f_acmd_single_plot - (fc_plot - range)));
[~, idx_end_acmd] = min(abs(f_acmd_single_plot - (fc_plot + range)));
plot(f_acmd_single_plot(idx_start_acmd:idx_end_acmd), phase_acmd_plot(idx_start_acmd:idx_end_acmd), 'm:', 'LineWidth', 1.5);

xlabel('频率 (Hz)'); ylabel('相位 (弧度)');
title(sprintf('FFT相位对比 (%.0fHz附近)', fc_plot));
legend('原始信号', '零相位滤波', 'ACMD分解', 'Location', 'best'); grid on;
sgtitle('ACMD相位保持特性验证', 'FontSize', 16, 'FontWeight', 'bold');

%% 结论分析
fprintf('\n=== 实验结论 ===\n');
fprintf('平均相位误差:\n');
fprintf('  零相位滤波: %.4f 弧度\n', avg_error_zero);
fprintf('  ACMD分解:   %.4f 弧度\n', avg_error_acmd);
fprintf('\n=== 详细性能评估 ===\n');
fprintf('分量   频率(Hz)   原始相位(°)   ACMD相位(°)   相位差(°)\n');
fprintf('----------------------------------------------------\n');
for i = 1:num_components_true
    fc = f_centers(i);
    [~, idx] = min(abs(f_single - fc));
    phase_original_val = phase_single_original(idx);
    phase_diff = rad2deg(abs(phase_acmd_dynamic(i) - phase_original_val));
    
    fprintf('M%d      %5d       %7.2f       %7.2f       %6.2f\n', ...
            i, fc, rad2deg(phase_original_val), rad2deg(phase_acmd_dynamic(i)), phase_diff);
end
