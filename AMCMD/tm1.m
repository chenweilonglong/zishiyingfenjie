%%%%%%%%% 多通道AMCMD性能验证脚本 %%%%%%%%%%%%%%
% 基于ACMD测试脚本改编为多通道版本
% 验证AMCMD的模态对齐特性和多通道分解性能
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
Sig1_ch2 = 1.5*exp(-0.3*t).*cos(2*pi*(200*t + 1/2/pi*cos(2*pi*25*t)));
Sig2_ch2 = 0.8*exp(-0.6*t).*cos(2*pi*(350*t + 1/2/pi*cos(2*pi*20*t)));
Sig3_ch2 = 1.2*exp(-0.35*t).*cos(2*pi*(550*t + 1/2/pi*cos(2*pi*40*t)));
Sig4_ch2 = 0.6*exp(-0.5*t).*cos(2*pi*(800*t + 1/2/pi*cos(2*pi*15*t)));

% 通道3: 不同振幅系数
Sig1_ch3 = 0.7*exp(-0.3*t).*cos(2*pi*(200*t + 1/2/pi*cos(2*pi*25*t)));
Sig2_ch3 = 1.3*exp(-0.6*t).*cos(2*pi*(350*t + 1/2/pi*cos(2*pi*20*t)));
Sig3_ch3 = 0.9*exp(-0.35*t).*cos(2*pi*(550*t + 1/2/pi*cos(2*pi*40*t)));
Sig4_ch3 = 1.1*exp(-0.5*t).*cos(2*pi*(800*t + 1/2/pi*cos(2*pi*15*t)));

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
alpha0 = 1e-3;  % IF平滑参数
beta = 1e-4;    % 带宽控制参数
tol = 1e-8;     % 收敛容差

%% ============ AMCMD迭代分解 (时频脊线 + 相关系数) ============
k_max = 10;  % 最大分解数
corr_threshold = 0.9;  % 重构相关系数阈值
delta = 20; % 时频脊线搜索参数

% 初始化
residue = MultiSig;
recon = zeros(size(MultiSig));
IFest_all = {};
IAest_all = {};
sest_all = {};

fprintf('开始AMCMD迭代分解\n');
for i = 1:k_max
    % 1. 计算参考通道(通道1)的时频脊线作为初始IF
    [TFSpec, f] = STFT(residue(1,:)', SampFreq, 3120, 256);
    index1 = findridges(TFSpec, delta);
    iniIF = curvesmooth(f(index1), beta);
    
    % 2. AMCMD分解
    [IFest, IAest, sest, ~] = AMCMD(residue, SampFreq, iniIF, alpha0, beta, tol);

    % 3. 存储结果
    IFest_all{i} = IFest;
    IAest_all{i} = IAest;
    sest_all{i} = sest;
    
    % 4. 更新信号
    residue = residue - sest;
    recon = recon + sest;

    % 5. 计算并检查相关系数
    corr_coef = corr(MultiSig(:), recon(:));
    fprintf('第%d次迭代: 平均相关系数 %.4f\n', i, corr_coef);
    
    if corr_coef >= corr_threshold
        fprintf('达到收敛阈值，停止分解。共提取了%d个分量\n', i);
        break;
    end
end
num_components = i; % 实际提取的分量数
final_residue = residue;

%%
fprintf('\n最终残差能量比: %.6f\n', sum(final_residue(:).^2) / sum(MultiSig(:).^2));

%%
fprintf('\n========== 模态匹配分析 ==========\n');

% 真实分量矩阵 [4模态 × 3通道 × N样本]
true_components = zeros(4, num_channels, length(t));
true_components(1,1,:) = Sig1_ch1; true_components(1,2,:) = Sig1_ch2; true_components(1,3,:) = Sig1_ch3;
true_components(2,1,:) = Sig2_ch1; true_components(2,2,:) = Sig2_ch2; true_components(2,3,:) = Sig2_ch3;
true_components(3,1,:) = Sig3_ch1; true_components(3,2,:) = Sig3_ch2; true_components(3,3,:) = Sig3_ch3;
true_components(4,1,:) = Sig4_ch1; true_components(4,2,:) = Sig4_ch2; true_components(4,3,:) = Sig4_ch3;

% 估计分量
estimated_components = zeros(num_components, num_channels, length(t));
for i = 1:num_components
    estimated_components(i,:,:) = sest_all{i};
end

% 计算相关性矩阵(基于所有通道)
correlation_matrix = zeros(num_components, 4);
for i = 1:num_components  % 估计模态
    for j = 1:4  % 真实模态
        corr_sum = 0;
        for ch = 1:num_channels
            est_sig = squeeze(estimated_components(i,ch,:));
            true_sig = squeeze(true_components(j,ch,:));
            corr_sum = corr_sum + corr(est_sig, true_sig);
        end
        correlation_matrix(i,j) = corr_sum / num_channels;  % 平均相关性
    end
end

fprintf('\n多通道平均相关性矩阵:\n');
fprintf('         真实1    真实2    真实3    真实4\n');
for i = 1:num_components
    fprintf('估计%d:  ', i);
    for j = 1:4
        fprintf('%6.4f  ', correlation_matrix(i,j));
    end
    fprintf('\n');
end

% 匹配
matched_pairs = zeros(1,num_components);
used_true = zeros(1,4);
for i = 1:num_components
    [max_corr, best_match] = max(correlation_matrix(i,:) .* (1-used_true));
    matched_pairs(i) = best_match;
    used_true(best_match) = 1;
end

fprintf('\n匹配结果:\n');
for i = 1:num_components
    fprintf('估计模态%d ←→ 真实模态%d (平均相关性: %.4f)\n', ...
            i, matched_pairs(i), correlation_matrix(i, matched_pairs(i)));
end

%% 重排结果
IFest_sorted = cell(1,4);
sest_sorted = cell(1,4);
IAest_sorted = cell(1,4);

for i = 1:num_components
    true_idx = matched_pairs(i);
    IFest_sorted{true_idx} = IFest_all{i};
    sest_sorted{true_idx} = sest_all{i};
    IAest_sorted{true_idx} = IAest_all{i};
end

%% ================ 联合IF估计对比 ================
figure('Position',[100 200 1200 800]);
set(gcf, 'Color', 'w');

true_IFs = {IF1, IF2, IF3, IF4};
colors = {'r', 'g', 'b', 'm'};

for mode = 1:4
    if ~isempty(IFest_sorted{mode})
        subplot(2,2,mode)
        plot(t, true_IFs{mode}, 'k-', 'linewidth', 2);
        hold on
        plot(t, IFest_sorted{mode}, [colors{mode} '--'], 'linewidth', 1.5);
        xlabel('时间 (s)', 'FontSize', 14);
        ylabel('频率 (Hz)', 'FontSize', 14);
        title(['模态' num2str(mode) ' 联合IF估计'], 'FontSize', 16);
        legend('真实IF', 'AMCMD估计IF', 'Location', 'best');
        grid on
        set(gca, 'FontSize', 12);
        
        IF_error = IFest_sorted{mode} - true_IFs{mode};
        rmse_val = sqrt(mean(IF_error.^2));
        text(0.05, 0.95, sprintf('RMSE: %.2f Hz', rmse_val), ...
             'Units', 'normalized', 'FontSize', 12, 'BackgroundColor', 'w');
    end
end

%% ================ 重构信号对比 ================
figure('Position',[150 250 1400 900]);
set(gcf, 'Color', 'w');

for mode = 1:4
    if ~isempty(sest_sorted{mode})
        for ch = 1:num_channels
            subplot(4, num_channels, (mode-1)*num_channels + ch)
            
            true_sig = squeeze(true_components(mode, ch, :));
            est_sig = sest_sorted{mode}(ch,:);
            
            plot(t, true_sig, 'k-', 'linewidth', 1);
            hold on
            plot(t, est_sig, 'r--', 'linewidth', 1);
            
            if ch == 1
                ylabel(['M' num2str(mode)], 'FontSize', 12);
            end
            if mode == 1
                title(['通道' num2str(ch)], 'FontSize', 14);
            end
            if mode == 4
                xlabel('时间 (s)', 'FontSize', 11);
            end
            
            noise = est_sig - true_sig';
            snr_val = 10*log10(sum(true_sig.^2) / sum(noise.^2));
            
            if ch == num_channels
                text(1.05, 0.5, sprintf('SNR:\n%.1fdB', snr_val), ...
                     'Units', 'normalized', 'FontSize', 10, ...
                     'HorizontalAlignment', 'left');
            end
            
            grid on
            set(gca, 'FontSize', 10);
        end
    end
end
sgtitle('多通道信号重构对比 (黑色:真实, 红色虚线:AMCMD重构)', 'FontSize', 16);

%%
fprintf('\n========== 性能统计 ==========\n');

total_snr = 0;
total_if_rmse = 0;
snr_count = 0;

for mode = 1:4
    if ~isempty(sest_sorted{mode})
        fprintf('\n模态%d:\n', mode);
        
        IF_error = IFest_sorted{mode} - true_IFs{mode};
        if_rmse = sqrt(mean(IF_error.^2));
        fprintf('  IF RMSE: %.4f Hz\n', if_rmse);
        
        total_if_rmse = total_if_rmse + if_rmse;
        
        for ch = 1:num_channels
            true_sig = squeeze(true_components(mode, ch, :));
            est_sig = sest_sorted{mode}(ch,:)';
            noise = est_sig - true_sig;
            snr_val = 10*log10(sum(true_sig.^2) / sum(noise.^2));
            fprintf('  通道%d SNR: %.2f dB\n', ch, snr_val);
            total_snr = total_snr + snr_val;
            snr_count = snr_count + 1;
        end
    end
end

fprintf('\n总体平均:\n');
if ~isempty(IFest_sorted)
    fprintf('  平均IF RMSE: %.4f Hz\n', total_if_rmse/sum(~cellfun('isempty',IFest_sorted)));
end
if snr_count > 0
    fprintf('  平均SNR: %.2f dB\n', total_snr/snr_count);
end

%%
fprintf('\n========== FFT相位分析 ==========\n');
fprintf('\n=== 原始多通道合成信号的FFT相位分析 ===\n');

target_freqs = [200, 350, 550, 800];

for ch = 1:num_channels
    fprintf('\n--- 通道%d ---\n', ch);
    N = length(MultiSig(ch,:));
    X = fft(MultiSig(ch,:));
    X_single = X(1:floor(N/2)+1);
    f_single = (0:floor(N/2))*SampFreq/N;
    phase_single = angle(X_single);
    
    for i = 1:length(target_freqs)
        [~, idx] = min(abs(f_single - target_freqs(i)));
        fprintf('%dHz成分的相位: %.4f 弧度 (%.2f°)\n', ...
                target_freqs(i), phase_single(idx), rad2deg(phase_single(idx)));
    end
end

%%
fprintf('\n=== AMCMD分解后多通道信号的FFT相位分析 ===\n');
for mode = 1:4
    if ~isempty(sest_sorted{mode})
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
end

%%
fprintf('\n=== 相位保持性验证 ===\n');
fprintf('(对比原始信号分量与AMCMD重构分量的相位差异)\n');

true_phases = zeros(4, num_channels, floor(length(t)/2)+1);
for mode = 1:4
    for ch = 1:num_channels
        true_sig = squeeze(true_components(mode, ch, :));
        X = fft(true_sig);
        X_single = X(1:floor(length(X)/2)+1);
        true_phases(mode, ch, :) = angle(X_single);
    end
end

est_phases = zeros(4, num_channels, floor(length(t)/2)+1);
for mode = 1:4
    if ~isempty(sest_sorted{mode})
        sest_current = sest_sorted{mode};
        for ch = 1:num_channels
            X = fft(sest_current(ch,:));
            X_single = X(1:floor(length(X)/2)+1);
            est_phases(mode, ch, :) = angle(X_single);
        end
    end
end

f_single = (0:floor(length(t)/2))*SampFreq/length(t);

fprintf('\n各模态主频处的相位对比:\n');
fprintf('模态  频率(Hz)  通道  原始相位(°)  重构相位(°)  相位差(°)\n');
fprintf('----------------------------------------------------------\n');

for mode = 1:4
    if ~isempty(sest_sorted{mode})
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
end

%% 绘制相位对比图
figure('Position',[200 300 1400 900]);
set(gcf, 'Color', 'w');

for mode = 1:4
    if ~isempty(sest_sorted{mode})
        target_freq = round(mean(true_IFs{mode}));
        [~, freq_idx] = min(abs(f_single - target_freq));
        
        for ch = 1:num_channels
            subplot(4, num_channels, (mode-1)*num_channels + ch)
            
            [~, idx_start] = min(abs(f_single - (target_freq-50)));
            [~, idx_end] = min(abs(f_single - (target_freq+50)));
            
            true_phase_curve = squeeze(true_phases(mode, ch, idx_start:idx_end));
            est_phase_curve = squeeze(est_phases(mode, ch, idx_start:idx_end));
            f_range = f_single(idx_start:idx_end);
            
            plot(f_range, rad2deg(true_phase_curve), 'k-', 'linewidth', 1.5);
            hold on
            plot(f_range, rad2deg(est_phase_curve), 'r--', 'linewidth', 1.5);
            
            plot(target_freq, rad2deg(squeeze(true_phases(mode, ch, freq_idx))), ...
                 'ko', 'MarkerSize', 8, 'MarkerFaceColor', 'k');
            plot(target_freq, rad2deg(squeeze(est_phases(mode, ch, freq_idx))), ...
                 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
            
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
end

sgtitle('FFT相位对比 (黑色:原始, 红色虚线:AMCMD重构)', 'FontSize', 16);