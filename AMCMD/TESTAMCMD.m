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
Sig1_ch2 = 1.5*exp(-0.3*t).*cos(2*pi*(200*t + 1/2/pi*cos(2*pi*25*t))+pi/6);
Sig2_ch2 = 0.8*exp(-0.6*t).*cos(2*pi*(350*t + 1/2/pi*cos(2*pi*20*t))+pi/4);
Sig3_ch2 = 1.2*exp(-0.35*t).*cos(2*pi*(550*t + 1/2/pi*cos(2*pi*40*t))+pi/2);
Sig4_ch2 = 0.6*exp(-0.5*t).*cos(2*pi*(800*t + 1/2/pi*cos(2*pi*15*t))+pi/8);

% 通道3: 不同振幅系数
Sig1_ch3 = 0.7*exp(-0.3*t).*cos(2*pi*(200*t + 1/2/pi*cos(2*pi*25*t))+pi/3);
Sig2_ch3 = 1.3*exp(-0.6*t).*cos(2*pi*(350*t + 1/2/pi*cos(2*pi*20*t))+pi/2);
Sig3_ch3 = 0.9*exp(-0.35*t).*cos(2*pi*(550*t + 1/2/pi*cos(2*pi*40*t))+pi);
Sig4_ch3 = 1.1*exp(-0.5*t).*cos(2*pi*(800*t + 1/2/pi*cos(2*pi*15*t))+pi/4);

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
N = length(t);
Freqbin = (0:floor(N/2)-1) * (SampFreq/N);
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
alpha0 = 1e-4;  % 带宽控制参数
beta = 1e-6;    % IF平滑参数
tol = 1e-10;    % 收敛容差

%%
fprintf('\n========== 提取模态1 ==========\n');

% 从通道1的频谱找峰值作为初始IF
Spec1 = 2*abs(fft(MultiSig(1,:)))/length(MultiSig(1,:));% FFT双边谱
Spec1 = Spec1(1:floor(end/2));                          % 取正频率部分
[~, findex1] = max(Spec1);
peakfre1 = Freqbin(findex1);
iniIF1 = peakfre1*ones(1, length(t));

fprintf('初始频率: %.2f Hz\n', peakfre1);

% 调用AMCMD
[IFest1, IAest1, sest1, iter1] = AMCMD(MultiSig, SampFreq, iniIF1, alpha0, beta, tol);

fprintf('迭代次数: %d\n', iter1);
fprintf('估计的联合IF范围: %.2f - %.2f Hz\n', min(IFest1), max(IFest1));
fprintf('估计IF: %.2f\n', mean(IFest1));
%%
fprintf('\n========== 提取模态2 ==========\n');

% 计算残差
residue1 = MultiSig - sest1;

% 从残差的通道1找峰值
resSpec1 = 2*abs(fft(residue1(1,:)))/length(residue1(1,:));
resSpec1 = resSpec1(1:floor(end/2));
[~, findex2] = max(resSpec1);
peakfre2 = Freqbin(findex2);
iniIF2 = peakfre2*ones(1, length(t));

fprintf('初始频率: %.2f Hz\n', peakfre2);

[IFest2, IAest2, sest2, iter2] = AMCMD(residue1, SampFreq, iniIF2, alpha0, beta, tol);

fprintf('迭代次数: %d\n', iter2);
fprintf('估计的联合IF范围: %.2f - %.2f Hz\n', min(IFest2), max(IFest2));
fprintf('估计IF: %.2f\n', mean(IFest2));
%%
fprintf('\n========== 提取模态3 ==========\n');

residue2 = residue1 - sest2;

resSpec2 = 2*abs(fft(residue2(1,:)))/length(residue2(1,:));
resSpec2 = resSpec2(1:floor(end/2));
[~, findex3] = max(resSpec2);
peakfre3 = Freqbin(findex3);
iniIF3 = peakfre3*ones(1, length(t));

fprintf('初始频率: %.2f Hz\n', peakfre3);

[IFest3, IAest3, sest3, iter3] = AMCMD(residue2, SampFreq, iniIF3, alpha0, beta, tol);

fprintf('迭代次数: %d\n', iter3);
fprintf('估计的联合IF范围: %.2f - %.2f Hz\n', min(IFest3), max(IFest3));
fprintf('估计IF: %.2f\n', mean(IFest3));
%%
fprintf('\n========== 提取模态4 ==========\n');

residue3 = residue2 - sest3;

resSpec3 = 2*abs(fft(residue3(1,:)))/length(residue3(1,:));
resSpec3 = resSpec3(1:floor(end/2));
[~, findex4] = max(resSpec3);
peakfre4 = Freqbin(findex4);
iniIF4 = peakfre4*ones(1, length(t));

fprintf('初始频率: %.2f Hz\n', peakfre4);

[IFest4, IAest4, sest4, iter4] = AMCMD(residue3, SampFreq, iniIF4, alpha0, beta, tol);

fprintf('迭代次数: %d\n', iter4);
fprintf('估计的联合IF范围: %.2f - %.2f Hz\n', min(IFest4), max(IFest4));
fprintf('估计IF: %.2f\n', mean(IFest4));
%% 最终残差能量
final_residue = residue3 - sest4;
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
estimated_components = cat(1, reshape(sest1,[1,num_channels,length(t)]), ...
                              reshape(sest2,[1,num_channels,length(t)]), ...
                              reshape(sest3,[1,num_channels,length(t)]), ...
                              reshape(sest4,[1,num_channels,length(t)]));

% 计算相关性矩阵(基于所有通道)
correlation_matrix = zeros(4,4);
for i = 1:4  % 估计模态
    for j = 1:4  % 真实模态
        corr_sum = 0;
        for ch = 1:num_channels
            est_sig = squeeze(estimated_components(i,ch,:));
            true_sig = squeeze(true_components(j,ch,:));
            corr_sum = corr_sum + corr(est_sig, true_sig);% ρ = cov(est_sig, true_sig) / (std(est_sig) * std(true_sig)) 协方差/标准差
        end
        correlation_matrix(i,j) = corr_sum / num_channels;  % 平均相关性
    end
end

fprintf('\n多通道平均相关性矩阵:\n');
fprintf('         真实1    真实2    真实3    真实4\n');
for i = 1:4
    fprintf('估计%d:  ', i);
    for j = 1:4
        fprintf('%6.4f  ', correlation_matrix(i,j));%correlation_matrix(i,j) = 估计模态i与真实模态j的相关性
    end
    fprintf('\n');
end

% 匹配
matched_pairs = zeros(1,4);% matched_pairs(i) = 估计模态i对应的真实模态索引
used_true = zeros(1,4);    % used_true(j) = 1 表示真实模态j已被匹配
for i = 1:4
    [max_corr, best_match] = max(correlation_matrix(i,:) .* (1-used_true));% 返回最大值和其索引
    matched_pairs(i) = best_match;
    used_true(best_match) = 1;
end

fprintf('\n匹配结果:\n');
for i = 1:4
    fprintf('估计模态%d ←→ 真实模态%d (平均相关性: %.4f)\n', ...
            i, matched_pairs(i), correlation_matrix(i, matched_pairs(i)));
end

%% 重排结果
IFest_all = {IFest1, IFest2, IFest3, IFest4};
sest_all = {sest1, sest2, sest3, sest4};
IAest_all = {IAest1, IAest2, IAest3, IAest4};

IFest_sorted = cell(1,4);
sest_sorted = cell(1,4);
IAest_sorted = cell(1,4);

for i = 1:4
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
    
    % 计算RMSE
    IF_error = IFest_sorted{mode} - true_IFs{mode};
    rmse_val = sqrt(mean(IF_error.^2));
    text(0.05, 0.95, sprintf('RMSE: %.2f Hz', rmse_val), ...
         'Units', 'normalized', 'FontSize', 12, 'BackgroundColor', 'w');
end

%% ================ 重构信号对比 ================
figure('Position',[150 250 1400 900]);
set(gcf, 'Color', 'w');

for mode = 1:4
    for ch = 1:num_channels
        subplot(4, num_channels, (mode-1)*num_channels + ch)
        
        % 绘制真实和重构信号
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
        
        % 计算SNR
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

% 添加总标题
sgtitle('多通道信号重构对比 (黑色:真实, 红色虚线:AMCMD重构)', 'FontSize', 16);

%%
fprintf('\n========== 性能统计 ==========\n');

total_snr = 0;
total_if_rmse = 0;

for mode = 1:4
    fprintf('\n模态%d:\n', mode);
    
    % IF误差
    IF_error = IFest_sorted{mode} - true_IFs{mode};
    if_rmse = sqrt(mean(IF_error.^2));
    fprintf('  IF RMSE: %.4f Hz\n', if_rmse);
    fprintf('  IF最大误差: %.4f Hz\n', max(abs(IF_error)));
    
    total_if_rmse = total_if_rmse + if_rmse;
    
    % 各通道SNR
    for ch = 1:num_channels
        true_sig = squeeze(true_components(mode, ch, :));
        est_sig = sest_sorted{mode}(ch,:)';
        noise = est_sig - true_sig;
        snr_val = 10*log10(sum(true_sig.^2) / sum(noise.^2));
        fprintf('  通道%d SNR: %.2f dB\n', ch, snr_val);
        total_snr = total_snr + snr_val;
    end
end

fprintf('\n总体平均:\n');
fprintf('  平均IF RMSE: %.4f Hz\n', total_if_rmse/4);
fprintf('  平均SNR: %.2f dB\n', total_snr/12);

%%
fprintf('\n========== FFT相位分析 ==========\n');
%%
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

%% ================ 图二: AMCMD分解后各模态频谱图 ================
figure('Position',[200 200 1400 900], 'Name', '分解后各模态频谱');
set(gcf, 'Color', 'w');

% 定义频谱的频率轴
N = length(t);
FreqAxis = linspace(0, SampFreq/2, floor(N/2)+1);

for mode = 1:4
    for ch = 1:num_channels
        % 定位子图
        subplot(4, num_channels, (mode-1)*num_channels + ch)
        
        % 提取重构信号分量
        est_sig = sest_sorted{mode}(ch,:);
        
        % 计算单边频谱
        fft_est = fft(est_sig);
        P2_est = abs(fft_est/N);
        P1_est = P2_est(1:floor(N/2)+1);
        P1_est(2:end-1) = 2*P1_est(2:end-1);
        
        % 绘制频谱图
        plot(FreqAxis, P1_est, 'b', 'linewidth', 1.5);
        
        grid on
        
        % 设置坐标轴和标题
        if ch == 1
            ylabel(['模态 ' num2str(mode)], 'FontSize', 14, 'FontWeight', 'bold');
        end
        if mode == 1
            title(['通道 ' num2str(ch)], 'FontSize', 16);
        end
        if mode == 4
            xlabel('频率 (Hz)', 'FontSize', 14);
        end
        
        % 根据模态的中心频率调整X轴显示范围，以便观察
        center_freq = mean(true_IFs{mode});
        xlim([center_freq-100 center_freq+100]);
        
        set(gca, 'FontSize', 12);
    end
end

sgtitle('AMCMD分解后各模态频谱', 'FontSize', 20, 'FontWeight', 'bold');