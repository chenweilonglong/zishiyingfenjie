%% 角度+时频脊线+IF标准差判别噪声+包络相关
clc
clear
close all

%% 生成多通道阵列信号
num_channels = 10;
SampFreq = 5000;
N = 5000;
t = (0:N-1)/SampFreq;
SNR_dB = -5;

c = 1500;
f_max = 800;
lambda = c / f_max;
d = lambda / 2;
doa = [1, 25, 36, 49];

%% 生成多通道阵列信号
MultiSig = zeros(num_channels, N);
for ch = 1:num_channels
    tau1 = (ch-1) * d * sind(doa(1)) / c;
    tau2 = (ch-1) * d * sind(doa(2)) / c;
    tau3 = (ch-1) * d * sind(doa(3)) / c;
    tau4 = (ch-1) * d * sind(doa(4)) / c;    
    Sig1 = exp(-0.3*t) .* cos(2*pi*(200*(t-tau1) - 1/(2*pi)*cos(50*pi*(t-tau1))));
    Sig2 = exp(-0.6*t) .* cos(2*pi*(350*(t-tau2) - 1/(2*pi)*cos(40*pi*(t-tau2))));
    Sig3 = exp(-0.35*t) .* cos(2*pi*(550*(t-tau3) -1/(2*pi)*cos(80*pi*(t-tau3))));
    Sig4 = exp(-0.5*t) .* cos(2*pi*(800*(t-tau4) - 1/(2*pi)*cos(30*pi*(t-tau4))));   
    MultiSig(ch,:) = Sig1 + Sig2 + Sig3 + Sig4;
end
MultiSig = awgn(MultiSig, SNR_dB, 'measured');
true_components = zeros(4, num_channels, N);
for ch = 1:num_channels
    tau1 = (ch-1) * d * sind(doa(1)) / c;
    tau2 = (ch-1) * d * sind(doa(2)) / c;
    tau3 = (ch-1) * d * sind(doa(3)) / c;
    tau4 = (ch-1) * d * sind(doa(4)) / c;   
    true_components(1,ch,:) = exp(-0.3*t) .* cos(2*pi*(200*(t-tau1) - 1/(2*pi)*cos(50*pi*(t-tau1))));
    true_components(2,ch,:) = exp(-0.6*t) .* cos(2*pi*(350*(t-tau2) - 1/(2*pi)*cos(40*pi*(t-tau2))));
    true_components(3,ch,:) = exp(-0.35*t) .* cos(2*pi*(550*(t-tau3) -1/(2*pi)*cos(80*pi*(t-tau3))));
    true_components(4,ch,:) = exp(-0.5*t) .* cos(2*pi*(800*(t-tau4) - 1/(2*pi)*cos(30*pi*(t-tau4))));
end
%% 绘制原始多通道信号
figure('Position',[20 100 1200 600]);
num_rows = ceil(num_channels / 2);
for ch = 1:num_channels
    subplot(num_rows, 2, ch);
    plot(t, MultiSig(ch,:), 'linewidth', 1.5);
    ylabel(['通道' num2str(ch)], 'FontSize', 16);
    if ch == num_channels
        xlabel('时间 (s)', 'FontSize', 16);
    end
    grid on
    set(gca, 'FontSize', 14);
end
set(gcf, 'Color', 'w');

%% 多通道频谱分析
figure('Position',[50 150 1200 600]);
df = SampFreq / N;
Freqbin = (0:floor(N/2)-1) * df;
for ch = 1:num_channels
    Spec = 2*abs(fft(MultiSig(ch,:)))/length(MultiSig(ch,:));
    Spec = Spec(1:floor(end/2));    
    subplot(num_channels,1,ch)
    plot(Freqbin, Spec, 'linewidth', 1.5);
    ylabel(['通道' num2str(ch)], 'FontSize', 16);
    xlim([0 900])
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
alpha0 = 1e-8;
beta = 1e-9;
tol = 1e-8;
k_max = 10;
corr_threshold = 0.6;
delta = 20;

%% ============ AMCMD迭代分解流程 ============
residue = MultiSig;
recon = zeros(size(MultiSig));
sest_all = {}; 
IFest_all = {};
IAest_all = {};
fprintf('\n开始AMCMD迭代分解 (时频脊线 + 相关系数停止)...\n');
for i = 1:k_max
    [TFSpec, f] = STFT(residue(1,:)', SampFreq, 4096, 1024);
    index1 = findridges(TFSpec, delta);
    iniIF = curvesmooth(f(index1), beta);  
    fprintf('第%d次迭代: 初始IF中心频率约为 %.2f Hz\n', i, mean(iniIF));    
    [IFest, IAest, sest, ~] = AMCMD(residue, SampFreq, iniIF, alpha0, beta, tol);    
    sest_all{i} = sest;
    IFest_all{i} = IFest;
    IAest_all{i} = IAest;       
    residue = residue - sest;
    recon = recon + sest;    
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
k = i;
final_residue = residue;
fprintf('最终残差能量比: %.4f%%\n', 100 * sum(final_residue(:).^2) / sum(MultiSig(:).^2));

%% 模态时域
figure('Position',[80 80 1400 800]);
for i = 1:k
    sest = sest_all{i};
    subplot(k, 1, i);
    plot(t, sest(1,:), 'linewidth', 1.5);
    ylabel(['模态' num2str(i)], 'FontSize', 14);
    grid on;
    set(gca, 'FontSize', 12);
    if i == 1
        title('分解模态时域图 (参考通道)', 'FontSize', 16);
    end
    if i == k
        xlabel('时间 (s)', 'FontSize', 14);
    end
end
set(gcf, 'Color', 'w');

%% 绘制分解后各模态的频谱
figure('Position',[100 100 1400 800]);
df = SampFreq / N;
Freqbin = (0:floor(N/2)-1) * df;
for i = 1:k
    sest = sest_all{i};   
    Spec = 2*abs(fft(sest(1,:)))/N;
    Spec = Spec(1:floor(end/2));   
    subplot(k, 1, i)
    plot(Freqbin, Spec, 'linewidth', 1.5);
    hold on;   
    [max_val, max_idx] = max(Spec);
    plot(Freqbin(max_idx), max_val, 'rv', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
    text(Freqbin(max_idx), max_val, sprintf('  %.1f Hz', Freqbin(max_idx)), ...
        'FontSize', 10, 'Color', 'r', 'FontWeight', 'bold');   
    ylabel(['模态' num2str(i)], 'FontSize', 14);
    xlim([0 1000])
    grid on    
    if i == 1
        title('分解模态频谱 (参考通道)', 'FontSize', 16);
    end
    if i == k
        xlabel('频率 (Hz)', 'FontSize', 14);
    end
end
set(gcf, 'Color', 'w');

%% ========== 模态筛选：基于IF稳定性的分层决策 ==========
fprintf('\n开始进行模态筛选 (基于IF稳定性)...\n');
IF_std = zeros(1, k);
mode_energy = zeros(1, k);
for i = 1:k
    IF_std(i) = std(IFest_all{i});
    mode_energy(i) = sum(sest_all{i}(:).^2);  
    fprintf('模态%d: IF标准差 = %.2f Hz, 能量 = %.4e\n', i, IF_std(i), mode_energy(i));
end
if_std_threshold_noise = 100;  % IF标准差 > 100 Hz, 判定为噪声
if_std_threshold_signal = 20;   % IF标准差 < 20 Hz, 判定为信号
% 对于灰色地带，设定一个相对能量阈值 (例如，能量低于所有模态能量中位数的20%)
energy_threshold_gray = 0.2 * median(mode_energy);
signal_modes = [];
noise_modes = [];
gray_modes = [];
for i = 1:k
    if IF_std(i) > if_std_threshold_noise
        noise_modes = [noise_modes, i];
    elseif IF_std(i) < if_std_threshold_signal
        signal_modes = [signal_modes, i];
    else
        gray_modes = [gray_modes, i];
    end
end
fprintf('\n处理灰色地带的模态 (IF标准差在 %.0fHz 和 %.0fHz 之间)...\n', ...
        if_std_threshold_signal, if_std_threshold_noise);
if ~isempty(gray_modes)
    for i = gray_modes
        if mode_energy(i) < energy_threshold_gray
            % 灰色地带 + 能量过低 -> 判定为噪声
            noise_modes = [noise_modes, i];
            fprintf('  模态%d: IF不够稳定且能量低(%.4e < %.4e), 判定为噪声\n', ...
                    i, mode_energy(i), energy_threshold_gray);
        else
            % 灰色地带 + 能量不低 -> 保留为信号
            signal_modes = [signal_modes, i];
            fprintf('  模态%d: IF不够稳定但能量不低(%.4e >= %.4e), 保留为信号\n', ...
                    i, mode_energy(i), energy_threshold_gray);
        end
    end
end
signal_modes = sort(signal_modes);
noise_modes = sort(noise_modes);

fprintf('\n--- 最终判别结果 ---\n');
fprintf('信号模态: ');
fprintf('%d ', signal_modes); 
fprintf('%d ', noise_modes);
fprintf('\n');
%% 计算信号模态之间的包络谱相关系数
num_signal = length(signal_modes);
if num_signal > 1
    fprintf('\n计算包络谱相关系数...\n');
     env_corr = eye(num_signal);
    
    for i = 1:num_signal
        for j = i+1:num_signal
            mode_i = signal_modes(i);
            mode_j = signal_modes(j);
            sig_i = sest_all{mode_i}(1,:);
            sig_j = sest_all{mode_j}(1,:);
            
            env_i = abs(hilbert(sig_i));
            env_j = abs(hilbert(sig_j));
            
            nfft = 2^nextpow2(length(env_i));
            env_spec_i = abs(fft(env_i - mean(env_i), nfft));
            env_spec_j = abs(fft(env_j - mean(env_j), nfft));
            
            corr_ij = corr(env_spec_i', env_spec_j');
            env_corr(i, j) = corr_ij;
            env_corr(j, i) = corr_ij;
            
            fprintf('模态%d与模态%d包络谱相关系数: %.4f\n', mode_i, mode_j, corr_ij);
        end
    end
    
    %% 合并高相关模态
    corr_threshold_merge = 0.9;
    merged = false(num_signal, 1);
    merged_modes = {};
    
    for i = 1:num_signal
        if merged(i)
            continue;
        end
        
        group = i;
        for j = i+1:num_signal
            if ~merged(j) && env_corr(i, j) > corr_threshold_merge
                group = [group, j];
                merged(j) = true;
            end
        end
        merged(i) = true;
        merged_modes{end+1} = group;
    end
    
    fprintf('\n合并结果:\n');
    sest_merged = {};
    for g = 1:length(merged_modes)
        group_indices = signal_modes(merged_modes{g});
        fprintf('合并组%d: 模态 ', g);
        fprintf('%d ', group_indices);
        fprintf('\n');
        
        merged_sig = zeros(num_channels, N);
        for idx = group_indices
            merged_sig = merged_sig + sest_all{idx};
        end
        sest_merged{g} = merged_sig;
    end
    
    k_merged = length(sest_merged);
else
    fprintf('\n只有一个信号模态，无需合并\n');
    sest_merged = {sest_all{signal_modes(1)}};
    k_merged = 1;
end

%% 绘制合并后的模态
figure('Position',[80 80 1400 800]);
for i = 1:k_merged
    subplot(k_merged, 1, i);
    plot(t, sest_merged{i}(1,:), 'linewidth', 1.5);
    ylabel(['合并模态' num2str(i)], 'FontSize', 14);
    grid on;
    set(gca, 'FontSize', 12);
    if i == 1
        title('合并后模态时域图 (参考通道)', 'FontSize', 16);
    end
    if i == k_merged
        xlabel('时间 (s)', 'FontSize', 14);
    end
end
set(gcf, 'Color', 'w');

%% 绘制合并后各模态的频谱
figure('Position',[100 100 1400 800]);
for i = 1:k_merged
    Spec = 2*abs(fft(sest_merged{i}(1,:)))/N;
    Spec = Spec(1:floor(end/2));   
    subplot(k_merged, 1, i)
    plot(Freqbin, Spec, 'linewidth', 1.5);
    hold on;   
    [max_val, max_idx] = max(Spec);
    plot(Freqbin(max_idx), max_val, 'rv', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
    text(Freqbin(max_idx), max_val, sprintf('  %.1f Hz', Freqbin(max_idx)), ...
        'FontSize', 10, 'Color', 'r', 'FontWeight', 'bold');   
    ylabel(['合并模态' num2str(i)], 'FontSize', 14);
    xlim([0 1000])
    grid on    
    if i == 1
        title('合并后模态频谱 (参考通道)', 'FontSize', 16);
    end
    if i == k_merged
        xlabel('频率 (Hz)', 'FontSize', 14);
    end
end
set(gcf, 'Color', 'w');

%% 保存结果
save('AMCMD_results.mat', ...
    'sest_all', ...
    'IFest_all', ...
    'IAest_all', ...
    'k', ...
    'MultiSig', ...
    't', ...
    'SampFreq', ...
    'num_channels', ...
    'd', ...
    'c', ...
    'doa', ...
    'signal_modes', ...
    'noise_modes', ...
    'sest_merged', ...
    'k_merged');
fprintf('\n结果已保存到 AMCMD_results.mat\n');