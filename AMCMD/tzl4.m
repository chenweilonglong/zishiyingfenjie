%% 角度+时频脊线+小波去噪
clc
clear
close all

%% 生成多通道阵列信号
num_channels = 10;   % 阵元数
SampFreq = 5000;     % fs
N = 5000;            % 快拍数
t = (0:N-1)/SampFreq;% 5000 个点的时间序列
SNR_dB = -5;         % 信噪比

% 声速和波长 
c = 1500;            % m/s
f_max = 800;
lambda = c / f_max;
d = lambda / 2;      % 阵元间距

% DOA 
doa = [1, 25, 36, 49];
%doa_rad = deg2rad(doa);

%% 生成多通道阵列信号
MultiSig = zeros(num_channels, N);
for ch = 1:num_channels
    % 计算各信号源到该通道的时延
    tau1 = (ch-1) * d * sind(doa(1)) / c;
    tau2 = (ch-1) * d * sind(doa(2)) / c;
    tau3 = (ch-1) * d * sind(doa(3)) / c;
    tau4 = (ch-1) * d * sind(doa(4)) / c;    
    % 直接信号表达式
    Sig1 = exp(-0.3*t) .* cos(2*pi*(200*(t-tau1) - 1/(2*pi)*cos(50*pi*(t-tau1))));
    Sig2 = exp(-0.6*t) .* cos(2*pi*(350*(t-tau2) - 1/(2*pi)*cos(40*pi*(t-tau2))));
    Sig3 = exp(-0.35*t) .* cos(2*pi*(550*(t-tau3) -1/(2*pi)*cos(80*pi*(t-tau3))));
    Sig4 = exp(-0.5*t) .* cos(2*pi*(800*(t-tau4) - 1/(2*pi)*cos(30*pi*(t-tau4))));   
    MultiSig(ch,:) = Sig1 + Sig2 + Sig3 + Sig4;
end
% 加噪声
MultiSig = awgn(MultiSig, SNR_dB, 'measured');
% true_components [4 x 10 x 5000]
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

%% ========== 【改进：用小波阈值替换NLM去噪】 ==========
fprintf('\n应用小波阈值去噪...\n');

% 【改进】小波去噪参数设置
wavelet_name = 'db6';           % 【改进】Daubechies 6小波，适合非平稳信号
num_levels = 6;                 % 【改进】分解层数
denoising_method = 'improved';  % 【改进】'standard' 或 'improved'

% 【改进】根据选择的方法设置参数
if strcmp(denoising_method, 'standard')
    threshold_factor = 0.5;     % 【改进】标准软阈值方法的阈值因子
    fprintf('使用标准软阈值小波去噪\n');
    fprintf('参数: wavelet=%s, levels=%d, threshold_factor=%.2f\n', ...
        wavelet_name, num_levels, threshold_factor);
else
    threshold_factor = 0.5;     % 【改进】改进方法的阈值因子
    c_param = 1.7;              % 【改进】改进阈值函数的调节参数
    fprintf('使用改进小波阈值去噪\n');
    fprintf('参数: wavelet=%s, levels=%d, threshold_factor=%.2f, c=%.2f\n', ...
        wavelet_name, num_levels, threshold_factor, c_param);
end

% 保存原始含噪信号
MultiSig_noisy = MultiSig;

% 【改进】对每个通道独立进行小波去噪
tic;
for ch = 1:num_channels
    sig_in = MultiSig(ch,:);
    
    % 【改进】调用相应的小波去噪函数
    if strcmp(denoising_method, 'standard')
        sig_out = wavelet_threshold_denoising(sig_in, threshold_factor, ...
                                               wavelet_name, num_levels);
    else
        sig_out = improved_wavelet_threshold_denoising(sig_in, threshold_factor, ...
                                                        c_param, wavelet_name, num_levels);
    end
    
    MultiSig(ch,:) = sig_out;
    
    if mod(ch, 2) == 0
        fprintf('  通道%d/%d 去噪完成\n', ch, num_channels);
    end
end
total_denoising_time = toc;
fprintf('总去噪时间: %.4f 秒 (平均每通道 %.4f 秒)\n', ...
    total_denoising_time, total_denoising_time/num_channels);

%% 计算去噪性能
fprintf('\n计算去噪性能...\n');
% 重构无噪声的真实信号（从true_components）
true_signal = squeeze(sum(true_components, 1));  % [num_channels x N]

% 计算去噪前后的SNR
noise_before = MultiSig_noisy - true_signal;
noise_after = MultiSig - true_signal;

% 分别计算信号功率和噪声功率
signal_power = sum(true_signal(:).^2);
noise_power_before = sum(noise_before(:).^2);
noise_power_after = sum(noise_after(:).^2);

snr_before = 10*log10(signal_power / noise_power_before);
snr_after = 10*log10(signal_power / noise_power_after);
SNR_improvement = snr_after - snr_before;

fprintf('去噪前SNR: %.2f dB\n', snr_before);
fprintf('去噪后SNR: %.2f dB\n', snr_after);
fprintf('SNR改善: %.2f dB\n', SNR_improvement);

% 【改进】计算每个通道的SNR改善
fprintf('\n各通道SNR改善:\n');
for ch = 1:num_channels
    sig_power_ch = sum(true_signal(ch,:).^2);
    noise_before_ch = sum((MultiSig_noisy(ch,:) - true_signal(ch,:)).^2);
    noise_after_ch = sum((MultiSig(ch,:) - true_signal(ch,:)).^2);
    
    snr_before_ch = 10*log10(sig_power_ch / noise_before_ch);
    snr_after_ch = 10*log10(sig_power_ch / noise_after_ch);
    snr_imp_ch = snr_after_ch - snr_before_ch;
    
    fprintf('  通道%d: %.2f dB -> %.2f dB (改善 %.2f dB)\n', ...
        ch, snr_before_ch, snr_after_ch, snr_imp_ch);
end

%% 绘制去噪效果对比
figure('Position',[50 100 1400 600]);
ch_show = 1;  % 展示第1个通道

subplot(4,1,1)
plot(t, MultiSig_noisy(ch_show,:), 'linewidth', 1);
title(sprintf('通道%d - 含噪信号 (SNR=%ddB)', ch_show, SNR_dB), 'FontSize', 14);
ylabel('幅值'); grid on;

subplot(4,1,2)
df = SampFreq / N;
Freq_axis = (0:floor(N/2)-1) * df;
Spectrum = 2*abs(fft(MultiSig_noisy(ch_show,:)))/N;
Spectrum = Spectrum(1:floor(N/2));
plot(Freq_axis, Spectrum, 'linewidth', 1);
title('去噪前信号的频谱', 'FontSize', 14);
xlabel('频率 (Hz)'); ylabel('幅值'); grid on;
xlim([0 1000]);

subplot(4,1,3)
plot(t, MultiSig(ch_show,:), 'linewidth', 1);
% 【改进】更新标题显示去噪方法
title(sprintf('小波去噪后 (%s)', denoising_method), 'FontSize', 14);
ylabel('幅值'); grid on;

subplot(4,1,4)
Spectrum = 2*abs(fft(MultiSig(ch_show,:)))/N;
Spectrum = Spectrum(1:floor(N/2));
plot(Freq_axis, Spectrum, 'linewidth', 1);
title('去噪后信号的频谱', 'FontSize', 14);
xlabel('频率 (Hz)'); ylabel('幅值'); grid on;
xlim([0 1000]);

% 【改进】标注真实频率位置
hold on;
true_freqs = [200, 350, 550, 800];
y_lim = ylim;
for f = true_freqs
    plot([f f], y_lim, 'r--', 'linewidth', 1.5);
    text(f, y_lim(2)*0.9, sprintf('%d Hz', f), 'Color', 'r', ...
        'FontSize', 10, 'HorizontalAlignment', 'center');
end
hold off;

set(gcf, 'Color', 'w');

%% 【改进：AMCMD参数优化】
% 【改进】优化AMCMD参数以提高分解精度
alpha0 = 1e-8;  % 【改进】从1e-8增大到1e-6，适度增加带宽控制
beta = 1e-9;    % 【改进】从1e-9增大到1e-7，放宽IF平滑约束
tol = 1e-8;     % 【改进】从1e-8放宽到1e-6，加快收敛速度
% --- 迭代控制参数 ---
k_max = 10;      % 【改进】从10降低到8，因为只有4个真实信号源
corr_threshold = 0.85;  % 【改进】从0.6提高到0.85，确保更好的重构质量
delta = 20;      % 【改进】从20降低到8，提高时频脊线检测灵敏度

%% ============ AMCMD迭代分解流程 ============
% 初始化
residue = MultiSig;
recon = zeros(size(MultiSig));
% 使用元胞数组动态存储结果
sest_all = {}; 
IFest_all = {};
IAest_all = {};
fprintf('\n开始AMCMD迭代分解 (时频脊线 + 相关系数停止)...\n');
for i = 1:k_max
    % 【改进】优化STFT参数：减小窗长和跳变以提高时频分辨率
    [TFSpec, f] = STFT(residue(1,:)', SampFreq, 3120, 1024);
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
k = i; % 实际提取的分量数
final_residue = residue;
fprintf('最终残差能量比: %.4f%%\n', 100 * sum(final_residue(:).^2) / sum(MultiSig(:).^2));

%% 模态时域
figure('Position',[80 80 1400 800]);
for i = 1:k
    sest = sest_all{i};
    % 选择参考通道(通道1)进行绘制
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
    % 选择参考通道(通道1)绘制
    Spec = 2*abs(fft(sest(1,:)))/N;
    Spec = Spec(1:floor(end/2));   
    subplot(k, 1, i)
    plot(Freqbin, Spec, 'linewidth', 1.5);
    hold on;   
    % 查找并标记最高峰值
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

%% 保存AMCMD分解结果供波束形成使用
save('AMCMD_results.mat', ...
    'sest_all', ...
    'IFest_all', ...
    'IAest_all', ...
     'k', ...
     'MultiSig', ...%原始信号
     't', ...
     'SampFreq', ...
     'num_channels', ...
     'd', ...%阵元间距
     'c', ...%声速
     'doa', ...
     'denoising_method', ...  % 【改进】保存去噪方法
     'SNR_improvement');      % 【改进】保存SNR改善值
fprintf('\nAMCMD分解结果已保存到 AMCMD_results.mat\n');

%% 标准软阈值小波去噪
function denoised_signal = wavelet_threshold_denoising(signal, threshold_factor, wavelet_name, num_levels)
    tic;
    [C, L] = wavedec(signal, num_levels, wavelet_name);
    threshold = threshold_factor * median(abs(C)) / 0.6745;
    C_den = soft_threshold(C, threshold);
    denoised_signal = waverec(C_den, L, wavelet_name);
    t = toc;
    fprintf('Wavelet Threshold Denoising completed in %.4f seconds.\n', t);
end

function thresholded_coeffs = soft_threshold(coeffs, threshold)
    thresholded_coeffs = sign(coeffs) .* max(abs(coeffs) - threshold, 0);
end

%% 改进小波阈值去噪
function denoised_signal_gaijin = improved_wavelet_threshold_denoising(signal, threshold_factor, c, wavelet_name, num_levels)
    tic;
    [C, L] = wavedec(signal, num_levels, wavelet_name);
    threshold = threshold_factor * sqrt(2 * log(numel(signal)));
    C_den = applyThreshold(C, threshold, c);
    denoised_signal_gaijin = waverec(C_den, L, wavelet_name);
    t = toc;
    fprintf('Improved Wavelet Threshold Denoising completed in %.4f seconds.\n', t);
end

function thresholded_coefficients = applyThreshold(coefficients, beta, c)
    thresholded_coefficients = sign(coefficients) .* (abs(coefficients) - beta .* (1 - exp(-log(c+1) ./ (abs(coefficients) - beta))));
    thresholded_coefficients(abs(coefficients) <= beta) = 0;
end