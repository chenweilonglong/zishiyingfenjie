%% 角度+时频脊线+NLmeans去噪
clc
clear
close all

%% 生成多通道阵列信号
num_channels = 10;   % 阵元数
SampFreq = 2000;     % fs
N = 2000;            % 快拍数
t = (0:N-1)/SampFreq;% 2000 个点的时间序列
SNR_dB = 5;         % 信噪比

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
% MultiSig = awgn(MultiSig, SNR_dB, 'measured');
% true_components [4 x 10 x 500]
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
IF1 = 200 + 25*sin(50*pi*t);
IF2 = 350 + 20*sin(40*pi*t);
IF3 = 550 + 40*sin(80*pi*t);
IF4 = 800 + 15*sin(30*pi*t);
true_IFs = {IF1, IF2, IF3, IF4};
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

% %% ========== NLM去噪 ==========
% fprintf('\n应用NLM去噪...\n');
% % NLM参数设置
% lambda = 0.5;      %低SNR需要更强去噪
% P = 1000;            
% PatchHW = 10;       
% % 保存原始含噪信号
% MultiSig_noisy = MultiSig;
% % 对每个通道独立去噪
% for ch = 1:num_channels
%     sig_in = MultiSig(ch,:);  % 确保是行向量
%     [sig_out, ~] = NLM_1dDarbon_Modified(sig_in, lambda, P, PatchHW);
%     MultiSig(ch,:) = sig_out(:)';  % 强制转为行向量
%     if mod(ch, 2) == 0
%         fprintf('  通道%d/%d 去噪完成\n', ch, num_channels);
%     end 
% end
% 
% fprintf('\n计算去噪性能...\n');
% % 重构无噪声的真实信号（从true_components）
% true_signal = squeeze(sum(true_components, 1));  % [num_channels x N]
% 
% % 计算去噪前后的SNR
% noise_before = MultiSig_noisy - true_signal;
% noise_after = MultiSig - true_signal;
% snr_before = 10*log10(sum(true_signal(:).^2) / sum(noise_before(:).^2));
% snr_after = 10*log10(sum(true_signal(:).^2) / sum(noise_after(:).^2));
% SNR_improvement = snr_after - snr_before;
% 
% fprintf('去噪前SNR: %.2f dB\n', snr_before);
% fprintf('去噪后SNR: %.2f dB\n', snr_after);
% fprintf('SNR改善: %.2f dB\n', SNR_improvement);
% % %% 绘制去噪效果对比（可选）
% figure('Position',[50 100 1400 600]);
% ch_show = 1;  % 展示第1个通道
% subplot(4,1,1)
% plot(t, MultiSig_noisy(ch_show,:), 'linewidth', 1);
% title(sprintf('通道%d - 含噪信号 (SNR=%ddB)', ch_show, SNR_dB), 'FontSize', 14);
% ylabel('幅值'); grid on;
% 
% subplot(4,1,2)
% N = length(t);
% df = SampFreq / N;
% Freq_axis = (0:floor(N/2)-1) * df;
% Spectrum = 2*abs(fft(MultiSig_noisy(ch_show,:)))/N;
% Spectrum = Spectrum(1:floor(N/2));
% plot(Freq_axis, Spectrum, 'linewidth', 1);
% title('去噪前信号的频谱', 'FontSize', 14);
% xlabel('频率 (Hz)'); ylabel('幅值'); grid on;
% xlim([0 1000]);
% 
% subplot(4,1,3)
% plot(t, MultiSig(ch_show,:), 'linewidth', 1);
% title('NLM去噪后', 'FontSize', 14);
% ylabel('幅值'); grid on;
% 
% subplot(4,1,4)
% N = length(t);
% df = SampFreq / N;
% Freq_axis = (0:floor(N/2)-1) * df;
% Spectrum = 2*abs(fft(MultiSig(ch_show,:)))/N;
% Spectrum = Spectrum(1:floor(N/2));
% plot(Freq_axis, Spectrum, 'linewidth', 1);
% title('去噪后信号的频谱', 'FontSize', 14);
% xlabel('频率 (Hz)'); ylabel('幅值'); grid on;
% xlim([0 1000]);
% set(gcf, 'Color', 'w');

%% AMCMD参数设置
alpha0 = 1e-6;  % 带宽控制参数
beta = 1e-9;    % IF平滑参数
tol = 1e-8;     % 收敛容差
% --- 迭代控制参数 ---
k_max = 10;  % 最大分解模态数
corr_threshold = 0.9;  % 整体相关系数停止阈值
delta = 20; % 时频脊线搜索参数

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
    % 1. 对参考通道(通道1)的残差信号计算时频脊线，作为所有通道的联合初始IF
    [TFSpec, f] = STFT(residue(1,:)', SampFreq, 1024, 512);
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
% --- 1. 定义所需变量 ---
% 从脚本已有的变量中获取真实源的数量
num_true_sources = length(doa); 
% 确定用于评估的模态数量，以防分解数与真实数不一致
eval_count = min(k, num_true_sources);
% --- 2. 计算相关性矩阵 ---
% 使用参考通道 (通道1) 的信号进行相关性计算
correlation_matrix = zeros(eval_count, num_true_sources);
for i = 1:eval_count % 遍历每个估计的分量
    est_ref_signal = sest_all{i}(1, :);
    for j = 1:num_true_sources % 遍历每个真实的分量
        true_ref_signal = squeeze(true_components(j, 1, :))'; 
        correlation_matrix(i, j) = abs(corr(est_ref_signal', true_ref_signal'));
    end
end
% --- 3. 寻找最佳匹配 ---
matched_pairs = zeros(1, eval_count);       % 存储匹配结果: matched_pairs(i)=j -> 估计i匹配真实j
used_true = zeros(1, num_true_sources);     % 标记真实分量是否已被匹配
for i = 1:eval_count
    max_corr = -1;
    best_match = 0;
    for j = 1:num_true_sources
        if ~used_true(j) && correlation_matrix(i, j) > max_corr
            max_corr = correlation_matrix(i, j);
            best_match = j;
        end
    end
    if best_match ~= 0
        matched_pairs(i) = best_match;
        used_true(best_match) = 1;
    end
end
fprintf('\n匹配结果:\n');
for i = 1:eval_count
    if matched_pairs(i) ~= 0
        fprintf('估计分量 %d  <--->  真实分量 %d  (相关性: %.4f)\n', ...
                i, matched_pairs(i), correlation_matrix(i, matched_pairs(i)));
    end
end
% --- 4. 可视化IF对比 ---
figure('Position', [200 200 1200 800], 'Color', 'w');
sgtitle('真实IF与估计IF的对比', 'FontSize', 20, 'FontWeight', 'bold');
for i = 1:eval_count
    subplot(eval_count, 1, i);
    true_idx = matched_pairs(i);    
    if true_idx == 0
        plot(t, IFest_all{i}, 'b-', 'LineWidth', 1.5, 'DisplayName', sprintf('估计IF %d (未匹配)', i));
    else
        plot(t, true_IFs{true_idx}, 'r--', 'LineWidth', 2.5, 'DisplayName', sprintf('真实IF %d', true_idx));
        hold on;
        plot(t, IFest_all{i}, 'b-', 'LineWidth', 1.5, 'DisplayName', sprintf('估计IF %d', i));
        hold off;
    end    
    legend('show', 'Location', 'best');
    title(sprintf('模态 %d', i), 'FontSize', 14);
    ylabel('频率 (Hz)', 'FontSize', 12);
    grid on;
    set(gca, 'FontSize', 12);
end
xlabel('时间 (s)', 'FontSize', 12);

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
     'doa');
fprintf('\nAMCMD分解结果已保存到 AMCMD_results.mat\n');



%% ========== Phase-difference invariance check (AMCMD) ==========
ref  = 1;                 % 参考通道
edge = 20;                % 去掉边界点(避免端点效应)，可改 20~200 试试
valid_idx = (1+edge):(N-edge);

for i = 1:eval_count
    j = matched_pairs(i);     % 真实源编号
    if j == 0
        continue;
    end

    Xest  = sest_all{i};                         % [M x N]
    Xtrue = squeeze(true_components(j, :, :));   % [M x N]

    % 解析信号：注意 hilbert 默认按列做，所以先转置再转回
    Zest  = hilbert(Xest.').';
    Ztrue = hilbert(Xtrue.').';

    % 通道相对“复相位比”：消掉公共相位，只剩通道差异（阵列关心的）
    Rest  = Zest  .* conj(Zest(ref, :));
    Rtrue = Ztrue .* conj(Ztrue(ref, :));

    % 相位差误差（-pi~pi）：如果相位差保持，应接近0
    phi_err = angle(Rest .* conj(Rtrue));        % [M x N]

    % 可选：幅值太小时相位不稳定，做个mask（阈值你可以自己改）
    w = abs(Rtrue).^2;
    w = w ./ (max(w, [], 2) + eps);
    mask = (w > 0.1);                            % 0.05~0.2 都可试
    mask(:, 1:edge) = false;
    mask(:, end-edge+1:end) = false;

    fprintf('\nMode %d  <-->  True %d\n', i, j);
    for m = 2:num_channels
        e = phi_err(m, mask(m, :));
        mean_e = mean(e);
        rms_e  = sqrt(mean(e.^2));
        fprintf('  ch%-2d: mean(phi_err)=%.3g rad,  rms(phi_err)=%.3g rad\n', m, mean_e, rms_e);
    end
end
%% 可视化相位误差 (建议添加)
figure('Position', [100 100 1000 600], 'Color', 'w');
for i = 1:eval_count
    j = matched_pairs(i);
    if j == 0, continue; end
    
    % 重新计算一遍用于画图 (带Mask)
    Xest  = sest_all{i};
    Xtrue = squeeze(true_components(j, :, :));
    Zest  = hilbert(Xest.').';
    Ztrue = hilbert(Xtrue.').';
    Rest  = Zest  .* conj(Zest(ref, :));
    Rtrue = Ztrue .* conj(Ztrue(ref, :));
    phi_err = angle(Rest .* conj(Rtrue));
    
    subplot(eval_count, 1, i);
    hold on;
    % 画出除参考通道外的所有通道误差
    colors = lines(num_channels);
    for m = 2:num_channels
        plot(t(valid_idx), rad2deg(phi_err(m, valid_idx)), ...
             'Color', [colors(m,:) 0.6], 'LineWidth', 1);
    end
    yline(0, 'k--', 'LineWidth', 1.5);
    title(sprintf('模态 %d (True src %d) 的各通道相对相位误差', i, j), 'FontSize', 12);
    ylabel('相位误差 (度)');
    if i == eval_count, xlabel('时间 (s)'); end
    grid on;
    ylim([-10 10]); % 限制Y轴范围看细节，如果误差大可调整
end
sgtitle('AMCMD 处理引入的通道间相位差误差', 'FontSize', 16);






% %% 角度+时频脊线+NLmeans去噪（改进版：稳健的模态筛选）
% clc; clear; close all;
% 
% %% 参数
% num_channels = 10; SampFreq = 2000; N = 2000;
% t = (0:N-1)/SampFreq;
% c = 1500; f_max = 800; lambda = c/f_max; d = lambda/2;
% doa = [1, 25, 36, 49];
% 
% %% 生成多通道阵列信号（与之前一致）
% MultiSig = zeros(num_channels, N);
% for ch = 1:num_channels
%     tau1 = (ch-1) * d * sind(doa(1)) / c;
%     tau2 = (ch-1) * d * sind(doa(2)) / c;
%     tau3 = (ch-1) * d * sind(doa(3)) / c;
%     tau4 = (ch-1) * d * sind(doa(4)) / c;
%     Sig1 = exp(-0.3*t) .* cos(2*pi*(200*(t-tau1) - 1/(2*pi)*cos(50*pi*(t-tau1))));
%     Sig2 = exp(-0.6*t) .* cos(2*pi*(350*(t-tau2) - 1/(2*pi)*cos(40*pi*(t-tau2))));
%     Sig3 = exp(-0.35*t) .* cos(2*pi*(550*(t-tau3) -1/(2*pi)*cos(80*pi*(t-tau3))));
%     Sig4 = exp(-0.5*t) .* cos(2*pi*(800*(t-tau4) - 1/(2*pi)*cos(30*pi*(t-tau4))));
%     MultiSig(ch,:) = Sig1 + Sig2 + Sig3 + Sig4;
% end
% 
% true_components = zeros(4, num_channels, N);
% for ch = 1:num_channels
%     tau1 = (ch-1) * d * sind(doa(1)) / c;
%     tau2 = (ch-1) * d * sind(doa(2)) / c;
%     tau3 = (ch-1) * d * sind(doa(3)) / c;
%     tau4 = (ch-1) * d * sind(doa(4)) / c;
%     true_components(1,ch,:) = exp(-0.3*t) .* cos(2*pi*(200*(t-tau1) - 1/(2*pi)*cos(50*pi*(t-tau1))));
%     true_components(2,ch,:) = exp(-0.6*t) .* cos(2*pi*(350*(t-tau2) - 1/(2*pi)*cos(40*pi*(t-tau2))));
%     true_components(3,ch,:) = exp(-0.35*t) .* cos(2*pi*(550*(t-tau3) -1/(2*pi)*cos(80*pi*(t-tau3))));
%     true_components(4,ch,:) = exp(-0.5*t) .* cos(2*pi*(800*(t-tau4) - 1/(2*pi)*cos(30*pi*(t-tau4))));
% end
% IF1 = 200 + 25*sin(50*pi*t); IF2 = 350 + 20*sin(40*pi*t);
% IF3 = 550 + 40*sin(80*pi*t); IF4 = 800 + 15*sin(30*pi*t);
% true_IFs = {IF1, IF2, IF3, IF4};
% 
% %% AMCMD 参数
% alpha0 = 1e-6; beta = 1e-9; tol = 1e-8;
% k_max = 10; corr_threshold = 0.9; delta = 20;
% 
% %% AMCMD 迭代（同前，略去中间绘图）
% residue = MultiSig; recon = zeros(size(MultiSig));
% sest_all = {}; IFest_all = {}; IAest_all = {};
% fprintf('\n开始AMCMD迭代分解 (时频脊线 + 相关系数停止)...\n');
% for i = 1:k_max
%     [TFSpec, f] = STFT(residue(1,:)', SampFreq, 1024, 512);
%     index1 = findridges(TFSpec, delta);
%     iniIF = curvesmooth(f(index1), beta);
%     fprintf('第%d次迭代: 初始IF中心频率约为 %.2f Hz\n', i, mean(iniIF));
%     [IFest, IAest, sest, ~] = AMCMD(residue, SampFreq, iniIF, alpha0, beta, tol);
%     sest_all{i} = sest; IFest_all{i} = IFest; IAest_all{i} = IAest;
%     residue = residue - sest; recon = recon + sest;
%     corr_coef = corr(MultiSig(:), recon(:));
%     fprintf('  -> 总体相关系数: %.4f\n', corr_coef);
%     if corr_coef >= corr_threshold, fprintf('\n达到收敛阈值 (%.2f)，停止分解。共提取了 %d 个分量。\n', corr_threshold, i); break; end
% end
% if i == k_max, fprintf('\n达到最大分解数 (%d)，停止分解。\n', k_max); end
% k = i;
% final_residue = residue;
% fprintf('最终残差能量比: %.4f%%\n', 100 * sum(final_residue(:).^2) / sum(MultiSig(:).^2));
% 
% %% 模态主频/能量/相位一致性
% freq_centers = [200 350 550 800];
% freq_tol = 60;
% edge = 20; amp_mask = 0.1; phase_soft_thresh = 0.25; ref = 1;
% mode_info = struct('fc',[],'energy',[],'phase_rms',[],'band',[]);
% for i = 1:k
%     sig = sest_all{i}(1,:);
%     Spec = abs(fft(sig, 4096)); Spec = Spec(1:2048);
%     f_axis = (0:length(Spec)-1) * (SampFreq/4096);
%     [~, idxm] = max(Spec); fc = f_axis(idxm);
%     energy = sum(abs(sest_all{i}(:)).^2);
% 
%     Xest = sest_all{i}; Zest = hilbert(Xest.').'; Rest = Zest .* conj(Zest(ref,:));
%     w = abs(Rest).^2; w = w./(max(w,[],2)+eps);
%     mask = (w > amp_mask); mask(:,1:edge) = false; mask(:,end-edge+1:end) = false;
%     phi_rms = zeros(1,num_channels-1);
%     for m = 2:num_channels
%         e = angle(Rest(m,mask(m,:)));
%         phi_rms(m-1) = sqrt(mean(e.^2));
%     end
% 
%     mode_info(i).fc = fc;
%     mode_info(i).energy = energy;
%     mode_info(i).phase_rms = mean(phi_rms);
%     [dfmin, bidx] = min(abs(fc - freq_centers));
%     mode_info(i).band = (dfmin <= freq_tol) * freq_centers(bidx);
%     if mode_info(i).band == 0, mode_info(i).band = NaN; end
% end
% 
% %% 稳健筛选：每个频段至少一条
% primary_idx = [];
% for b = 1:numel(freq_centers)
%     candidates = find([mode_info.band] == freq_centers(b));
%     if isempty(candidates), continue; end
%     % 按相位 rms 最小排序
%     [~, order_rms] = sort([mode_info(candidates).phase_rms]);
%     best_rms = candidates(order_rms(1));
%     if mode_info(best_rms).phase_rms <= phase_soft_thresh
%         primary_idx(end+1) = best_rms; %#ok<AGROW>
%     else
%         % 若无满足阈值，则按能量最大选一条
%         [~, order_en] = sort([mode_info(candidates).energy], 'descend');
%         primary_idx(end+1) = candidates(order_en(1));
%     end
% end
% primary_idx = unique(primary_idx);
% 
% fprintf('\n模态筛选结果（freq_tol=%.0f Hz, phase_soft_thresh=%.2f rad）:\n', freq_tol, phase_soft_thresh);
% for i = 1:k
%     fprintf('  模态%-2d  fc=%7.2f Hz  band=%6.1f  energy=%.3g  phi_rms=%.3f rad\n', ...
%         i, mode_info(i).fc, mode_info(i).band, mode_info(i).energy, mode_info(i).phase_rms);
% end
% fprintf('选中的 primary_idx = [%s]\n', sprintf('%d ', primary_idx));
% 
% %% 保存
% save('AMCMD_results.mat', ...
%     'sest_all','IFest_all','IAest_all','k', ...
%     'MultiSig','t','SampFreq','num_channels','d','c','doa', ...
%     'mode_info','primary_idx','freq_centers','freq_tol','amp_mask','phase_soft_thresh');
% fprintf('\nAMCMD分解结果已保存到 AMCMD_results.mat\n');