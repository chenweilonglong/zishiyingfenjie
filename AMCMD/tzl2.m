%% 弧度+FFT峰值+直接
clc
clear
close all

%% 生成多通道阵列信号
num_channels = 10;  % 阵元数
SampFreq = 2000;    % fs
N = 2000;            % 快拍数
t = (0:N-1)/SampFreq;

% 声速和波长 
c = 1500;            % m/s
f_max = 800;
lambda = c / f_max;
d = lambda / 2;     % 间距

% DOA 
doa = [20, 28, 42, 66];
doa_rad = deg2rad(doa);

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
SNR_dB = -5;        % 信噪比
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
% 加噪声
MultiSig = awgn(MultiSig, SNR_dB, 'measured');

% true_components [4 x 10 x 500]
true_components = zeros(4, num_channels, N);
for ch = 1:num_channels
    tau1 = (ch-1) * d * sin(doa_rad(1)) / c;
    tau2 = (ch-1) * d * sin(doa_rad(2)) / c;
    tau3 = (ch-1) * d * sin(doa_rad(3)) / c;
    tau4 = (ch-1) * d * sin(doa_rad(4)) / c;
    
    true_components(1,ch,:) = exp(-0.3*t) .* cos(2*pi*(200*(t-tau1) - 25/(50*pi)*cos(50*pi*(t-tau1))));
    true_components(2,ch,:) = exp(-0.6*t) .* cos(2*pi*(350*(t-tau2) - 20/(40*pi)*cos(40*pi*(t-tau2))));
    true_components(3,ch,:) = exp(-0.35*t) .* cos(2*pi*(550*(t-tau3) - 40/(80*pi)*cos(80*pi*(t-tau3))));
    true_components(4,ch,:) = exp(-0.5*t) .* cos(2*pi*(800*(t-tau4) - 15/(30*pi)*cos(30*pi*(t-tau4))));
end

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
alpha0 = 1e-4;  % 带宽控制参数
beta = 1e-7;    % IF平滑参数
tol = 1e-8;     % 收敛容差
k_max = 10;     % 最大分解模态数
corr_threshold = 0.9;  % 整体相关系数停止阈值
%% ============ 3.AMCMD迭代分解流程 ============
residue = MultiSig;
recon = zeros(size(MultiSig));

% 使用元胞数组动态存储结果
sest_all = {}; 
IFest_all = {};
IAest_all = {};

% 为FFT峰值搜索预先计算频率轴
N = size(MultiSig, 2);
Freqbin = linspace(0, SampFreq/2, floor(N/2));

fprintf('\n开始AMCMD迭代分解 (FFT峰值 + 相关系数停止)\n');
for i = 1:k_max
    % 1. 选择参考通道(例如通道1)的残差信号
    ref_residue = residue(1, :); 
    % 2. 计算其频谱，并找到能量最高的峰值频率
    %    注意：这里我们只关心峰值位置，所以不需要对幅值进行精确的归一化
    Spec = abs(fft(ref_residue));
    Spec = Spec(1:floor(N/2)); % 只取正频率部分
    [~, max_idx] = max(Spec);
    peak_freq = Freqbin(max_idx); % 将峰值索引转换为实际频率(Hz)
    % 3. 将找到的峰值频率作为一个恒定值，作为所有通道的联合初始IF
    iniIF = peak_freq * ones(1, N);
    fprintf('第%d次迭代: 使用峰值频率 %.2f Hz 作为初始IF\n', i, peak_freq);    
    % 4. 调用多通道AMCMD函数进行分解*
    [IFest, IAest, sest, ~] = AMCMD(residue, SampFreq, iniIF, alpha0, beta, tol);   
    % 5. 动态存储该模态的分解结果*
    sest_all{i} = sest;
    IFest_all{i} = IFest;
    IAest_all{i} = IAest;       
    % 6. 更新残差信号和重构信号*
    residue = residue - sest;
    recon = recon + sest;   
    % 7. 计算并检查总体相关系数作为停止准则*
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
%% 绘制分解后各模态的频谱
figure('Position',[100 100 1400 800]);
df = SampFreq / N;
Freqbin = (0:floor(N/2)-1) * df;
for i = 1:num_components_est
    sest = sest_all{i};    
    % 选择参考通道(通道1)绘制
    Spec = 2*abs(fft(sest(1,:)))/N;
    Spec = Spec(1:floor(end/2));    
    subplot(num_components_est, 1, i)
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
    if i == num_components_est
        xlabel('频率 (Hz)', 'FontSize', 14);
    end
end
set(gcf, 'Color', 'w');
fprintf('\n开始进行分解结果与真实分量的匹配与评估...\n');

% --- 1. 定义所需变量 ---
% 从脚本已有的变量中获取真实源的数量
num_true_sources = length(doa); 
% 确定用于评估的模态数量，以防分解数与真实数不一致
eval_count = min(num_components_est, num_true_sources);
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
save('AMCMD_results.mat', 'sest_all', 'IFest_all', 'IAest_all', ...
     'num_components_est', 'MultiSig', 't', 'SampFreq', ...
     'num_channels', 'd', 'c', 'doa');
fprintf('\nAMCMD分解结果已保存到 AMCMD_results.mat\n');