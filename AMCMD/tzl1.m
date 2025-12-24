%% 弧度＋时频脊线+间接+相关系数
clc
clear
close all

%% 生成多通道阵列信号
num_channels = 10;  % 阵元数
SampFreq = 2000;    % fs
N = 2000;            % 快拍数
t = (0:N-1)/SampFreq;
SNR_dB = 10;        % 信噪比
% 声速和波长
c = 1500;            % m/s
f_max = 800;
lambda = c / f_max;
d = lambda / 2;     % 间距
% DOA 
doa = [1, 25, 36, 49];
doa_rad = deg2rad(doa);
% 真实IF (共享，所有通道)
IF1 = 200 + 25*sin(50*pi*t);
IF2 = 350 + 20*sin(40*pi*t);
IF3 = 550 + 40*sin(80*pi*t);
IF4 = 800 + 15*sin(30*pi*t);
true_IFs = {IF1, IF2, IF3, IF4};
% 源信号衰减 (标准)
decay = {exp(-0.3*t), exp(-0.6*t), exp(-0.35*t), exp(-0.5*t)};
% 计算相位积分
phases = cell(1,4);
for k=1:4
    phases{k} = 2*pi * cumtrapz(t, true_IFs{k});
end
% 生成参考源
sources = zeros(4, N);
for k=1:4
    sources(k,:) = decay{k} .* cos(phases{k});
end
% 生成MultiSig [10 x 500]
MultiSig = zeros(num_channels, N);
for ch=1:num_channels
    for k=1:4
        % 计算per ch per k 的延迟
        theta_k = doa_rad(k);
        delay_k_ch = (ch-1) * d * sin(theta_k) / c;  
        % 延迟信号: interp1移位
        sig_k_delayed = interp1(t, sources(k,:), t + delay_k_ch, 'linear', 'extrap');
        MultiSig(ch,:) = MultiSig(ch,:) + sig_k_delayed;
    end
end
% SNR_dB = 10;
% MultiSig = awgn(MultiSig, SNR_dB, 'measured');
% true_components [4 x 10 x 500]
true_components = zeros(4, num_channels, N);
for k=1:4
    for ch=1:num_channels
        delay_k_ch = (ch-1) * d * sin(doa_rad(k)) / c;%delay_k_ch = 路径差 / 速度 = (ch-1) * d * sin(theta_k) / c
        true_components(k,ch,:) = interp1(t, sources(k,:), t + delay_k_ch, 'linear', 'extrap');
    end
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
alpha0 = 2e-4;  % 带宽控制参数
beta = 5e-6;    % IF平滑参数
tol = 1e-8;     % 收敛容差
k_max = 10;     % 最大分解模态数
corr_threshold = 0.9;  % 整体相关系数停止阈值
delta = 20; % 时频脊线搜索参数
%% ============ 3.AMCMD迭代分解流程 ============
% 初始化
residue = MultiSig;
recon = zeros(size(MultiSig));
% 使用元胞数组动态存储结果
sest_all = {}; 
IFest_all = {};
IAest_all = {};
fprintf('\n开始AMCMD迭代分解 (时频脊线 + 相关系数停止)\n');
for i = 1:k_max
    % 1. 对参考通道(通道1)的残差信号计算时频脊线，作为所有通道的联合初始IF
    %    确保残差信号是行向量输入给STFT
    [TFSpec, f] = STFT(residue(1,:)', SampFreq, 1024, 256);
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
k = i; % 实际提取的分量数
final_residue = residue;
fprintf('最终残差能量比: %.4f%%\n', 100 * sum(final_residue(:).^2) / sum(MultiSig(:).^2));

%%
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

fprintf('\n开始进行分解结果与真实分量的匹配与评估...\n');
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
matched_pairs = zeros(1, eval_count); % 存储匹配结果: matched_pairs(i)=j -> 估计i匹配真实j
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