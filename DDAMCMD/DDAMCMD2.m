function [iniIF, eIF, eIA, IMF] = DDAMCMD2(Sig, SampFreq)
% Data-Driven Adaptive Multivariate Chirp Mode Decomposition (DDAMCMD)
% 数据驱动的多通道自适应啁啾模态分解 - 改进版
%
% 输入参数:
%   Sig: 多通道测量信号矩阵 [M × N] 或 [N × M]
%   SampFreq: 采样频率
%
% 输出参数:
%   iniIF: 初始瞬时频率 [K × N]
%   eIF: 最终估计的瞬时频率 [K × N]
%   eIA: 最终估计的瞬时幅值 [K × M × N]
%   IMF: 最终估计的信号模态 [K × M × N]

%% 输入数据标准化处理
[mm, nn] = size(Sig);
if mm > nn  % 如果行数 > 列数,转置为 [M × N]
    Sig = Sig';
end
[M, N] = size(Sig);  % M = 通道数, N = 采样点数

%% 初始化
Kmax = 20;  % 最大模态数
iniIF = zeros(Kmax, N);
EIF = zeros(Kmax, N);
EIA = zeros(Kmax, M, N);
EIMF = zeros(Kmax, M, N);

s = Sig;  % 当前残差信号
original_energy = sum(Sig(:).^2);  % 原始信号总能量

%% 递归提取模态
for i = 1:Kmax
    fprintf('正在提取第 %d 个模态...\n', i);
    
    % 动态调整参数(越往后参数越宽松)
    if i == 1
        alpha = 1e-7;   % 第一个模态:更严格的平滑
        beta = 1e-9;    % 更窄的带宽
    elseif i == 2
        alpha = 5e-7;
        beta = 5e-9;
    else
        alpha = 1e-6;
        beta = 1e-8;
    end
    tol = 1e-8;  % 放宽收敛容差
    
    % 数据驱动的IF初始化(改进版)
    IIF = DDIFI_Multivariate_V2(s, SampFreq, i);
    iniIF(i, :) = IIF;
    
    % 使用AMCMD提取模态
    [IFest, IAest, sest, iter] = AMCMD(s, SampFreq, IIF, alpha, beta, tol);
    
    % 检查是否收敛
    if iter >= 1000
        fprintf('  警告: 达到最大迭代次数,可能未收敛\n');
    end
    
    EIF(i, :) = IFest;
    EIA(i, :, :) = IAest;
    EIMF(i, :, :) = sest;
    
    % 计算当前模态能量
    mode_energy = sum(sest(:).^2);
    mode_ratio = mode_energy / original_energy;
    
    % 更新残差
    s = s - sest;
    residual_energy = sum(s(:).^2);
    epsilon = residual_energy / original_energy;
    
    fprintf('  迭代 %d 次收敛\n', iter);
    fprintf('  当前模态能量占比: %.4f\n', mode_ratio);
    fprintf('  残差能量比: %.6f\n', epsilon);
    
    % 改进的停止准则
    if epsilon < 0.05  % 降低阈值
        fprintf('残差能量低于5%%,停止分解\n');
        break
    end
    
    % 额外停止准则:模态能量太小
    if mode_ratio < 0.01 && i > 2
        fprintf('模态能量过小(<1%%),停止分解\n');
        break
    end
    
    % 时变低通滤波去噪(仅对能量较大的残差进行)
    if epsilon > 0.1
        s = TVLP_Multivariate(s, SampFreq, EIF(i, :), 0.8 * max(EIF(i, :)));
    end
end

%% 输出结果
iniIF = iniIF(1:i, :);
eIF = EIF(1:i, :);
eIA = EIA(1:i, :, :);
IMF = EIMF(1:i, :, :);

fprintf('\nDDAMCMD完成,共提取 %d 个模态\n', i);

end


%% ========== 子函数1: 改进的多通道数据驱动IF初始化 ==========
function IIF = DDIFI_Multivariate_V2(Sig, SampFreq, mode_index)
% 改进的多通道信号数据驱动IF初始化
% mode_index: 当前模态索引,用于调整参数

[M, N] = size(Sig);

% 根据模态索引调整参数
if mode_index == 1
    beta = 1e-10;   % 第一个模态:更强平滑
    iternum = 8;
else
    beta = 5e-10;
    iternum = 6;    % 后续模态减少迭代
end

% 初始化:使用频域能量质心估计
IIF = estimate_initial_IF(Sig, SampFreq);
IF_history = zeros(iternum, N);

for k = 1:iternum
    IF_channels = zeros(M, N);
    weights = zeros(M, N);
    
    for m = 1:M
        % 对每个通道估计IF
        [IF_m, weight_m] = IF_DN_Robust(Sig(m, :), SampFreq, beta);
        IF_channels(m, :) = IF_m;
        weights(m, :) = weight_m;
    end
    
    % 加权平均(使用归一化权重)
    weights_sum = sum(weights, 1) + eps;
    IF_weighted = sum(weights .* IF_channels, 1) ./ weights_sum;
    
    % 额外平滑
    IF_weighted = smooth_IF(IF_weighted, beta);
    IF_history(k, :) = IF_weighted;
    
    % 时变低通滤波
    for m = 1:M
        Sig(m, :) = TVLP(Sig(m, :), SampFreq, IF_weighted, max(IF_weighted));
    end
    
    % 收敛判断
    if k > 2
        % 使用相对变化率
        delta = norm(IF_history(k, :) - IF_history(k-1, :)) / (norm(IF_history(k-1, :)) + eps);
        if delta < 0.015  % 放宽收敛判据
            fprintf('    IF初始化在第%d次迭代收敛 (delta=%.6f)\n', k, delta);
            break
        end
    end
    IIF = IF_weighted;
end

IIF = IF_history(min(k, iternum), :);

% 后处理:去除异常值
IIF = remove_outliers(IIF, SampFreq);

end


%% ========== 子函数2: 频域初始估计 ==========
function IF_init = estimate_initial_IF(Sig, SampFreq)
% 使用频域能量质心估计初始IF

[M, N] = size(Sig);
IF_init = zeros(1, N);

for n = 1:N
    % 对每个时间点,使用短时窗口估计频率
    win_len = min(128, N);
    n_start = max(1, n - win_len/2);
    n_end = min(N, n + win_len/2);
    
    freq_estimates = zeros(M, 1);
    for m = 1:M
        segment = Sig(m, n_start:n_end);
        
        % FFT估计主频
        nfft = 2^nextpow2(length(segment));
        Y = fft(segment, nfft);
        P = abs(Y(1:nfft/2+1)).^2;
        f = SampFreq * (0:nfft/2) / nfft;
        
        % 能量质心
        [~, max_idx] = max(P);
        freq_estimates(m) = f(max_idx);
    end
    
    % 取中位数作为初始估计
    IF_init(n) = median(freq_estimates);
end

% 平滑初始估计
IF_init = smooth_IF(IF_init, 1e-9);

end


%% ========== 子函数3: 鲁棒的IF估计 ==========
function [IF, weight] = IF_DN_Robust(Sig, SampFreq, beta)
% 改进的基于导数归一化的IF估计,返回IF和可信度权重

% 预处理:去除趋势
Sig = detrend(Sig);

% 1. 微分
Sig_diff = Differ(Sig, 1/SampFreq);

% 2. 提取极值点(改进)
[~, maxVec, ~] = findev(Sig_diff);
[~, minVec, ~] = findev(-Sig_diff);

mv = [maxVec, minVec];
MV = sort(mv);
ms = length(MV);

N = length(Sig);

% 处理极值点过少
if ms < 3
    % 使用频域估计
    IF = estimate_IF_fft(Sig, SampFreq);
    weight = ones(1, N) * 0.1;  % 低可信度
    return
end

% 3. 改进的归一化
g = zeros(1, N);
local_quality = ones(1, N);  % 局部质量指标

for i = 1:ms-1
    idx = MV(i):MV(i+1);
    
    LAV = abs(Sig_diff(MV(i)) - Sig_diff(MV(i+1))) / 2;
    LM = (Sig_diff(MV(i)) + Sig_diff(MV(i+1))) / 2;
    
    % 质量评估:幅值越大,质量越高
    if LAV > eps
        g(idx) = (Sig_diff(idx) - LM) / LAV;
        local_quality(idx) = min(LAV / (max(abs(Sig_diff)) + eps), 1);
    else
        g(idx) = 0;
        local_quality(idx) = 0.1;
    end
end

% 边界处理
if MV(1) > 1
    g(1:MV(1)) = g(MV(1));
    local_quality(1:MV(1)) = local_quality(MV(1));
end
if MV(end) < N
    g(MV(end):N) = g(MV(end));
    local_quality(MV(end):N) = local_quality(MV(end));
end

% 4. 反余弦
theta = arccos(g);

% 5. IF计算
IF = Differ(theta, 1/SampFreq);
IF = real(IF);

% 6. 平滑
IF = curvesmooth(IF, beta);
IF = max(IF, 0);  % 非负约束

% 7. 计算权重(基于局部质量和IF平滑度)
weight = local_quality .* exp(-abs(Differ(IF, 1/SampFreq)) / SampFreq);
weight = max(weight, 0.01);  % 最小权重

end


%% ========== 子函数4: FFT频率估计 ==========
function IF = estimate_IF_fft(Sig, SampFreq)
% 基于短时FFT的频率估计

N = length(Sig);
IF = zeros(1, N);
win_len = min(256, N);

for n = 1:N
    n_start = max(1, n - win_len/2);
    n_end = min(N, n + win_len/2);
    segment = Sig(n_start:n_end);
    
    % FFT
    nfft = 2^nextpow2(length(segment));
    Y = fft(segment .* hamming(length(segment))', nfft);
    P = abs(Y(1:nfft/2+1)).^2;
    f = SampFreq * (0:nfft/2) / nfft;
    
    % 主峰频率
    [~, max_idx] = max(P);
    IF(n) = f(max_idx);
end

% 平滑
IF = smooth_IF(IF, 1e-9);

end


%% ========== 子函数5: IF平滑 ==========
function IF_smooth = smooth_IF(IF, beta)
% 对IF进行平滑处理

N = length(IF);
if N < 3
    IF_smooth = IF;
    return
end

e = ones(N, 1);
e2 = -2 * e;
oper = spdiags([e e2 e], 0:2, N-2, N);
opedoub = oper' * oper;

lambda = 1 / beta;
IF_smooth = (speye(N) + lambda * opedoub) \ IF(:);
IF_smooth = IF_smooth';
IF_smooth = max(IF_smooth, 0);

end


%% ========== 子函数6: 去除异常值 ==========
function IF_clean = remove_outliers(IF, SampFreq)
% 去除IF中的异常值

N = length(IF);
IF_clean = IF;

% 使用中值滤波检测异常
window = min(21, N);
IF_median = medfilt1(IF, window);

% 标记异常点
threshold = 0.3 * SampFreq;  % 异常阈值
outliers = abs(IF - IF_median) > threshold;

% 替换异常点
if any(outliers)
    IF_clean(outliers) = IF_median(outliers);
    fprintf('    检测到%d个异常IF值并已修正\n', sum(outliers));
end

end


%% ========== 子函数7: 时变低通滤波(单通道) ==========
function s = TVLP(Sig, SampFreq, EIF, Cpass)
% 时变低通滤波器

N = length(Sig);
t = (0:N-1) / SampFreq;

% 确保Cpass合理
Cpass = min(Cpass, SampFreq/2.5);
Cpass = max(Cpass, 1);

% 解调
phase = 2*pi * cumtrapz(t, EIF - Cpass);
Sig_analytic = hilbert(Sig);
Sig_demod = Sig_analytic .* exp(-1j * phase);

% 低通滤波
try
    if exist('lowpass', 'file') == 2
        s1 = lowpass(Sig_demod, Cpass, SampFreq);
    else
        s1_real = low_filter(real(Sig_demod), Cpass, SampFreq);
        s1_imag = low_filter(imag(Sig_demod), Cpass, SampFreq);
        s1 = s1_real + 1j * s1_imag;
    end
catch
    % 如果滤波失败,返回原信号
    s = Sig;
    return;
end

% 调制回来
s2 = s1 .* exp(1j * phase);
s = real(s2);

end


%% ========== 子函数8: 时变低通滤波(多通道) ==========
function s = TVLP_Multivariate(Sig, SampFreq, EIF, Cpass)
% 多通道时变低通滤波

[M, N] = size(Sig);
s = zeros(M, N);

for m = 1:M
    s(m, :) = TVLP(Sig(m, :), SampFreq, EIF, Cpass);
end

end