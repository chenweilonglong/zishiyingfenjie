function [iniIF, eIF, eIA, IMF] = DDAMCMD(Sig, SampFreq)
% Data-Driven Adaptive Multivariate Chirp Mode Decomposition (DDAMCMD)
% 数据驱动的多通道自适应啁啾模态分解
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

%% 递归提取模态
for i = 1:Kmax
    % AMCMD参数设置
    alpha = 1e-6;  % IF增量平滑参数
    beta = 1e-8;   % 带宽控制参数
    tol = 1e-30;   % 收敛容差
    
    fprintf('正在提取第 %d 个模态...\n', i);
    
    % 数据驱动的IF初始化
    IIF = DDIFI_Multivariate(s, SampFreq);
    iniIF(i, :) = IIF;
    
    % 使用AMCMD提取模态
    [IFest, IAest, sest, iter] = AMCMD(s, SampFreq, IIF, alpha, beta, tol);
    
    EIF(i, :) = IFest;
    EIA(i, :, :) = IAest;
    EIMF(i, :, :) = sest;
    
    % 更新残差
    s = s - sest;
    
    % 停止准则:残差能量判断
    epsilon = sum(s(:).^2) / sum(Sig(:).^2);
    fprintf('  迭代 %d 次收敛, 残差能量比: %.6f\n', iter, epsilon);
    
    if epsilon < 0.1
        fprintf('残差能量低于阈值,停止分解\n');
        break
    end
    
    % 时变低通滤波去噪(用于后续模态提取)
    s = TVLP_Multivariate(s, SampFreq, EIF(i, :), 1.0 * max(EIF(i, :)));
end

%% 输出结果
iniIF = iniIF(1:i, :);
eIF = EIF(1:i, :);
eIA = EIA(1:i, :, :);
IMF = EIMF(1:i, :, :);

fprintf('DDAMCMD完成,共提取 %d 个模态\n', i);

end


%% ========== 子函数1: 多通道数据驱动IF初始化 ==========
function IIF = DDIFI_Multivariate(Sig, SampFreq)
% 多通道信号的数据驱动IF初始化
% 参考DDACMD中的DDIFI方法,扩展到多通道

[M, N] = size(Sig);
beta = 1e-9;  % 平滑参数
iternum = 10;  % 最大迭代次数
IF_history = zeros(iternum, N);

% 初始化联合IF
IIF = ones(1, N) * SampFreq / 2;

for k = 1:iternum
    % 对每个通道估计IF
    IF_channels = zeros(M, N);
    weights = zeros(M, N);
    
    for m = 1:M
        % 基于导数归一化的IF估计
        IF_channels(m, :) = IF_DN(Sig(m, :), SampFreq, beta);
        % 权重为瞬时功率(信号平方)
        weights(m, :) = Sig(m, :).^2 + eps;
    end
    
    % 功率加权平均得到联合IF
    IF_weighted = sum(weights .* IF_channels, 1) ./ sum(weights, 1);
    IF_history(k, :) = IF_weighted;
    
    % 对所有通道应用时变低通滤波
    for m = 1:M
        Sig(m, :) = TVLP(Sig(m, :), SampFreq, IF_weighted, max(IF_weighted));
    end
    
    % 收敛判断
    if k > 1
        delta = abs(norm(IF_history(k, :)) - norm(IIF)) / (norm(IIF) + eps);
        if delta < 0.01
            break
        end
    end
    IIF = IF_weighted;
end

IIF = IF_history(k, :);
end


%% ========== 子函数2: 基于导数归一化的IF估计 ==========
function IF = IF_DN(Sig, SampFreq, beta)
% 基于导数归一化的IF估计
% 参考DDACMD论文方法

% 1. 微分增强高频分量
Sig_diff = Differ(Sig, 1/SampFreq);

% 2. 提取极值点
[~, maxVec, ~] = findev(Sig_diff);
[~, minVec, ~] = findev(-Sig_diff);

% 合并并排序极值点
mv = [maxVec, minVec];
MV = sort(mv);
ms = length(MV);

% 处理极值点过少的情况
if ms < 2
    IF = ones(1, length(Sig)) * SampFreq / 4;
    return
end

% 3. 归一化操作
N = length(Sig);
g = zeros(1, N);

for i = 1:ms-1
    % 局部幅值和局部均值
    LAV = abs(Sig_diff(MV(i)) - Sig_diff(MV(i+1))) / 2;
    LM = (Sig_diff(MV(i)) + Sig_diff(MV(i+1))) / 2;
    
    if LAV < eps
        LAV = eps;
    end
    
    % 归一化
    idx = MV(i):MV(i+1);
    g(idx) = (Sig_diff(idx) - LM) / LAV;
end

% 处理边界
if MV(1) > 1
    g(1:MV(1)) = g(MV(1));
end
if MV(end) < N
    g(MV(end):N) = g(MV(end));
end

% 4. 反余弦计算IF
theta = arccos(g);  % 使用提供的arccos函数
IF = Differ(theta, 1/SampFreq);

% 5. 平滑IF
IF = curvesmooth(IF, beta);  % 使用提供的curvesmooth函数
IF = real(IF);
IF = max(IF, 0);  % 确保IF非负

end


%% ========== 子函数3: 时变低通滤波(单通道) ==========
function s = TVLP(Sig, SampFreq, EIF, Cpass)
% 时变低通滤波器
% 参考DDACMD中的TVLP函数

N = length(Sig);
t = (0:N-1) / SampFreq;

% 解调
phase = 2*pi * cumtrapz(t, EIF - Cpass);
Sig_analytic = hilbert(Sig);
Sig_demod = Sig_analytic .* exp(-1j * phase);

% 低通滤波
if exist('lowpass', 'file') == 2
    % 如果有lowpass函数(R2018a+)
    s1 = lowpass(Sig_demod, Cpass, SampFreq);
else
    % 使用提供的low_filter函数
    s1_real = low_filter(real(Sig_demod), Cpass, SampFreq);
    s1_imag = low_filter(imag(Sig_demod), Cpass, SampFreq);
    s1 = s1_real + 1j * s1_imag;
end

% 调制回来
s2 = s1 .* exp(1j * phase);
s = real(s2);

end


%% ========== 子函数4: 时变低通滤波(多通道) ==========
function s = TVLP_Multivariate(Sig, SampFreq, EIF, Cpass)
% 多通道时变低通滤波

[M, N] = size(Sig);
s = zeros(M, N);

for m = 1:M
    s(m, :) = TVLP(Sig(m, :), SampFreq, EIF, Cpass);
end

end