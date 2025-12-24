function [IFest, IAest, sest, iter] = AMCMD(s, fs, eIF, alpha0, beta, tol)
% s     : M×N 多通道信号（每行一个通道）
% fs    : 采样频率
% eIF   : 初始联合 IF（1×N）
% alpha0: 对应论文里的 β（控制带宽）的参数
% beta  : 对应论文里的 α（控制 IF 增量平滑）的参数
% tol   : 收敛阈值 e

%% 输入数据标准化处理
[mm, nn] = size(s);
if mm > nn   % 如果行数 > 列数（即列向量或竖矩阵）
    s = s';  % 转置为行矩阵
end
clear mm nn

[M, N] = size(s);  % M = 通道数, N = 采样点数

% 确保 eIF 是行向量
[kk, nn] = size(eIF);
if kk > nn
    eIF = eIF';
end
clear kk nn

if length(eIF) ~= N
    error('初始IF长度必须与信号长度一致！');
end

%% 初始化
t = (0:N-1)/fs;  % 时间向量
e = ones(N, 1);
e2 = -2*e;

% 构建二阶差分矩阵 Θ (N-2) × N  （式(27)）
oper = spdiags([e e2 e], 0:2, N-2, N);
opedoub = oper' * oper;  % Θ^T Θ

% 构造 Γ = diag(Θ,Θ)，用于 2N 维向量 [p;q]
spzeros = spdiags(zeros(N, 1), 0, N-2, N);
phim = [oper spzeros; spzeros oper];
phidoubm = phim' * phim; % Γ^T Γ

%% 迭代参数设置
iternum   = 1000;                  % 最大迭代次数
IFsetiter = zeros(iternum, N);     % 存储每次迭代的联合 IF
ssetiter  = zeros(iternum, M, N);  % 存储每次迭代的模态 [iter × M × N]
ysetiter  = zeros(iternum, M, 2*N);% 存储每次迭代的解调信号 [iter × M × 2N]

% 每个通道自己的 IF f_{c,k}，式(33)
IFc = repmat(eIF, M, 1);          % M×N，初始化为联合 IF

%% 开始迭代（对应 Algorithm 1 内层 while）
iter = 1;
sDif = tol + 1;
alpha = alpha0;                   % alpha 对应论文中的 β ，同ACMD

while (sDif > tol && iter <= iternum)

    %  D_k = [C_k S_k]（式(8)–(10)）
    phi = 2*pi*cumtrapz(t, eIF);          %  ∫ f_k dt
    cosm = cos(phi);
    sinm = sin(phi);
    Cm = spdiags(cosm(:), 0, N, N);       % diag(cos φ_k)
    Sm = spdiags(sinm(:), 0, N, N);       % diag(sin φ_k)
    Kerm = [Cm Sm];                       % D_k
    Kerdoubm = Kerm' * Kerm;              % D_k^T D_k

    %% 更新每个通道的解调信号 v_{c,k}（式(28)）并重构 g_c（式(29)）
    for m = 1:M
        % v_c = (1/β Γ^TΓ + D^T D)^(-1) D^T g_c
        ym = (1/alpha * phidoubm + Kerdoubm) \ (Kerm' * s(m, :)');

        % 模态信号 g_c = D v_c
        si = Kerm * ym;
        ssetiter(iter, m, :) = si';
        ysetiter(iter, m, :) = ym';
    end

    %% 更新每个通道的 IF（式(30)–(33)）
    % 临时变量
    deltaIF_all = zeros(M, N);  % 每个通道的 IF 增量 Δf_{c,k}
    amp2_all    = zeros(M, N);  % 每个通道的瞬时功率 |a_{c,k}|^2

    for m = 1:M
        % 提取两个解调正交信号 p_c,k 和 q_c,k
        ym_current = squeeze(ysetiter(iter, m, :))';   % 1×(2N)
        ycm = ym_current(1:N);         % p_c,k
        ysm = ym_current(N+1:end);     % q_c,k

        % 计算导数（差分近似） p' 和 q'
        ycmbar = Differ(ycm, 1/fs);
        ysmbar = Differ(ysm, 1/fs);

        %%% IF 增量采用论文式(30) 的形式
        % Δf̃_c,k(t) = [q p' - p q'] / (2π (p^2 + q^2))
        num   = ysm .* ycmbar - ycm .* ysmbar;
        den   = ycm.^2 + ysm.^2;
        den(den < 1e-12) = 1e-12;      % 防止除零
        deltaIF_tilde = num ./ den / (2*pi);

        %%% 平滑 IF 增量（式(31)–(32)）
        % Δf_c,k = (I + 1/α Θ^TΘ)^(-1) Δf̃_c,k
        % 此处 beta 对应论文里的 α
        deltaIF_smooth = (speye(N) + 1/beta * opedoub) \ deltaIF_tilde';
        deltaIF_m      = deltaIF_smooth';      % 1×N

        deltaIF_all(m, :) = deltaIF_m;        % 记录 Δf_c,k

        %%% 更新每个通道自己的 IF（式(33)）
        % f_{c,k}^{n+1} = f_{c,k}^n + Δf_{c,k}^n
        IFc(m, :) = IFc(m, :) + deltaIF_m;

        % 计算瞬时功率 |a_c,k|^2 = p^2 + q^2（给式(34)做权重）
        amp2_all(m, :) = ycm.^2 + ysm.^2;
    end

    %%% 功率加权平均得到联合 IF（式(34)）
    % f_k^{n+1}(t) = Σ_c |a_c,k(t)|^2 f_{c,k}^{n+1}(t) / Σ_c |a_c,k(t)|^2
    numerator   = sum(amp2_all .* IFc, 1);  % Σ |a|^2 f_c
    denominator = sum(amp2_all, 1);         % Σ |a|^2
    denominator(denominator < 1e-10) = 1e-10;
    eIF = numerator ./ denominator;         % 联合 IF
    IFsetiter(iter, :) = eIF;

    %% 论文 Algorithm 1 第 5 行
    % while Σ_c ( ||g_c^n - g_c^{n-1}||^2 / ||g_c^{n-1}||^2 ) > e
    if iter > 1
        sDif = 0;
        for m = 1:M
            s_curr = squeeze(ssetiter(iter,   m, :));  % g_c^n
            s_prev = squeeze(ssetiter(iter-1, m, :));  % g_c^{n-1}

            num = norm(s_curr - s_prev);
            den = norm(s_prev);
            if den < 1e-12
                continue;   % 上一次模态接近 0，跳过该通道
            end

            %  ||g_c^n - g_c^{n-1}||_2^2 / ||g_c^{n-1}||_2^2
            sDif = sDif + (num^2 / den^2);
        end

    end

    iter = iter + 1;
end

%% 输出结果
iter  = iter - 1;                 % 实际迭代次数
IFest = IFsetiter(iter, :);       % 最终联合 IF 估计

% 最终估计的信号模态（第 k 个 MCM）
sest = squeeze(ssetiter(iter, :, :));  % [M × N]

% 计算各通道瞬时幅值 IA_c,k = sqrt(p^2 + q^2)
IAest = zeros(M, N);
for m = 1:M
    ym_final = squeeze(ysetiter(iter, m, :));
    ycm = ym_final(1:N);
    ysm = ym_final(N+1:end);
    IAest(m, :) = sqrt(ycm.^2 + ysm.^2);
end

end



