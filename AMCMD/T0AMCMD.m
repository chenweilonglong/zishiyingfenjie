%% claude1===================================================================================================================
% function [IFest, IAest, sest, iter] = AMCMD(s, fs, eIF, alpha0, beta, tol)
% Adaptive Multivariate Chirp Mode Decomposition (AMCMD)
% 多通道自适应啁啾模态分解
%
% 输入参数:
% s: 测量信号矩阵，每行为一个通道信号 [M × N]
% fs: 采样频率
% eIF: 初始瞬时频率(IF)序列，行向量 [1 × N]
% alpha0: 惩罚参数，控制AMCMD滤波带宽；alpha0越小带宽越窄
% beta: 惩罚参数，控制IF增量的平滑度；beta越小，增量越平滑
% tol: 收敛判据容差；通常取 1e-7, 1e-8, 1e-9 等
%
% 输出参数:
% IFest: 最终估计的瞬时频率 [1 × N]
% IAest: 最终估计的瞬时幅值 [M × N]
% sest: 最终估计的信号模态 [M × N]
% iter: 实际迭代次数

% %% 输入数据标准化处理
% [mm, nn] = size(s);
% if mm > nn  % 如果行数 > 列数（即列向量或竖矩阵）
%     s = s';  % 转置为行矩阵
% end
% clear mm nn
% 
% [M, N] = size(s);  % M = 通道数, N = 采样点数
% 
% % 确保eIF是行向量
% [kk, nn] = size(eIF);
% if kk > nn
%     eIF = eIF';
% end
% clear kk nn
% 
% if length(eIF) ~= N
%     error('初始IF长度必须与信号长度一致！');
% end
% 
% %% 初始化
% t = (0:N-1)/fs;  % 时间向量
% e = ones(N, 1);
% e2 = -2*e;
% 
% % 构建二阶差分矩阵 (N-2) × N
% oper = spdiags([e e2 e], 0:2, N-2, N);%Θ公式(27)
% opedoub = oper' * oper;  % 用于平滑约束 Θ转置*Θ
% 
% % 构造对角块矩阵 (用于2N维向量 [p; q])
% spzeros = spdiags(zeros(N, 1), 0, N-2, N);
% phim = [oper spzeros; spzeros oper];
% phidoubm = phim' * phim;%Λ转置*Λ
% 
% %% 迭代参数设置
% iternum = 1000;  % 最大迭代次数
% IFsetiter = zeros(iternum, N);  % 存储每次迭代的IF
% ssetiter = zeros(iternum, M, N);  % 存储每次迭代的信号模态 [iter × M × N]
% ysetiter = zeros(iternum, M, 2*N);  % 存储每次迭代的解调信号 [iter × M × 2N]
% 
% %% 开始迭代
% iter = 1;
% sDif = tol + 1;
% alpha = alpha0;
% 
% while (sDif > tol && iter <= iternum)
% 
%     % 构建调制/解调矩阵
%     cosm = cos(2*pi*(cumtrapz(t, eIF)));
%     sinm = sin(2*pi*(cumtrapz(t, eIF)));
%     Cm = spdiags(cosm(:), 0, N, N);  % 对角矩阵
%     Sm = spdiags(sinm(:), 0, N, N);
%     Kerm = [Cm Sm];  % 核矩阵 G = [C, S]
%     Kerdoubm = Kerm' * Kerm;
% 
%     %% 更新每个通道的解调信号
%     % 对每个通道 m，求解公式 (28)% v_m = (1/alpah * Λ'Λ + G'G)^(-1) * G' * s_m
%     for m = 1:M
%         ym = (1/alpha * phidoubm + Kerdoubm) \ (Kerm' * s(m, :)');
% 
%         % 计算该通道的信号分量
%         si = Kerm * ym;%公式(29) g=D*v
%         ssetiter(iter, m, :) = si';
%         ysetiter(iter, m, :) = ym';
%     end
% 
%     %% 更新联合瞬时频率
%     % 初始化临时变量
%     deltaIF_all = zeros(M, N);  % 存储每个通道的IF增量
%     amp2_all = zeros(M, N);     % 存储每个通道的瞬时功率
% 
%     for m = 1:M
%         % 提取两个解调正交信号
%         ym_current = squeeze(ysetiter(iter, m, :))';% 在 iter 次迭代，通道 m 的数据：ysetiter(iter, m, :) = [a₁, a₂, ..., a_N, b₁, b₂, ..., b_N]T
%         ycm = ym_current(1:N);
%         ysm = ym_current(N+1:end);
% 
%         % 计算导数（使用差分近似）
%         ycmbar = Differ(ycm, 1/fs);
%         ysmbar = Differ(ysm, 1/fs);
% 
%         % 计算该通道的IF增量（公式30）
%         deltaIF_m = (ycm .* ysmbar - ysm .* ycmbar) ./ (ycm.^2 + ysm.^2) / (2*pi);
% 
%         % 平滑IF增量（公式31-32）
%         deltaIF_m = (1/beta * opedoub + speye(N)) \ deltaIF_m';
%         deltaIF_all(m, :) = deltaIF_m';
% 
%         % 计算瞬时功率（用于加权平均）
%         amp2_all(m, :) = ycm.^2 + ysm.^2;
%     end
% 
%     % 功率加权平均计算联合IF（公式34）% f_k(t) = Σ|a_m,k(t)|^2 * f_m,k(t) / Σ|a_m,k(t)|^2
% 
%     numerator = sum(amp2_all .* deltaIF_all, 1);%对乘积矩阵沿维度1（即按通道）求和，得到一个1xN的行向量，每个元素是同一时间点上所有通道的(amp2_all * deltaIF_all)的和。
%     denominator = sum(amp2_all, 1);
% 
%     % 避免除零%分子：加权IF增量求和 分母：总功率求和
%     denominator(denominator < 1e-10) = 1e-10;
%     deltaIF_joint = numerator ./ denominator;
% 
%     % 更新联合IF
%     eIF = eIF - deltaIF_joint;
%     IFsetiter(iter, :) = eIF;
% 
%     %% 计算收敛指标
%     % 考虑所有通道的变化（公式类似MNCMD）
%     if iter > 1
%         sDif = 0;
%         for m = 1:M
%             s_curr = squeeze(ssetiter(iter, m, :));                % 当前迭代的信号模态估计（列向量）
%             s_prev = squeeze(ssetiter(iter-1, m, :));              % 前一次迭代的信号模态估计（列向量）
%             sDif = sDif + (norm(s_curr - s_prev) / norm(s_prev))^2;% (‖s_curr - s_prev‖/‖s_prev‖)^2
%         end
%         sDif = sDif / M;  % M个通道取平均
%     end
% 
%     iter = iter + 1;
% end
% 
% %% 输出结果
% iter = iter - 1;  % 实际迭代次数
% IFest = IFsetiter(iter, :);  % 最终估计的IF
% 
% % 最终估计的信号模态
% sest = squeeze(ssetiter(iter, :, :));  % [M × N]
% 
% % 计算瞬时幅值
% IAest = zeros(M, N);
% for m = 1:M
%     ym_final = squeeze(ysetiter(iter, m, :));
%     ycm = ym_final(1:N);
%     ysm = ym_final(N+1:end);
%     IAest(m, :) = sqrt(ycm.^2 + ysm.^2);
% end
% 
% end



% function [IFest, IAest, sest, iter] = AMCMD_inner_loop(s, fs, eIF, alpha0, beta, tol)
%     % 输入：
%     % s     : M×N 多通道信号（每行一个通道）
%     % fs    : 采样频率
%     % eIF   : 初始联合 IF（1×N）
%     % alpha0: 控制带宽的参数，AMCMD论文中的 β
%     % beta  : 控制 IF 增量平滑的参数，AMCMD论文中的 α
%     % tol   : 收敛阈值 e
% 
%     %% 数据初始化
%     [M, N] = size(s);  % M = 通道数，N = 采样点数
%     t = (0:N-1)/fs;    % 时间向量
% 
%     % 初始化二阶差分矩阵（公式 27）
%     e = ones(N, 1);
%     e2 = -2*e;
%     oper = spdiags([e e2 e], 0:2, N-2, N);
%     opedoub = oper' * oper;  % Θ^T Θ
%     spzeros = spdiags(zeros(N, 1), 0, N-2, N);
%     phim = [oper spzeros; spzeros oper];
%     phidoubm = phim' * phim; % Γ^T Γ
% 
%     %% 迭代参数设置
%     iternum = 1000;               % 最大迭代次数
%     IFsetiter = zeros(iternum, N); % 存储每次迭代的联合 IF
%     ssetiter = zeros(iternum, M, N); % 存储每次迭代的信号模态
%     ysetiter = zeros(iternum, M, 2*N); % 存储每次迭代的解调信号
% 
%     % 每个通道的初始 IF
%     IFc = repmat(eIF, M, 1);  % 初始化所有通道的 IF 为联合 IF
% 
%     %% 开始迭代
%     iter = 1;
%     sDif = tol + 1; % 初始收敛差
%     alpha = alpha0; % 对应论文中的 β
% 
%     while (sDif > tol && iter <= iternum)
%         % 计算每个通道的解调信号
%         phi = 2*pi * cumtrapz(t, eIF);  % ∫ f_k dt (公式 33)
%         cosm = cos(phi);
%         sinm = sin(phi);
%         Cm = spdiags(cosm(:), 0, N, N);  % 计算 cos φ_k
%         Sm = spdiags(sinm(:), 0, N, N);  % 计算 sin φ_k
%         Kerm = [Cm Sm];  % D_k
%         Kerdoubm = Kerm' * Kerm;  % D_k^T D_k
% 
%         %% 更新每个通道的解调信号 ym 和信号模态 g_c
%         for m = 1:M
%             ym = (1/alpha * phidoubm + Kerdoubm) \ (Kerm' * s(m, :)');
%             si = Kerm * ym;
%             ssetiter(iter, m, :) = si';  % 保存信号模态
%             ysetiter(iter, m, :) = ym'; % 保存解调信号
%         end
% 
%         %% 更新每个通道的 IF (公式 30-33)
%         deltaIF_all = zeros(M, N);  % 存储每个通道的 IF 增量
%         amp2_all = zeros(M, N);     % 存储每个通道的瞬时幅值
% 
%         for m = 1:M
%             ym_current = squeeze(ysetiter(iter, m, :))';   % 当前通道的解调信号
%             ycm = ym_current(1:N);  % p_c,k
%             ysm = ym_current(N+1:end);  % q_c,k
% 
%             % 计算 p 和 q 的导数
%             ycmbar = Differ(ycm, 1/fs);  % p 的导数
%             ysmbar = Differ(ysm, 1/fs);  % q 的导数
% 
%             % 计算频率增量 (公式 30)
%             num = ysm .* ycmbar - ycm .* ysmbar;
%             den = ycm.^2 + ysm.^2;
%             den(den < 1e-12) = 1e-12;  % 防止除零错误
%             deltaIF_tilde = num ./ den / (2*pi);
% 
%             % 平滑频率增量 (公式 31-32)
%             deltaIF_smooth = (speye(N) + 1/beta * opedoub) \ deltaIF_tilde';
%             deltaIF_m = deltaIF_smooth';  % 1×N
% 
%             deltaIF_all(m, :) = deltaIF_m;  % 记录每个通道的频率增量
% 
%             % 更新每个通道的瞬时频率 (公式 33)
%             IFc(m, :) = IFc(m, :) + deltaIF_m;
% 
%             % 计算瞬时幅值 (公式 34)
%             amp2_all(m, :) = ycm.^2 + ysm.^2;
%         end
% 
%         %% 计算联合 IF (公式 34)
%         numerator = sum(amp2_all .* IFc, 1);  % Σ |a|^2 f_c
%         denominator = sum(amp2_all, 1);  % Σ |a|^2
%         denominator(denominator < 1e-10) = 1e-10;
%         eIF = numerator ./ denominator;  % 联合 IF
%         IFsetiter(iter, :) = eIF;  % 存储联合 IF
% 
%         %% 收敛性检查 (公式 5)
%         if iter > 1
%             sDif = 0;
%             for m = 1:M
%                 s_curr = squeeze(ssetiter(iter, m, :));  % 当前信号模态 g_c^n
%                 s_prev = squeeze(ssetiter(iter-1, m, :));  % 上一迭代的信号模态 g_c^{n-1}
% 
%                 num = norm(s_curr - s_prev);
%                 den = norm(s_prev);
%                 if den < 1e-12
%                     continue;  % 如果上一模态接近零，跳过该通道
%                 end
% 
%                 sDif = sDif + (num^2 / den^2);  % 计算收敛差异
%             end
%         end
% 
%         iter = iter + 1;  % 迭代次数增加
%     end
% 
%     %% 输出结果
%     iter = iter - 1;  % 实际迭代次数
%     IFest = IFsetiter(iter, :);  % 最终联合 IF 估计
% 
%     % 提取最终信号模态
%     sest = squeeze(ssetiter(iter, :, :));  % [M × N]
% 
%     % 计算最终的瞬时幅值 IA_c,k
%     IAest = zeros(M, N);
%     for m = 1:M
%         ym_final = squeeze(ysetiter(iter, m, :));
%         ycm = ym_final(1:N);
%         ysm = ym_final(N+1:end);
%         IAest(m, :) = sqrt(ycm.^2 + ysm.^2);  % 计算 IA
%     end
% end
