function outf = curvesmooth(f,beta)
% f: input instantaneous frequencies (IFs)  % 输入的瞬时频率（IF）
% outf: output smoothed IF curves            % 输出平滑后的 IF 曲线
% beta: controls the smooth degree; the curves will be smoother if beta is smaller  % 平滑度控制参数；beta 越小，曲线越平滑

[K,N] = size(f); % K is the number of the components, N is the number of samples  % K 为信号分量数量，N 为样本数量

e  = ones(N,1);          % vector of ones                           % 全 1 向量
e2 = -2*e;               % vector of -2                             % 全 -2 向量
% e2(1) = -1; e2(end) = -1; % optional boundary adjustment           % 可选边界调整

oper = spdiags([e e2 e], 0:2, N-2, N); % second‑order difference matrix  % 二阶差分矩阵
% oper = spdiags([e e2 e], -1:1, N, N); % modified version if needed      % 如有需要的修改版
opedoub = oper'*oper;                 % Laplacian‐like operator          % 类拉普拉斯算子

outf = zeros(K,N);                    % preallocate output matrix        % 预分配输出矩阵
for i = 1:K
    % smooth the instantaneous frequency curves by low‑pass filtering     % 通过低通滤波平滑 IF 曲线
    outf(i,:) = (2/beta*opedoub + speye(N)) \ f(i,:).' ;
end
