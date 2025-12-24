function [IFest IAest sest iter] = ACMD(s,fs,eIF,alpha0,beta,tol)
% 输入
% s: measured signal,a row vector % 测量信号，行向量
% fs: sampling frequency % 采样频率
% eIF: initial instantaneous frequency (IF) time series of a certain signal mode,a row vector 
% （估计的）初始瞬时频率(IF)序列，行向量
% alpha0: penalty parameter controling the filtering bandwidth of ACMD;the smaller the alpha0 is, the narrower the bandwidth would be 
% 惩罚参数，控制ACMD滤波带宽；alpha0 越小带宽越窄
% beta: penalty parameter controling the smooth degree of the IF increment during iterations;the smaller the beta is, the more smooth the IF increment would be 
% 惩罚参数，控制迭代中 IF 增量的平滑度；beta 越小，增量越平滑
% tol: tolerance of convergence criterion; typically 1e-7, 1e-8, 1e-9... % 收敛判据容差；通常取 1e-7、1e-8、1e-9 等
% 输出
% IFest: the finally estimated IF % 最终估计的瞬时频率X`
% sest: the finally estimated signal mode % 最终估计的信号模态
% IAest: the finally estimated instantaneous amplitude (IA) of the signal mode % 最终估计的瞬时幅值

%% initialize % 初始化
N = length(eIF);%N is the number of the samples % 样本数量
t = (0:N-1)/fs;%time % 时间
e = ones(N,1);% 创建全1列向量（N行1列）
e2 = -2*e;% 创建全-2列向量

oper = spdiags([e e2 e], 0:2, N-2, N);% the second-order difference matrix 
                                      % 二阶差分矩阵,每一行为[0,...,0,1,-2,1,0,...,0]的形式，中间为-2，两侧为1。
                                      % spdiags([...], ...):创建稀疏矩阵的函数，作用是“用指定的向量填充矩阵的指定对角线”。
                                      % 0:2表示这三个列向量分别放在主对角线（0）、上一条对角线（1）和上两条对角线（2）上。矩阵oper的大小是(N-2) x N

spzeros = spdiags([zeros(N,1)], 0, N-2, N);% N-2*N的零矩阵
opedoub = oper'*oper;                      % 二阶差分矩阵转置*二阶差分矩阵
phim = [oper spzeros;spzeros oper];        % 二阶差分矩阵构成的对角阵
phidoubm = phim'*phim;                     % 对角阵转置*对角阵

iternum = 600;                 % the maximum allowable iterations % 最大允许迭代次数
IFsetiter = zeros(iternum,N);  % the collection of the obtained IF time series of the signal modes at each iteration % 每次迭代得到的IF时间序列
ssetiter = zeros(iternum,N);   % the collection of the obtained signal modes at each iteration % 每次迭代得到的信号模态集合(横向量)，矩阵为[迭代次数 × 样本点数]
ysetiter = zeros(iternum,2*N); % ym = [a_i; b_i] 是2N维向量,每次迭代的两个解调信号 [a_i; b_i]
%% iterations  % 迭代
iter = 1;% iteration counter % 迭代计数器
sDif = tol + 1;% % 收敛差
alpha = alpha0;
while ( sDif > tol &&  iter <= iternum ) % % 收敛条件循环
       
    cosm = cos(2*pi*(cumtrapz(t,eIF)));
    sinm = sin(2*pi*(cumtrapz(t,eIF)));
    Cm = spdiags(cosm(:), 0, N, N);% 公式（9） Ci=diag...
    Sm = spdiags(sinm(:), 0, N, N);% 公式（10）Si=diag...
    Kerm = [Cm Sm]; %kernel matrix % 公式（8） 核矩阵 G=[C,S]
    Kerdoubm = Kerm'*Kerm;         % G转置*G

%%%%%%%%%%%%%%%%update demodulated signals%%%%%%%%%%%%%%%%%%%%%%%%%%%5 % 更新解调信号
%% 公式（11）解调后的目标信号ui
    ym = (1/alpha*phidoubm + Kerdoubm)\(Kerm'*s(:));  %the demodulated target signal 
%% 公式（12）S=G*U
    si = Kerm*ym;         %the signal component % 信号分量
    ssetiter(iter,:) = si;% 第iter次迭代的整个信号模态序列
    ysetiter(iter,:) = ym;% 每i次迭代的两个解调信号 [a_i; b_i]构成的Ui

 %%%%%%%%%%%%%  update the IFs  %%%%%%%%%%%%%%%%%%%%%%%%          % 更新瞬时频率
    ycm = (ym(1:N))'; ysm = (ym(N+1:end))'; % the two demodulated quadrature signals % 两个解调后的正交信号a_i b_i
    ycmbar = Differ(ycm,1/fs); ysmbar = Differ(ysm,1/fs);%compute the derivative of the functions % 计算导数a_i' b_i'
    %% 公式（13）计算频率增量
    deltaIF = (ycm.*ysmbar - ysm.*ycmbar)./(ycm.^2 + ysm.^2)/2/pi;% obtain the frequency increment by arctangent demodulation % 通过反正切解调得到频率增量
    deltaIF = (1/beta*opedoub + speye(N))\deltaIF';               % smooth the frequency increment by low pass filtering % 低通滤波平滑频率增量
    eIF = eIF - deltaIF';                                         % update the IF % 更新瞬时频率
    IFsetiter(iter,:) = eIF;    
    
%%%%%%%%%%%%%  compute the convergence index %%%%%%%%%%%%%%%%%%  % 计算收敛指标。很大 → sDif估计还在显著变化 → 继续迭代  很小 → 估计基本稳定 → 停止迭代 
  if iter>1
   sDif = (norm(ssetiter(iter,:) - ssetiter(iter-1,:))/norm(ssetiter(iter-1,:))).^2;%信号模态估计的相对变化率的平方,与前面的收敛容差比较
  end
    iter = iter + 1;
end
    iter = iter -1; % maximum iteration % 最大迭代次数
    IFest = IFsetiter(iter,:); %estimated IF % 估计的IF
    sest =  ssetiter(iter,:);  %estimated signal mode % 估计的信号模态
    ycm = ysetiter(iter,1:N);ysm = ysetiter(iter,N+1:end);
    IAest = (sqrt(ycm.^2 + ysm.^2));  % estimated IA % 估计的瞬时幅值
end
