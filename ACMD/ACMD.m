function [IFest IAest sest iter] = ACMD(s,fs,eIF,alpha0,beta,tol)
% Adaptive Chirp Mode Decomposition (ACMD) % 自适应啁啾模态分解
% Authors: Shiqian Chen and Zhike Peng % 作者：陈士乾、彭志科
% mailto:chenshiqian@sjtu.edu.cn; z.peng@sjtu.edu.cn; % 联系邮箱
% https://www.researchgate.net/profile/Shiqian_Chen2   https://www.researchgate.net/profile/Z_Peng2 % 研究主页
%
%%%%%%%%%%%%%%%%%%%%%%%  input %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% % 输入
% s: measured signal,a row vector % 测量信号，行向量
% fs: sampling frequency % 采样频率
% eIF: initial instantaneous frequency (IF) time series of a certain signal mode,a row vector % 初始瞬时频率(IF)序列，行向量
% alpha0: penalty parameter controling the filtering bandwidth of ACMD;the smaller the alpha0 is, the narrower the bandwidth would be % 惩罚参数，控制ACMD滤波带宽；alpha0 越小带宽越窄
% beta: penalty parameter controling the smooth degree of the IF increment during iterations;the smaller the beta is, the more smooth the IF increment would be % 惩罚参数，控制迭代中 IF 增量的平滑度；beta 越小，增量越平滑
% tol: tolerance of convergence criterion; typically 1e-7, 1e-8, 1e-9... % 收敛判据容差；通常取 1e-7、1e-8、1e-9 等
%%%%%%%%%%%%%%%%%%%%%%% output %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% % 输出
% IFest: the finally estimated IF % 最终估计的瞬时频率
% sest: the finally estimated signal mode % 最终估计的信号模态
% IAest: the finally estimated instantaneous amplitude (IA) of the signal mode % 最终估计的瞬时幅值

% When using this code, please cite our papers: % 使用本代码时，请引用以下论文：
% ----------------------------------------------- % -----------------------------------------------
% Chen S, Yang Y, Peng Z, et al, Detection of Rub-Impact Fault for Rotor-Stator Systems: A Novel Method Based on Adaptive Chirp Mode Decomposition, Journal of Sound and Vibration, 2018. % 2018年《声学与振动杂志》论文
% Chen S, Yang Y, Peng Z, et al, Adaptive chirp mode pursuit: Algorithm and applications, Mechanical Systems and Signal Processing, 2018. % 2018年《机械系统与信号处理》论文
% Chen S, Dong X, Peng Z, et al, Nonlinear Chirp Mode Decomposition: A Variational Method, IEEE Transactions on Signal Processing, 2017. % 2017年《IEEE信号处理汇刊》论文
% Chen S, Peng Z, Yang Y, et al, Intrinsic chirp component decomposition by using Fourier Series representation, Signal Processing, 2017. % 2017年《信号处理》论文
% Chen S, Dong X, Xing G, et al, Separation of Overlapped Non-Stationary Signals by Ridge Path Regrouping and Intrinsic Chirp Component Decomposition, IEEE Sensors Journal, 2017. % 2017年《IEEE传感器杂志》论文
%% initialize % 初始化
N = length(eIF);%N is the number of the samples % 样本数量
t = (0:N-1)/fs;%time % 时间
e = ones(N,1);
e2 = -2*e;


oper = spdiags([e e2 e], 0:2, N-2, N);%the second-order difference matrix % 二阶差分矩阵
spzeros = spdiags([zeros(N,1)], 0, N-2, N);
opedoub = oper'*oper;%% oper 乘积矩阵
phim = [oper spzeros;spzeros oper];
phidoubm = phim'*phim;
iternum = 600; %the maximum allowable iterations % 最大允许迭代次数
IFsetiter = zeros(iternum,N);  %the collection of the obtained IF time series of the signal modes at each iteration % 每次迭代得到的IF时间序列集合
ssetiter = zeros(iternum,N); %the collection of the obtained signal modes at each iteration % 每次迭代得到的信号模态集合
ysetiter = zeros(iternum,2*N);
%% iterations  % 迭代
iter = 1;% iteration counter % 迭代计数器
sDif = tol + 1;% % 收敛差
alpha = alpha0;
while ( sDif > tol &&  iter <= iternum ) % % 收敛条件循环
       
    cosm = cos(2*pi*(cumtrapz(t,eIF)));
    sinm = sin(2*pi*(cumtrapz(t,eIF)));
    Cm = spdiags(cosm(:), 0, N, N);
    Sm = spdiags(sinm(:), 0, N, N);
    Kerm = [Cm Sm]; %kernel matrix % 核矩阵
    Kerdoubm = Kerm'*Kerm;
%%%%%%%%%%%%%%%%update demodulated signals%%%%%%%%%%%%%%%%%%%%%%%%%%%5 % 更新解调信号
    ym = (1/alpha*phidoubm + Kerdoubm)\(Kerm'*s(:));  %the demodulated target signal % 解调后的目标信号
    si = Kerm*ym; %the signal component % 信号分量
    ssetiter(iter,:) = si;
    ysetiter(iter,:) = ym;
 %%%%%%%%%%%%%  update the IFs  %%%%%%%%%%%%%%%%%%%%%%%%            % 更新瞬时频率
    ycm = (ym(1:N))'; ysm = (ym(N+1:end))'; % the two demodulated quadrature signals % 两个解调后的正交信号
    ycmbar = Differ(ycm,1/fs); ysmbar = Differ(ysm,1/fs);%compute the derivative of the functions % 计算导数
    deltaIF = (ycm.*ysmbar - ysm.*ycmbar)./(ycm.^2 + ysm.^2)/2/pi;% obtain the frequency increment by arctangent demodulation % 通过反正切解调得到频率增量
    deltaIF = (1/beta*opedoub + speye(N))\deltaIF';% smooth the frequency increment by low pass filtering % 低通滤波平滑频率增量
    eIF = eIF - deltaIF';% update the IF % 更新瞬时频率
    IFsetiter(iter,:) = eIF;    
%%%%%%%%%%%%%  compute the convergence index %%%%%%%%%%%%%%%%%%  % 计算收敛指标  
  if iter>1
   sDif = (norm(ssetiter(iter,:) - ssetiter(iter-1,:))/norm(ssetiter(iter-1,:))).^2;
  end
    iter = iter + 1;
end
    iter = iter -1; % maximum iteration % 最大迭代次数
    IFest = IFsetiter(iter,:); %estimated IF % 估计的IF
    sest =  ssetiter(iter,:);  %estimated signal mode % 估计的信号模态
    ycm = ysetiter(iter,1:N);ysm = ysetiter(iter,N+1:end);
    IAest = (sqrt(ycm.^2 + ysm.^2));  % estimated IA % 估计的瞬时幅值
end
