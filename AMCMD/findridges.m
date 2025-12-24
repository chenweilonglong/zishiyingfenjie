function index = findridges(Spec,delta)
% Ridge detection algorithm,i.e., Algorithm 1 in paper:Separation of Overlapped Non-Stationary Signals by Ridge Path Regrouping and Intrinsic Chirp Component Decomposition  % 脊线检测算法，即论文《通过脊路径重新分组和内在啁啾组件分解分离重叠非平稳信号》中的算法1
% ,IEEE Sensors journal,2017.  % 2017 年 IEEE Sensors Journal
% The algorithm is originally introduced in the paper: Algorithms for blind components separation and extraction from the time-frequency distribution of their mixture.  % 该算法最早在论文《从混合信号的时频分布中盲分离并提取分量的算法》中提出
% EURASIP Journal on Advances in Signal Processing, 2004.  % 2004 年发表于 EURASIP Journal on Advances in Signal Processing
%
%Spec£ºTime-Frequency distribution of the signal  % Spec：信号的时频分布
%delta£ºmaximum allowable frequency variation between two consecutive points  % delta：相邻两点允许的最大频率变化
%index£ºThe obtained frequency indexs at each time instant  % index：每个时刻提取到的频率索引

Spec = abs(Spec);              
[M,N] = size(Spec);             
index = zeros(1,N);             
[fmax,tmax] = find(Spec == max(Spec(:))); 
fmax = fmax(1);                 
tmax = tmax(1);                 
index(tmax) = fmax;             

f0 = fmax;                      

for j = (min(tmax+1,N)):N       % forward search for ridge path  % 向前搜索脊路径
    low = max(1,f0-delta);      % lower bound of search band      % 搜索带下界
    up = min(M,f0+delta);       % upper bound of search band      % 搜索带上界
    [~,f0] = max(Spec(low:up,j));
    f0 = f0 + low - 1;
    index(j) = f0;              % record ridge index              % 记录脊索引
end

f1 = fmax;
for j = (max(1,tmax-1)):-1:1    % backward search for ridge path  % 向后搜索脊路径
    low = max(1,f1-delta);      
    up = min(M,f1+delta);       
    [~,f1] = max(Spec(low:up,j));
    f1 = f1 + low - 1;
    index(j) = f1;              
end
end
