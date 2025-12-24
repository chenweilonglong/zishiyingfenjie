function E = MPE(iSig,m,s)
% iSig: input signal; m : Embedded dimension; % s: scale number            % iSig：输入信号；m：嵌入维度；s：尺度数量
for i = 1:1:s % i : scale index                                                  % i：尺度索引
    oSig = CoarseGrain(iSig,i); E(i) = PE(oSig,m);
end

% Coarse Grain Procedure. See Equation (11) % iSig: input signal ; s : scale numbers ; oSig: output  % 粗粒化过程，见式(11) % iSig：输入信号；s：尺度数；oSig：输出信号
function oSig = CoarseGrain(iSig,s)
    N = length(iSig); % length of input signal                                  % 输入信号长度
for i = 1:1:N/s
    oSig(i) = mean(iSig((i-1)*s+1:i*s));
end

% function to calculate permutation entropy % signal: input signal; m: embedded dimension   % 计算排列熵的函数 % signal：输入信号；m：嵌入维度
function E = PE(sig,m)
    N = length(sig); % length of signal                                          % 信号长度
    v = [1:m]; % m=3, v=[1 2 3]; m=5, v=[1 2 3 4 5]                              % v=[1:m]，例如 m=3 时为 [1 2 3]
    all_pemu = perms(v); % generate all possible permutations                    % 生成所有可能的排列
    perm_num = factorial(m); % calculate m! to obtain the number of all possible permutations  % 计算 m! 得到排列总数
    for i = 1:1:perm_num
        key(i) = genkey(all_pemu(i,:)); % transform a vector into an integer; ex: [4 3 1 2] ==> 4321  % 将向量转换为整数，例如 [4 3 1 2] → 4321
    end
    pdf = zeros(1,perm_num); % initialize frequency array                         % 初始化频率数组
    for i = 1:1:N-m+1
        pattern = sig(i:i+m-1); % obtain pattern vector from signal.              % 从信号获取模式向量
        [Y,order] = sort(pattern); % sort the pattern vector; order represents the permutation order.  % 对模式向量排序，order 表示排列顺序
        pkey = genkey(order); % transform the order vector into an integer.       % 将排列向量转换为整数
        id = find(key == pkey); pdf(id) = pdf(id) + 1; 
    end
    pdf = pdf/(N-m+1); % normalize the frequency array to obtain probability density function. % 归一化频率数组获得概率密度函数
    % calculate the entropy                                                         % 计算熵
    E = 0;
    for i = 1:1:perm_num
        if (pdf(i) ~= 0)
            E = E - pdf(i)*log(pdf(i)); % calculate entropy.                        % 计算熵
        end
    end
    perm_num = min(perm_num, N-m+1);                                            % 避免极端情况
    E = E/log(perm_num); % normalize entropy.                                      % 归一化熵

% function to transform a vector into an integer; ex: [2 1 3]==> 213, [4 3 1 2] ==> 4321  % 将向量转为整数，例如 [2 1 3] → 213，[4 3 1 2] → 4321
function key = genkey(x)
    key = 0;
    for i = 1:1:length(x)
       key = key*10 + x(i);
    end
