function MPE = MPerm(X,m,t,Scale)

%  Calculate the Multiscale Permutation Entropy (MPE) %  计算多尺度排列熵(MPE)

%  Input:   X: time series; %  输入:   X: 时间序列;
%           m: order of permuation entropy %           m: 排列熵的阶数
%           t: delay time of permuation entropy,  %           t: 排列熵的延迟时间, 
%           Scale: the scale factor %           Scale: 尺度因子

% Output:  % 输出: 
%           MPE: multiscale permuation entropy %           MPE: 多尺度排列熵

%Ref: G Ouyang, J Li, X Liu, X Li, Dynamic Characteristics of Absence EEG Recordings with Multiscale Permutation % 参考文献: G Ouyang, J Li, X Liu, X Li, Dynamic Characteristics of Absence EEG Recordings with Multiscale Permutation
%     %                             Entropy Analysis, Epilepsy Research, doi: 10.1016/j.eplepsyres.2012.11.003 %                             Entropy Analysis, Epilepsy Research, doi: 10.1016/j.eplepsyres.2012.11.003
%     G Ouyang, C Dang, X Li, Complexity Analysis of EEG Data with Multiscale Permutation Entropy, Advances in %       %                      Cognitive Neurodynamics (II), 2011, pp 741-745 %     G Ouyang, C Dang, X Li, Complexity Analysis of EEG Data with Multiscale Permutation Entropy, Advances in Cognitive Neurodynamics (II), 2011, pp 741-745 


MPE=[];
for j=1:Scale
    Xs = Multi(X,j);
    PE = pec(Xs,m,t);
    MPE=[MPE PE];
end


function M_Data = Multi(Data,S)

%  generate the consecutive coarse-grained time series %  生成连续的粗粒化时间序列
%  Input:   Data: time series; %  输入:   Data: 时间序列;
%           S: the scale factor %           S: 尺度因子

% Output:  % 输出: 
%           M_Data: the coarse-grained time series at the scale factor S %           M_Data: 在尺度因子S下的粗粒化时间序列

L = length(Data);
J = fix(L/S);

for i=1:J
M_Data(i) = mean(Data((i-1)*S+1:i*S));
end