function noise = addnoise(N,Mean,STD)
% Generate Gaussian white noise with mean values Mean and standard deviation STD  
% 生成均值为 Mean、标准差为 STD 的高斯白噪声
% N: the number of samples  % N：样本数量

y = randn(1,N);                 % generate N random samples from standard normal distribution  % 生成 N 个标准正态分布随机数
y = y / std(y);                 % normalize to unit standard deviation  % 标准化到单位标准差
y = y - mean(y);                % shift to zero mean  % 平移至零均值

a = Mean;                       % target mean value  % 目标均值
b = STD;                        % target standard deviation  % 目标标准差
y = a + b * y;                  % scale and shift to specified mean and std  % 按指定均值和标准差缩放和平移

noise = y;                      % output noise vector  % 输出噪声向量
end
