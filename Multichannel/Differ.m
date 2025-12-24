function ybar = Differ(y,delta)
% compute the derivative of a discrete time series y        % 计算离散时间序列 y 的导数
% delta denotes the sampling time interval of y             % delta 表示 y 的采样时间间隔

L = length(y);                      % total number of samples in y      % y 的总样本数
ybar = zeros(1,L-2);                % pre‑allocate derivative array     % 预分配导数数组

for i = 2 : L-1                     % iterate over interior points      % 遍历内部样本点
    ybar(i-1) = (y(i+1)-y(i-1)) / (2*delta); % central difference       % 中心差分求导
end

% concatenate forward and backward differences for the boundaries         % 处理边界—前向/后向差分
% forward difference at the first sample, backward difference at last      % 首点用前向差分，末点用后向差分
ybar = [ (y(2)-y(1)) / delta , ybar , (y(end) - y(end-1)) / delta ];
end
