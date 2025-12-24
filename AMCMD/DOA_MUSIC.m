function P_music = DOA_MUSIC(U, target_len, scan_a)
% DOA_MUSIC 基于多重信号分类法实现DOA估计
%   U           对接收信号协方差矩阵特征分解后的特征向量矩阵（降序排列）
%   target_len  目标数量
%   scan_a      DOA估计栅格 [num_channels x num_scan]

[rec_len, scan_len] = size(scan_a);

% 噪声子空间（取最小的特征向量）
Un = U(:, target_len+1:end);  % 修正：直接取后面的列

% MUSIC空间谱
P_music = zeros(1, scan_len);
for i = 1:scan_len
    a = scan_a(:, i);
    P_music(i) = 1 / abs(a' * (Un * Un') * a);  % 修正：用噪声子空间
end

P_music = abs(P_music);
P_music = P_music ./ max(P_music);
end