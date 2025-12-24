% 对于实信号，通常只关心正频率部分
clc
clear
close all

fs = 1000;
t = 0:1/fs:1-1/fs;
x = 2*cos(2*pi*50*t + pi/3) + 1.5*cos(2*pi*120*t - pi/4);

N = length(x);
X = fft(x);

% 取单边频谱
X_single = X(1:floor(N/2)+1);
f_single = (0:floor(N/2))*fs/N;

% 相位
phase_single = angle(X_single);

% 显示主要频率成分的相位
[~, idx50] = min(abs(f_single - 50));
[~, idx120] = min(abs(f_single - 120));

fprintf('50Hz成分的相位: %.4f 弧度 (%.2f°)\n', ...
        phase_single(idx50), rad2deg(phase_single(idx50)));
fprintf('120Hz成分的相位: %.4f 弧度 (%.2f°)\n', ...
        phase_single(idx120), rad2deg(phase_single(idx120)));