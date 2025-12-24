%% DDAMCMD测试脚本
% 测试数据驱动的多通道自适应啁啾模态分解
% 参考DDACMD的Test.m脚本

clear; clc; close all;

%% 1. 生成多通道测试信号
fprintf('========== DDAMCMD 测试 ==========\n');

SampFreq = 1500;
t = 0:1/SampFreq:3-1/SampFreq;
N = length(t);
M = 3;  % 通道数

% 三个模态的瞬时幅值(IA)
a1 = 1 + 0.3*cos(2*pi*t);
a2 = 1 + 0.3*cos(2*pi*t + pi/4);
a3 = 1 + 0.3*cos(2*pi*t + pi/2);

% 三个模态的信号(带有波内调制)
Sig1 = a1 .* cos(2*pi*(8*t.^3 + 16*t.^2 + 80*t) + sin(10*pi*t));
Sig2 = a2 .* cos(2*pi*(6*t.^3 + 12*t.^2 + 60*t) + sin(10*pi*t));
Sig3 = a3 .* cos(2*pi*(4*t.^3 + 8*t.^2 + 40*t) + sin(10*pi*t));

% 瞬时频率(IF)
IF1 = 24*t.^2 + 32*t + 80 + 5*cos(10*pi*t);
IF2 = 18*t.^2 + 24*t + 60 + 5*cos(10*pi*t);
IF3 = 12*t.^2 + 16*t + 40 + 5*cos(10*pi*t);

% 构造多通道信号(不同的混合比例)
Sig = zeros(M, N);
Sig(1, :) = Sig1 + Sig2 + Sig3;  % 通道1:三个模态等能量
Sig(2, :) = 0.8*Sig1 + Sig2 + 0.6*Sig3;  % 通道2:不同能量
Sig(3, :) = 0.6*Sig1 + 0.7*Sig2 + Sig3;  % 通道3:不同能量

% 添加噪声
noise_level = 0.5;
for m = 1:M
    noise = addnoise(N, 0, noise_level);
    Sig(m, :) = Sig(m, :) + noise;
end

fprintf('生成的多通道信号: %d通道 × %d采样点\n', M, N);
fprintf('噪声标准差: %.2f\n', noise_level);

%% 2. 可视化原始信号
figure('Name', '原始多通道信号', 'Position', [100 100 1000 600]);
set(gcf, 'Color', 'w');

% 时域波形
for m = 1:M
    subplot(M, 1, m);
    plot(t, Sig(m, :), 'b-', 'linewidth', 1);
    axis([0 3 -6 6]);
    ylabel(sprintf('通道 %d', m), 'FontSize', 14);
    xlabel('时间 (s)', 'FontSize', 14);
    grid on;
    set(gca, 'FontSize', 12);
end

% 时频分布(第一个通道)
figure('Name', '原始信号时频分布(通道1)', 'Position', [150 150 800 500]);
set(gcf, 'Color', 'w');
[Spec, f] = STFT(Sig(1, :)', SampFreq, 512, 218);
imagesc(t, f, abs(Spec));
axis([0 3 0 500]);
xlabel('时间 (s)', 'FontSize', 18);
ylabel('频率 (Hz)', 'FontSize', 18);
title('通道1的STFT时频分布', 'FontSize', 18);
set(gca, 'YDir', 'normal');
colormap('jet');
set(gca, 'FontSize', 16);

%% 3. 应用DDAMCMD分解
fprintf('\n开始DDAMCMD分解...\n');
tic;
[iniIF, eIF, eIA, IMF] = DDAMCMD(Sig, SampFreq);
elapsed_time = toc;
fprintf('分解完成! 用时: %.2f 秒\n', elapsed_time);

K = size(IMF, 1);  % 提取的模态数

%% 4. 可视化估计的IF
figure('Name', '估计的瞬时频率', 'Position', [200 200 800 500]);
set(gcf, 'Color', 'w');

% 真实IF
plot(t, IF1, 'b-', 'linewidth', 2); hold on;
plot(t, IF2, 'b-', 'linewidth', 2);
plot(t, IF3, 'b-', 'linewidth', 2);

% 初始IF
plot(t, iniIF(1, :), 'k-.', 'linewidth', 1.5);
if K >= 2, plot(t, iniIF(2, :), 'k-.', 'linewidth', 1.5); end
if K >= 3, plot(t, iniIF(3, :), 'k-.', 'linewidth', 1.5); end

% 估计的IF
plot(t, eIF(1, :), 'r--', 'linewidth', 2);
if K >= 2, plot(t, eIF(2, :), 'r--', 'linewidth', 2); end
if K >= 3, plot(t, eIF(3, :), 'r--', 'linewidth', 2); end

xlabel('时间 (s)', 'FontSize', 18);
ylabel('频率 (Hz)', 'FontSize', 18);
title('瞬时频率估计', 'FontSize', 18);
legend('真实IF', '', '', '初始IF', '', '', '估计IF', 'FontSize', 12);
axis([0 3 0 500]);
grid on;
set(gca, 'FontSize', 16);

%% 5. 重构模态(通道1)
if K >= 3
    figure('Name', '重构模态(通道1)', 'Position', [250 250 800 700]);
    set(gcf, 'Color', 'w');
    
    % 模态1
    subplot(3, 1, 1);
    plot(t, squeeze(IMF(1, 1, :)), 'b-', 'linewidth', 1);
    hold on;
    plot(t, Sig1 - squeeze(IMF(1, 1, :)), 'k--', 'linewidth', 1);
    axis([0 3 -2 2]);
    ylabel('模态 1', 'FontSize', 14);
    legend('估计', '误差', 'FontSize', 10);
    grid on;
    set(gca, 'FontSize', 12);
    
    % 模态2
    subplot(3, 1, 2);
    plot(t, squeeze(IMF(2, 1, :)), 'b-', 'linewidth', 1);
    hold on;
    plot(t, Sig2 - squeeze(IMF(2, 1, :)), 'k--', 'linewidth', 1);
    axis([0 3 -2 2]);
    ylabel('模态 2', 'FontSize', 14);
    legend('估计', '误差', 'FontSize', 10);
    grid on;
    set(gca, 'FontSize', 12);
    
    % 模态3
    subplot(3, 1, 3);
    plot(t, squeeze(IMF(3, 1, :)), 'b-', 'linewidth', 1);
    hold on;
    plot(t, Sig3 - squeeze(IMF(3, 1, :)), 'k--', 'linewidth', 1);
    axis([0 3 -2 2]);
    ylabel('模态 3', 'FontSize', 14);
    xlabel('时间 (s)', 'FontSize', 14);
    legend('估计', '误差', 'FontSize', 10);
    grid on;
    set(gca, 'FontSize', 12);
end

%% 6. 自适应时频谱
fprintf('\n生成自适应时频谱...\n');
band = [0 SampFreq/2];

% 重组eIA为[K × N]格式(取所有通道的平均或第一通道)
eIA_2D = zeros(K, N);
for k = 1:K
    % 使用所有通道的平均瞬时幅值
    eIA_2D(k, :) = mean(squeeze(eIA(k, :, :)), 1);
end

[ASpec, fbin] = TFspec(eIF(1:K, :), eIA_2D(1:K, :), band);

figure('Name', '自适应时频谱', 'Position', [300 300 800 500]);
set(gcf, 'Color', 'w');
imagesc(t, fbin, abs(ASpec));
axis([0 3 0 500]);
xlabel('时间 (s)', 'FontSize', 18);
ylabel('频率 (Hz)', 'FontSize', 18);
title('DDAMCMD自适应时频谱', 'FontSize', 18);
set(gca, 'YDir', 'normal');
colormap('jet');
set(gca, 'FontSize', 16);

%% 7. 性能评估
fprintf('\n========== 性能评估 ==========\n');
fprintf('提取的模态数: %d\n', K);

% 重构信号
Sig_recon = squeeze(sum(IMF, 1));
residual = Sig - Sig_recon;

% 计算相对误差
RE = norm(residual(:)) / norm(Sig(:));
fprintf('重构相对误差: %.6f\n', RE);

% 计算每个模态的SNR
if K >= 3
    SNR1 = 10*log10(sum(Sig1.^2) / sum((Sig1 - squeeze(IMF(1, 1, :))').^2));
    SNR2 = 10*log10(sum(Sig2.^2) / sum((Sig2 - squeeze(IMF(2, 1, :))').^2));
    SNR3 = 10*log10(sum(Sig3.^2) / sum((Sig3 - squeeze(IMF(3, 1, :))').^2));
    fprintf('模态1的SNR: %.2f dB\n', SNR1);
    fprintf('模态2的SNR: %.2f dB\n', SNR2);
    fprintf('模态3的SNR: %.2f dB\n', SNR3);
end

% IF估计误差
if K >= 1
    RE_IF1 = norm(IF1 - eIF(1, :)) / norm(IF1);
    fprintf('IF1相对误差: %.6f\n', RE_IF1);
end
if K >= 2
    RE_IF2 = norm(IF2 - eIF(2, :)) / norm(IF2);
    fprintf('IF2相对误差: %.6f\n', RE_IF2);
end
if K >= 3
    RE_IF3 = norm(IF3 - eIF(3, :)) / norm(IF3);
    fprintf('IF3相对误差: %.6f\n', RE_IF3);
end

fprintf('\n========== 测试完成 ==========\n');