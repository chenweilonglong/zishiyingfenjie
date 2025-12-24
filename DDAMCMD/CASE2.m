%% DDAMCMD测试脚本 - 改进版
clear; clc; close all;

%% 1. 生成多通道测试信号
fprintf('========== DDAMCMD 测试 (改进版) ==========\n');

SampFreq = 1500;
t = 0:1/SampFreq:3-1/SampFreq;
N = length(t);
M = 3;  % 通道数

% 三个模态
a1 = 1 + 0.3*cos(2*pi*t);
a2 = 1 + 0.3*cos(2*pi*t + pi/4);
a3 = 1 + 0.3*cos(2*pi*t + pi/2);

Sig1 = a1 .* cos(2*pi*(8*t.^3 + 16*t.^2 + 80*t) + sin(10*pi*t));
Sig2 = a2 .* cos(2*pi*(6*t.^3 + 12*t.^2 + 60*t) + sin(10*pi*t));
Sig3 = a3 .* cos(2*pi*(4*t.^3 + 8*t.^2 + 40*t) + sin(10*pi*t));

IF1 = 24*t.^2 + 32*t + 80 + 5*cos(10*pi*t);
IF2 = 18*t.^2 + 24*t + 60 + 5*cos(10*pi*t);
IF3 = 12*t.^2 + 16*t + 40 + 5*cos(10*pi*t);

% 构造多通道信号
Sig = zeros(M, N);
Sig(1, :) = Sig1 + Sig2 + Sig3;
Sig(2, :) = 0.8*Sig1 + Sig2 + 0.6*Sig3;
Sig(3, :) = 0.6*Sig1 + 0.7*Sig2 + Sig3;

% 添加噪声
noise_level = 0.5;
for m = 1:M
    noise = addnoise(N, 0, noise_level);
    Sig(m, :) = Sig(m, :) + noise;
end

fprintf('生成的多通道信号: %d通道 × %d采样点\n', M, N);
fprintf('噪声标准差: %.2f\n', noise_level);
fprintf('信号频率范围: %.1f - %.1f Hz\n', min([IF1 IF2 IF3]), max([IF1 IF2 IF3]));

%% 2. 原始信号可视化
figure('Name', '原始信号', 'Position', [50 100 1200 700]);
set(gcf, 'Color', 'w');

% 第一通道波形和STFT
subplot(2, 2, 1);
plot(t, Sig(1, :), 'b-', 'linewidth', 0.5);
axis([0 3 -6 6]);
title('通道1波形', 'FontSize', 14);
xlabel('时间 (s)'); ylabel('幅值');
grid on;

subplot(2, 2, 2);
[Spec, f] = STFT(Sig(1, :)', SampFreq, 512, 218);
imagesc(t, f, abs(Spec));
axis([0 3 0 500]);
title('通道1 STFT', 'FontSize', 14);
xlabel('时间 (s)'); ylabel('频率 (Hz)');
set(gca, 'YDir', 'normal');
colormap('jet');

% 真实IF曲线
subplot(2, 2, 3);
plot(t, IF1, 'r-', 'linewidth', 2); hold on;
plot(t, IF2, 'g-', 'linewidth', 2);
plot(t, IF3, 'b-', 'linewidth', 2);
axis([0 3 0 500]);
title('真实IF曲线', 'FontSize', 14);
xlabel('时间 (s)'); ylabel('频率 (Hz)');
legend('IF1', 'IF2', 'IF3');
grid on;

% 能量分析
subplot(2, 2, 4);
energy_ch = sum(Sig.^2, 2);
bar(1:M, energy_ch);
title('各通道能量分布', 'FontSize', 14);
xlabel('通道'); ylabel('能量');
grid on;

%% 3. 应用DDAMCMD
fprintf('\n开始DDAMCMD分解...\n');
fprintf('----------------------------------------\n');
tic;
[iniIF, eIF, eIA, IMF] = DDAMCMD3(Sig, SampFreq);
elapsed_time = toc;
fprintf('----------------------------------------\n');
fprintf('总用时: %.2f 秒\n', elapsed_time);

K = size(IMF, 1);

%% 4. IF估计结果对比
figure('Name', 'IF估计结果', 'Position', [100 100 1200 800]);
set(gcf, 'Color', 'w');

colors_true = {'r-', 'g-', 'b-'};
colors_ini = {'r:', 'g:', 'b:'};
colors_est = {'r--', 'g--', 'b--'};

% 完整IF对比
subplot(2, 2, 1);
h_true = [];
for k = 1:min(3, K)
    h = plot(t, eval(sprintf('IF%d', k)), colors_true{k}, 'linewidth', 2);
    h_true = [h_true h];
    hold on;
end
for k = 1:K
    plot(t, iniIF(k, :), colors_ini{min(k,3)}, 'linewidth', 1);
end
h_est = [];
for k = 1:K
    h = plot(t, eIF(k, :), colors_est{min(k,3)}, 'linewidth', 2);
    h_est = [h_est h];
end
axis([0 3 0 500]);
title('IF估计对比', 'FontSize', 14);
xlabel('时间 (s)'); ylabel('频率 (Hz)');
legend([h_true(1) h_est(1)], {'真实IF', '估计IF'}, 'Location', 'northwest');
grid on;

% 各模态IF误差
subplot(2, 2, 2);
for k = 1:min(3, K)
    IF_true = eval(sprintf('IF%d', k));
    IF_error = abs(eIF(k, :) - IF_true);
    plot(t, IF_error, 'linewidth', 1.5);
    hold on;
end
title('IF估计误差', 'FontSize', 14);
xlabel('时间 (s)'); ylabel('误差 (Hz)');
legend(arrayfun(@(x) sprintf('模态%d', x), 1:min(3,K), 'Uni', 0));
grid on;

% IF估计改进(初始vs最终)
subplot(2, 2, 3);
for k = 1:K
    IF_true = eval(sprintf('IF%d', k));
    err_ini = norm(iniIF(k, :) - IF_true) / norm(IF_true);
    err_est = norm(eIF(k, :) - IF_true) / norm(IF_true);
    improvement = (1 - err_est/err_ini) * 100;
    
    bar_data = [err_ini, err_est] * 100;
    bar(k, bar_data(1), 'FaceColor', [0.8 0.8 0.8]); hold on;
    bar(k, bar_data(2), 'FaceColor', [0.2 0.6 0.8]);
    
    text(k, max(bar_data)*1.1, sprintf('↓%.1f%%', improvement), ...
        'HorizontalAlignment', 'center', 'FontSize', 10);
end
title('IF相对误差对比', 'FontSize', 14);
xlabel('模态'); ylabel('相对误差 (%)');
legend('初始', '最终', 'Location', 'northwest');
grid on;

% 频谱对比
subplot(2, 2, 4);
Sig_recon = squeeze(sum(IMF, 1));
freq = (0:N-1) * SampFreq / N;
idx = freq <= 500;

plot(freq(idx), abs(fft(Sig(1, :))), 'k-', 'linewidth', 1);
hold on;
plot(freq(idx), abs(fft(Sig_recon(1, :))), 'r--', 'linewidth', 1.5);
title('频谱对比(通道1)', 'FontSize', 14);
xlabel('频率 (Hz)'); ylabel('幅值');
legend('原始', '重构');
grid on;

%% 5. 模态重构质量
if K >= 3
    figure('Name', '模态重构(通道1)', 'Position', [150 150 1200 700]);
    set(gcf, 'Color', 'w');
    
    for k = 1:min(3, K)
        subplot(3, 1, k);
        
        % 真实模态
        Sig_true = eval(sprintf('Sig%d', k));
        Sig_est = squeeze(IMF(k, 1, :))';
        
        plot(t, Sig_true, 'b-', 'linewidth', 1); hold on;
        plot(t, Sig_est, 'r--', 'linewidth', 1);
        error = Sig_true - Sig_est;
        plot(t, error, 'k:', 'linewidth', 0.5);
        
        % 计算SNR
        SNR = 10*log10(sum(Sig_true.^2) / sum(error.^2));
        
        axis([0 3 -2.5 2.5]);
        title(sprintf('模态%d (SNR=%.2f dB)', k, SNR), 'FontSize', 12);
        ylabel('幅值');
        if k == 1
            legend('真实', '估计', '误差', 'Location', 'northeast');
        end
        if k == 3
            xlabel('时间 (s)');
        end
        grid on;
    end
end

%% 6. 自适应时频谱
fprintf('\n生成自适应时频谱...\n');
band = [0 SampFreq/2];

eIA_2D = zeros(K, N);
for k = 1:K
    eIA_2D(k, :) = mean(squeeze(eIA(k, :, :)), 1);
end

[ASpec, fbin] = TFspec(eIF(1:K, :), eIA_2D(1:K, :), band);

figure('Name', '时频分析对比', 'Position', [200 200 1200 500]);
set(gcf, 'Color', 'w');

% STFT
subplot(1, 2, 1);
[Spec, f] = STFT(Sig(1, :)', SampFreq, 512, 218);
imagesc(t, f, abs(Spec));
axis([0 3 0 500]);
title('STFT时频分布', 'FontSize', 16);
xlabel('时间 (s)', 'FontSize', 14);
ylabel('频率 (Hz)', 'FontSize', 14);
set(gca, 'YDir', 'normal');
colormap('jet');

% DDAMCMD自适应时频谱
subplot(1, 2, 2);
imagesc(t, fbin, abs(ASpec));
axis([0 3 0 500]);
title('DDAMCMD自适应时频谱', 'FontSize', 16);
xlabel('时间 (s)', 'FontSize', 14);
ylabel('频率 (Hz)', 'FontSize', 14);
set(gca, 'YDir', 'normal');
colormap('jet');

%% 7. 详细性能评估
fprintf('\n========== 详细性能评估 ==========\n');
fprintf('提取的模态数: %d\n\n', K);

% 整体重构误差
Sig_recon = squeeze(sum(IMF, 1));
residual = Sig - Sig_recon;
RE_global = norm(residual(:)) / norm(Sig(:));
fprintf('全局重构相对误差: %.6f (%.2f%%)\n', RE_global, RE_global*100);

% 各通道误差
fprintf('\n各通道重构误差:\n');
for m = 1:M
    RE_ch = norm(residual(m, :)) / norm(Sig(m, :));
    fprintf('  通道%d: %.6f (%.2f%%)\n', m, RE_ch, RE_ch*100);
end

% 各模态性能(通道1)
fprintf('\n模态分解质量(通道1):\n');
fprintf('模态 | SNR(dB) | 能量占比 | IF相对误差\n');
fprintf('-----|---------|----------|------------\n');

total_energy = sum(Sig(1, :).^2);
for k = 1:min(3, K)
    Sig_true = eval(sprintf('Sig%d', k));
    Sig_est = squeeze(IMF(k, 1, :))';
    
    SNR_k = 10*log10(sum(Sig_true.^2) / sum((Sig_true - Sig_est).^2));
    energy_ratio = sum(Sig_est.^2) / total_energy * 100;
    
    IF_true = eval(sprintf('IF%d', k));
    RE_IF = norm(IF_true - eIF(k, :)) / norm(IF_true);
    
    fprintf(' %2d  | %7.2f | %7.2f%% | %.6f\n', k, SNR_k, energy_ratio, RE_IF);
end

% IF估计改进度
fprintf('\nIF估计改进度:\n');
for k = 1:min(3, K)
    IF_true = eval(sprintf('IF%d', k));
    err_ini = norm(iniIF(k, :) - IF_true) / norm(IF_true);
    err_est = norm(eIF(k, :) - IF_true) / norm(IF_true);
    improvement = (1 - err_est/err_ini) * 100;
    
    fprintf('  模态%d: 初始误差=%.4f → 最终误差=%.4f (改进%.1f%%)\n', ...
        k, err_ini, err_est, improvement);
end

fprintf('\n========== 测试完成 ==========\n');
fprintf('计算用时: %.2f 秒\n', elapsed_time);
fprintf('平均每模态: %.2f 秒\n', elapsed_time/K);