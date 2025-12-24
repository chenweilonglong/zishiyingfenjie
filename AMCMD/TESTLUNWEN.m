% %% 复现 Figure 1(a) - 基于 ACMP 论文策略的自动初始化版
% % 参考文献: Adaptive chirp mode pursuit: Algorithm and applications
% % 初始化策略: Maximum Peak of Fourier Spectrum of the Residual (Algorithm 1, Step 1)
% 
% clear; clc; close all;
% %% ========================================================================图1a
% %% 1. 信号生成 (保持不变)
% fs = 1000;              
% T = 2;                 
% t = (0:1/fs:T-1/fs)';   
% N = length(t);
% 
% rng(42); 
% eta1 = 0.1 * randn(N, 1);
% eta2 = 0.1 * randn(N, 1);
% 
% % 公式 (36)
% % g3: 36Hz (强), g2: 24Hz (中), g1: 2Hz (弱)
% x1 = cos(4*pi*t) + 2*cos(72*pi*t) + eta1;
% x2 = cos(48*pi*t) + 2*cos(72*pi*t) + eta2;
% 
% s = [x1, x2]'; 
% [M, ~] = size(s);
% 
% %% 2. AMCMD 参数
% % 根据 ACMP 论文经验，beta 控制平滑度，alpha 控制带宽
% alpha0 = 1e-9;  
% beta = 1e-12;    % 保持强平滑约束以消除毛刺
% tol = 1e-8;
% 
% K = 3; % 提取 3 个模态
% Modes = zeros(K, M, N);
% IFs = zeros(K, N);
% residual = s; % 初始残差
% 
% %% 3. 循环提取 (集成 ACMP 初始化方法)
% %% 3. 循环提取 (集成 ACMP 初始化方法 - 修正版)
% fprintf('开始 AMCMD 分解 (基于残差频谱峰值初始化)...\n');
% 
% for k = 1:K
%     % --- [ACMP 策略] 自动频率初始化 ---
%     % 1. 计算所有通道残差的功率谱
%     L = N;
% 
%     % 【关键修改】这里必须初始化为行向量 (1, ...)，以匹配 fft 的输出
%     spectrum_sum = zeros(1, floor(L/2)+1);
% 
%     for m = 1:M
%         Y = fft(residual(m, :)); %这一行产生的是行向量
%         P2 = abs(Y/L);
%         P1 = P2(1:floor(L/2)+1);
%         P1(2:end-1) = 2*P1(2:end-1);
% 
%         % 现在 Row + Row = Row，不会再发生错误的矩阵扩展
%         spectrum_sum = spectrum_sum + P1.^2; 
%     end
% 
%     f_axis = fs*(0:(L/2))/L;
% 
%     % 2. 找到最大峰值对应的频率 (Peak Picking)
%     [~, idx] = max(spectrum_sum(2:end)); 
%     init_freq = f_axis(idx + 1); 
% 
%     fprintf('  Mode %d: 自动检测到的初始频率 = %.2f Hz\n', k, init_freq);
% 
%     % 3. 构造初始 IF 序列
%     eIF_init = init_freq * ones(1, N);
% 
%     % --- 调用 AMCMD ---
%     [IFest, IAest, sest, iter] = AMCMD(residual, fs, eIF_init, alpha0, beta, tol);
% 
%     % 保存结果
%     Modes(k, :, :) = sest;
%     IFs(k, :) = IFest;
% 
%     % 更新残差
%     residual = residual - sest;
% end
% 
% %% 4. 结果排序与绘图 (保持不变，确保视觉顺序正确)
% mean_IF = mean(IFs, 2);
% [~, sort_idx] = sort(mean_IF); 
% sorted_Modes = Modes(sort_idx, :, :);
% 
% figure('Color', 'w', 'Name', 'Figure 1(a) with ACMP Initialization', 'Position', [100, 100, 800, 600]);
% 
% % Input
% subplot(4, 2, 1); plot(t, s(1, :), 'k'); title('Channel 1'); ylabel('Input'); axis tight; ylim([-5 5]);
% subplot(4, 2, 2); plot(t, s(2, :), 'k'); title('Channel 2'); axis tight; ylim([-5 5]);
% 
% % Modes
% mode_names = {'g_1', 'g_2', 'g_3'};
% y_lims = {[-2 2], [-2 2], [-5 5]};
% 
% for k = 1:3
%     % Channel 1
%     subplot(4, 2, 2*k + 1);
%     plot(t, squeeze(sorted_Modes(k, 1, :)), 'b'); 
%     ylabel(mode_names{k}); axis tight; ylim(y_lims{k}); grid on;
% 
%     % Channel 2
%     subplot(4, 2, 2*k + 2);
%     plot(t, squeeze(sorted_Modes(k, 2, :)), 'b');
%     axis tight; ylim(y_lims{k}); grid on;
% 
%     if k == 3, xlabel('Time(s)'); end
% end


%% ========================================================================图2a
%% Reproduce Figure 2(a) from AMCMD Paper
% Case 2: Bivariate signal with amplitude and frequency varying (Equation 37)
% 参考文献: Adaptive multivariate chirp mode decomposition [cite: 3562]
%           Adaptive chirp mode pursuit (ACMP) [cite: 3618]

% clear; clc; close all;
% 
% %% 1. 信号生成 (严格依据公式 37) [cite: 4108]
% fs = 1000;              % 采样率
% T = 2;                  % 时间长度 2s
% t = (0:1/fs:T-1/fs)';   % 时间向量
% N = length(t);
% 
% % 生成随机噪声 (固定种子以保证结果可复现)
% rng(42); 
% eta1 = 0.5 * randn(N, 1); % 噪声标准差 0.5 [cite: 4106]
% eta2 = 0.5 * randn(N, 1);
% 
% % --- Component 1: 2Hz carrier, AM modulated ---
% % 公式: (1 + cos(2*pi*t)) * cos(4*pi*t)
% % 载波频率: 2Hz (4*pi rad/s)
% c1_sig = (1 + cos(2*pi*t)) .* cos(4*pi*t);
% 
% % --- Component 2: 36Hz carrier ---
% % Channel 1: AM modulated, Channel 2: Constant Amplitude (Amp=4)
% % 公式: cos(72*pi*t) -> 36Hz
% c2_sig_ch1 = (1 + cos(pi*t)) .* cos(72*pi*t);
% c2_sig_ch2 = 4 * cos(72*pi*t);
% 
% % --- Component 3: Chirp Signal (Linear Frequency Modulation) ---
% % 公式: cos(48*pi*t^2)
% % 瞬时相位: 48*pi*t^2
% % 瞬时频率: f(t) = (1/2pi) * d(48*pi*t^2)/dt = 48t Hz
% % 频率范围: 0 ~ 96 Hz
% c3_sig = cos(48*pi*t.^2); 
% 
% % 组合信号 (注意 Chirp 仅在 Channel 2) [cite: 4108]
% x1 = c1_sig + c2_sig_ch1 + eta1;
% x2 = c1_sig + c2_sig_ch2 + c3_sig + eta2; 
% 
% s = [x1, x2]'; % [2 x N]
% [M, ~] = size(s);
% 
% %% 2. AMCMD 参数设置
% % alpha: 带宽参数。
% % beta: 平滑参数。设置为 1e-6 以获得光滑的模态波形。
% alpha0 = 1e-6; 
% beta = 1e-10;   
% tol = 1e-8;
% 
% K = 3; % 提取 3 个模态
% Modes = zeros(K, M, N);
% IFs = zeros(K, N);
% residual = s;
% 
% fprintf('开始 AMCMD 分解 (Case 2: Time-Varying)...\n');
% 
% %% 3. 循环提取 (集成 ACMP 自动初始化策略)
% for k = 1:K
%     % --- 1. 计算所有通道残差的功率谱叠加 ---
%     L = N;
%     % 【关键修正】初始化为行向量 (1 x L/2+1)，避免维度不匹配报错
%     spectrum_sum = zeros(1, floor(L/2)+1); 
% 
%     for m = 1:M
%         Y = fft(residual(m, :));
%         P2 = abs(Y/L);
%         P1 = P2(1:floor(L/2)+1);
%         P1(2:end-1) = 2*P1(2:end-1);
%         % 叠加各通道能量
%         spectrum_sum = spectrum_sum + P1.^2; 
%     end
% 
%     f_axis = fs*(0:(L/2))/L;
% 
%     % --- 2. 寻找最大峰值作为初始频率 ---
%     % 跳过直流分量 (索引2开始)
%     [~, idx] = max(spectrum_sum(2:end)); 
%     init_freq = f_axis(idx + 1);
% 
%     fprintf('  Mode %d: 自动检测到的初始频率 = %.2f Hz\n', k, init_freq);
% 
%     % 构造初始 IF 猜测 (常数)
%     eIF_init = init_freq * ones(1, N);
% 
%     % --- 3. 调用 AMCMD ---
%     [IFest, IAest, sest, iter] = AMCMD(residual, fs, eIF_init, alpha0, beta, tol);
% 
%     % 保存当前模态
%     Modes(k, :, :) = sest;
%     IFs(k, :) = IFest;
% 
%     % 更新残差 (贪婪策略)
%     residual = residual - sest;
% end
% 
% %% 4. 结果排序 (Sorting)
% % 计算每个提取模态的平均频率
% mean_IF = mean(IFs, 2);
% 
% % 根据频率从小到大排序 (Low -> Mid -> High)
% % 预期顺序: 2Hz (g1), Chirp (~48Hz mean) (g2), 36Hz (g3)
% % *注: 论文图中 Chirp 可能位于 g2 或 g3，通常按频率高低排列
% [~, sort_idx] = sort(mean_IF);
% sorted_Modes = Modes(sort_idx, :, :);
% 
% %% 5. 绘图 (仿照 Figure 2(a) 布局)
% figure('Color', 'w', 'Name', 'Figure 2(a) Reproduction', 'Position', [100, 100, 800, 600]);
% 
% % 绘制输入信号
% subplot(4, 2, 1); plot(t, s(1, :), 'k'); 
% title('Channel 1'); ylabel('Input'); axis tight; ylim([-8 8]); grid on;
% subplot(4, 2, 2); plot(t, s(2, :), 'k'); 
% title('Channel 2'); axis tight; ylim([-8 8]); grid on;
% 
% % 绘制提取出的模态 (g1, g2, g3)
% mode_labels = {'g_1', 'g_2', 'g_3'};
% % Y轴范围根据论文图大致调整
% y_lims = {[-3 3], [-5 5], [-5 5]}; 
% 
% for k = 1:3
%     % Channel 1
%     subplot(4, 2, 2*k + 1);
%     plot(t, squeeze(sorted_Modes(k, 1, :)), 'b'); 
%     ylabel(mode_labels{k}); axis tight; 
%     ylim(y_lims{k});
% 
%     % Channel 2
%     subplot(4, 2, 2*k + 2);
%     plot(t, squeeze(sorted_Modes(k, 2, :)), 'b');
%     axis tight; 
%     ylim(y_lims{k});
% 
%     % X轴标签仅在最后一行显示
%     if k == 3
%         xlabel('Time(s)');
%     end
% end
