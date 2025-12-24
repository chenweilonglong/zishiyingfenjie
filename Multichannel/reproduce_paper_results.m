function reproduce_paper_results()
    % reproduce_paper_results.m
    % 
    % 本脚本用于复现论文 "Adaptive multivariate chirp mode decomposition" 中的
    % 图 1 (Figure 1) 和 图 2 (Figure 2)。
    %
    % 依赖文件 (请确保以下文件在 MATLAB 路径中):
    %   1. AMCMD.m  (单模态提取器)
    %   2. MNCMD.m  (对比算法)
    %   3. MVMD.m   (对比算法)
    %   4. Differ.m (辅助函数)
    %   5. projec.m (辅助函数)
    
    clc; clear; close all;

    %% --- 全局仿真参数 ---
    fs = 1000;              % 采样频率 (Hz)
    T = 2;                  % 采样时长 (s)
    t = (0:1/fs:T-1/fs);    % 时间向量
    N = length(t);

    %% ====================================================================
    %  Case 1: 复现图 1 (Time-invariant Signal - 时不变信号)
    %  对应论文公式 (36)
    %  Ch1: 2Hz, 36Hz
    %  Ch2: 24Hz, 36Hz
    % ====================================================================
    fprintf('正在处理 Case 1 (图 1: 时不变信号)...\n');
    
    % 1. 生成信号
    x1 = cos(4*pi*t) + 2*cos(72*pi*t); 
    x2 = cos(48*pi*t) + 2*cos(72*pi*t);
    
    % 添加噪声 (论文中 var=0.1)
    rng(42); % 固定随机种子以保证结果可复现
    noise1 = 0.1 * randn(1, N);
    noise2 = 0.1 * randn(1, N);
    
    Sig1 = [x1 + noise1; x2 + noise2]; % 维度: 2 x N
    
    % 2. 算法分解参数
    K = 3; % 设定提取模态数 (目标是 36Hz, 24Hz, 2Hz)
    
    % --- 算法 1: AMCMD (Proposed Method) ---
    fprintf('  - 运行 AMCMD (Recursive Framework) ...\n');
    % 参数设置 (参考论文常见设置)
    amcmd_alpha = 1e-4; % 对应论文 beta (带宽控制)
    amcmd_beta = 1e-6;  % 对应论文 alpha (平滑控制)
    amcmd_tol = 1e-7;
    
    % 初始频率猜测: [36Hz (公共), 24Hz, 2Hz]
    % 论文中 AMCMD 采用递归提取，我们需要手动实现这个循环
    init_freqs_case1 = [36, 24, 2]; 
    
    Modes_AMCMD = zeros(K, N, 2); % 存储结果: K x N x Channels
    res_sig = Sig1; % 初始化残差为原始信号
    
    for k = 1:K
        % 构造当前模态的初始 IF (常数猜测)
        init_IF = init_freqs_case1(k) * ones(1, N);
        
        % 调用 AMCMD 提取单个模态
        % 注意：AMCMD.m 返回 sest 为 M x N
        [~, ~, mode_k, ~] = AMCMD(res_sig, fs, init_IF, amcmd_alpha, amcmd_beta, amcmd_tol);
        
        % 存储提取的模态 (转置为 N x 2 以便统一处理)
        Modes_AMCMD(k, :, :) = mode_k'; 
        
        % 更新残差：从信号中减去已提取的模态
        res_sig = res_sig - mode_k;
    end
    
    % --- 算法 2: MNCMD ---
    fprintf('  - 运行 MNCMD ...\n');
    mncmd_alpha = 2000; 
    mncmd_beta = 1e-8;
    mncmd_var = 0; % 无额外去噪阈值
    mncmd_tol = 1e-7;
    % MNCMD 需要一次性输入所有模态的初始 IF
    eIF_mncmd = [36*ones(1,N); 24*ones(1,N); 2*ones(1,N)];
    
    [~, ~, Modes_MNCMD_raw] = MNCMD(Sig1, fs, eIF_mncmd, mncmd_alpha, mncmd_beta, mncmd_var, mncmd_tol);
    
    % --- [修复] 提取 MNCMD 最后一次迭代结果 ---
    % MNCMD 返回 [K, N, M, Iterations]，取最后一维的最后一次迭代
    Modes_MNCMD_final = Modes_MNCMD_raw(:, :, :, end); 
    
    % 结果维度应为 [K, N, M]，直接赋值 (M=2)
    Modes_MNCMD = permute(Modes_MNCMD_final, [1, 2, 3]); 
    
    % --- 算法 3: MVMD ---
    fprintf('  - 运行 MVMD ...\n');
    mvmd_alpha = 2000;
    mvmd_tau = 0;
    mvmd_K = 3;
    mvmd_DC = 0;
    mvmd_init = 1; % 均匀初始化
    mvmd_tol = 1e-7;
    
    % MVMD 输入通常期望 T x C (转置 Sig1)
    [Modes_MVMD_raw, ~, ~] = MVMD(Sig1', mvmd_alpha, mvmd_tau, mvmd_K, mvmd_DC, mvmd_init, mvmd_tol);
    % MVMD 返回 K x N x C
    Modes_MVMD = Modes_MVMD_raw;
    
    % 3. 绘制 Figure 1
    % idx 参数用于对齐模态顺序 (High Freq -> Low Freq)
    % AMCMD 提取顺序由 init_freqs 决定: 36, 24, 2 -> 索引 [1, 2, 3]
    % MVMD 输出顺序通常是从低频到高频: 2, 24, 36 -> 索引 [3, 2, 1] 以匹配 AMCMD
    plot_results(t, Modes_AMCMD, Modes_MNCMD, Modes_MVMD, ...
        'Figure 1: Time-invariant Signal (Ref: Eq. 36)', [1, 2, 3], [1, 2, 3], [3, 2, 1]);

    
    %% ====================================================================
    %  Case 2: 复现图 2 (Amplitude and Frequency Varying - 时变信号)
    %  对应论文公式 (37)
    % ====================================================================
    fprintf('\n正在处理 Case 2 (图 2: 时变信号)...\n');
    
    % 1. 生成信号
    % Channel 1: Mode 1 (2Hz AM), Mode 2 (36Hz AM)
    x1_c2 = (1+cos(2*pi*t)).*cos(4*pi*t) + (1+cos(pi*t)).*cos(72*pi*t);
    
    % Channel 2: Mode 1 (2Hz AM), Mode 2 (36Hz), Mode 3 (Chirp 48t)
    x2_c2 = (1+cos(2*pi*t)).*cos(4*pi*t) + 4*cos(72*pi*t) + cos(48*pi*t.^2);
    
    % 添加噪声
    noise1 = 0.5 * randn(1, N);
    noise2 = 0.5 * randn(1, N);
    Sig2 = [x1_c2 + noise1; x2_c2 + noise2];
    
    % 2. 算法分解
    K = 3;
    
    % --- AMCMD ---
    fprintf('  - 运行 AMCMD ...\n');
    amcmd_alpha = 1e-4; 
    
    % 构造初始 IF: 36Hz, Chirp, 2Hz
    chirp_init = 48 * t; 
    chirp_init(chirp_init < 1) = 1; % 避免 0 频率问题
    
    Modes_AMCMD_2 = zeros(K, N, 2);
    res_sig = Sig2;
    
    % AMCMD 递归提取步骤:
    % Step 1: 提取 36Hz 分量
    [~, ~, m1, ~] = AMCMD(res_sig, fs, 36*ones(1,N), amcmd_alpha, amcmd_beta, amcmd_tol);
    Modes_AMCMD_2(1,:,:) = m1'; res_sig = res_sig - m1;
    
    % Step 2: 提取 Chirp 分量 (使用斜坡初始 IF)
    [~, ~, m2, ~] = AMCMD(res_sig, fs, chirp_init, amcmd_alpha, amcmd_beta, amcmd_tol);
    Modes_AMCMD_2(2,:,:) = m2'; res_sig = res_sig - m2;
    
    % Step 3: 提取 2Hz 分量
    [~, ~, m3, ~] = AMCMD(res_sig, fs, 2*ones(1,N), amcmd_alpha, amcmd_beta, amcmd_tol);
    Modes_AMCMD_2(3,:,:) = m3';
    
    % --- MNCMD ---
    fprintf('  - 运行 MNCMD ...\n');
    eIF_mncmd_2 = [36*ones(1,N); chirp_init; 2*ones(1,N)];
    [~, ~, Modes_MNCMD_raw_2] = MNCMD(Sig2, fs, eIF_mncmd_2, mncmd_alpha, mncmd_beta, mncmd_var, mncmd_tol);
    
    % --- [修复] 提取 MNCMD 最后一次迭代结果 ---
    Modes_MNCMD_final_2 = Modes_MNCMD_raw_2(:, :, :, end);
    Modes_MNCMD_2 = permute(Modes_MNCMD_final_2, [1, 2, 3]);
    
    % --- MVMD ---
    fprintf('  - 运行 MVMD ...\n');
    [Modes_MVMD_raw_2, ~, ~] = MVMD(Sig2', mvmd_alpha, mvmd_tau, K, mvmd_DC, mvmd_init, mvmd_tol);
    Modes_MVMD_2 = Modes_MVMD_raw_2;
    
    % 3. 绘制 Figure 2
    % AMCMD: [36Hz, Chirp, 2Hz] (1, 2, 3)
    % MNCMD: [36Hz, Chirp, 2Hz] (1, 2, 3)
    % MVMD:  通常按频率从低到高 [2Hz, Chirp, 36Hz] -> (3, 2, 1)
    plot_results(t, Modes_AMCMD_2, Modes_MNCMD_2, Modes_MVMD_2, ...
        'Figure 2: Time-Varying Signal (Ref: Eq. 37)', [1, 2, 3], [1, 2, 3], [3, 2, 1]);
        
    fprintf('全部完成。\n');
end

function plot_results(t, Mod_A, Mod_N, Mod_V, fig_title, idx_A, idx_N, idx_V)
    % 通用绘图函数，严格模仿论文排版
    % 论文图 1 和 图 2 通常采用 3 列 (方法) x N 行 (模态) 的紧凑布局
    % 或 3 个独立块。这里我们采用 3 大列对比布局。
    
    % Mod 维度: K x N x 2
    
    figure('Name', fig_title, 'Color', 'w', 'Position', [50, 50, 1400, 800]);
    
    methods = {'(a) AMCMD', '(b) MNCMD', '(c) MVMD'};
    data_cells = {Mod_A, Mod_N, Mod_V};
    indices_cells = {idx_A, idx_N, idx_V};
    
    % 论文展示主要模态。这里展示 2 个主要模态 (Mode 1, Mode 2)。
    K_show = 2; 
    
    % 布局网格: 2 行 (Mode 1, Mode 2) x 3 列 (AMCMD, MNCMD, MVMD)
    % 每个单元格内绘制两个通道 (Ch1, Ch2)
    
    for m = 1:3 % 列：方法
        current_data = data_cells{m};
        current_idx = indices_cells{m};
        
        for k = 1:K_show % 行：模态
            % 获取该方法对应的真实模态索引
            real_k = current_idx(k);
            if real_k > size(current_data, 1), continue; end
            
            % 计算 subplot 索引: (行-1)*3 + 列
            sub_idx = (k-1)*3 + m;
            subplot(K_show, 3, sub_idx);
            
            % 绘制 Channel 1 (蓝色) 和 Channel 2 (红色)
            % 适当偏移以便观察 (或直接覆盖，参考论文通常是覆盖或分图)
            % 论文中如果是分开的线，通常是上下两行。
            % 为了清晰展示，这里在一个轴中绘制，但用 Legend 区分
            
            plot(t, squeeze(current_data(real_k, :, 1)), 'b', 'LineWidth', 1.2); hold on;
            plot(t, squeeze(current_data(real_k, :, 2)), 'r--', 'LineWidth', 1.2); 
            
            % 仅在第一行显示方法标题
            if k == 1
                title(methods{m}, 'FontSize', 12, 'FontWeight', 'bold');
            end
            
            % 仅在第一列显示 Y 轴标签 (Mode k)
            if m == 1
                ylabel(['Mode ' num2str(k)], 'FontSize', 11, 'FontWeight', 'bold');
            end
            
            % 设置坐标轴属性
            xlim([0 2]); 
            ylim([-6 6]); % 统一刻度以便横向对比
            grid on; box on;
            set(gca, 'FontSize', 10);
            
            if k == 1 && m == 1
                legend({'Channel 1', 'Channel 2'}, 'Location', 'northeast', 'FontSize', 8);
            end
            if k == K_show
                xlabel('Time (s)');
            end
        end
    end
end