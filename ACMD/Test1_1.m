%%%%%%%%% the signal with fast oscillating IF %%%%%%%%%%%%%%
% Chen S, Yang Y, Peng Z, et al, Detection of Rub-Impact Fault for Rotor-Stator Systems: A Novel Method Based on Adaptive Chirp Mode Decomposition, Journal of Sound and Vibration, 2018.
% instantaneous frequency initialization by finding peaks of Fourier spectrum
clc
clear
close all
SampFreq = 1000;
t = 0:1/SampFreq:1;
Sig1 = exp(-0.35*t).*cos(2*pi*(400*t + 1/2/pi*cos(2*pi*40*t)));% component 1
IF1 = 400 - 40*sin(2*40*pi*t); % instantaneous frequency (IF) 1
Sig2 = exp(-0.5*t).*cos(2*pi*(100*t + 1/2/pi*cos(2*pi*15*t))); % component 2
IF2 = 100 - 15*sin(2*15*pi*t); % IF 2
%% 原信号波形
Sig = Sig1 + Sig2;
SNR_dB = -5;
Sig= awgn(Sig, SNR_dB, 'measured');
figure
set(gcf,'Position',[20 100 640 500]);	    
set(gcf,'Color','w'); 
plot(t,Sig,'linewidth',2);
xlabel('Time / S','FontSize',24,'FontName','Times New Roman');
ylabel('Amplitude','FontSize',24,'FontName','Times New Roman');
set(gca,'FontSize',24)
set(gca,'linewidth',2);
%% Fourier spectrum
Spec = 2*abs(fft(Sig))/length(Sig);
Spec = Spec(1:round(end/2));
Freqbin = linspace(0,SampFreq/2,length(Spec));
figure
set(gcf,'Position',[20 100 640 500]);	    
set(gcf,'Color','w'); 
plot(Freqbin,Spec,'linewidth',2);
xlabel('Frequency / Hz','FontSize',24,'FontName','Times New Roman');
ylabel('Amplitude','FontSize',24,'FontName','Times New Roman');
set(gca,'FontSize',24)
set(gca,'linewidth',2);
axis([100 500 0 1.1*max(Spec)])
% ACMD VS STFT
%% STFT
Ratio = 0;
figure
[TFSpec,f] = STFT(Sig',SampFreq,512,32);%128
imagesc(t,f,abs(TFSpec)); 
axis([0 1 100 500]);
set(gcf,'Position',[20 100 640 500]);	 
xlabel('Time / S','FontSize',12,'FontName','Times New Roman');
ylabel('Frequency / Hz','FontSize',12,'FontName','Times New Roman');
set(gca,'YDir','normal')
set(gca,'FontSize',12);
set(gcf,'Color','w');
%% ACMD
%parameter setting
alpha0 = 1e-3; % or 1e-3  %or alpha = 2e-4; % if this parameter is larger, it will help the algorithm to find correct modes even the initial IFs are too rough. But it will introduce more noise and also may increase the interference between the signal modes
% 如果这个参数更大，即使初始的瞬时频率（IFs）设置得太粗糙，它也能帮助算法找到正确的模态。但是，这会引入更多的噪声，也可能增加信号模态之间的干扰。
beta = 1e-4; % 0.5e-4  this parameter can be smaller which will be helpful for the convergence, but it may cannot properly track fast varying IFs
% 这个参数可以设置得更小，这将有助于算法收敛，但它可能无法正确追踪快速变化的瞬时频率（IFs）。
tol = 1e-8;%
%Component 1 extraction
[~,findex1] = max(Spec);
peakfre1 = Freqbin(findex1); % IF initialization by finding peak frequency of the Fourier spectrum
iniIF1 = peakfre1*ones(1,length(Sig)); % initial IF vector

[IFest1 IAest1 sest1] = ACMD(Sig,SampFreq,iniIF1,alpha0,beta,tol); % extract the signal component and its IA and IF
%Component 2 extraction
residue1 = Sig - sest1; % obtain the residual signal by removing the extracted component from the raw signal
resSpec = 2*abs(fft(residue1))/length(residue1); % FFT of the residual signal
resSpec = resSpec(1:round(end/2));
[~,findex2] = max(resSpec);
peakfre2 = Freqbin(findex2); % IF initialization by finding peak frequency of the Fourier spectrum of the residue signal
iniIF2 = peakfre2*ones(1,length(Sig)); % initial IF vector

[IFest2 IAest2 sest2] = ACMD(residue1,SampFreq,iniIF2,alpha0,beta,tol); % extract the component 2 and its IA and IF from the residue signal
%adaptive time-frequency spectrum
band = [0 SampFreq/2];
IFmulti = [IFest1;IFest2];
IAmulti = [IAest1;IAest2];
[ASpec fbin] = TFspec(IFmulti,IAmulti,band);
figure
imagesc(t,fbin,abs(ASpec)); 
axis([0 1 100 500]);
set(gcf,'Position',[20 100 640 500]);	 
xlabel('Time / Sec','FontSize',24,'FontName','Times New Roman');
ylabel('Frequency / Hz','FontSize',24,'FontName','Times New Roman');
set(gca,'YDir','normal')
set(gca,'FontSize',24);
set(gcf,'Color','w');	
colorbar('YTickLabel',{' '})
%decomposed modes     
    L = length(Sig);          % 信号长度
    fs = SampFreq;            % 采样频率
    f = (0:L/2-1)*fs/L;       % 构建频率轴
    
    % 计算第一个模态 (sest1) 的频谱
    fft_sest1 = abs(fft(sest1))/L*2;
    
    % 计算第二个模态 (sest2) 的频谱
    fft_sest2 = abs(fft(sest2))/L*2;
    
    figure('Name', 'Replicated Figure 3');
    hold on;
    % 绘制红色谱线 (对应 Sig2 / sest2)
    plot(f, fft_sest2(1:L/2), 'b', 'LineWidth', 1.5);
    % 绘制蓝色谱线 (对应 Sig1 / sest1)
    plot(f, fft_sest1(1:L/2), 'r', 'LineWidth', 1.5);
    hold off;
    
    % 设置图像属性，使其与论文中的图一致
    xlabel('Freq/Hz');
    ylabel('Amplitude');
    title('Spectrum of Decomposed Modes');
    xlim([0 600]);
    grid on;
    legend('Mode 2 (x_2(t))', 'Mode 1 (x_1(t))');

%% 去噪
lambda = 0.008;  % 调优：较小值减少平滑
P = 1000;  % 邻域搜索
PatchHW = 100;  % 补丁尺寸
denoisedSig = NLM_1dDarbon(Sig, lambda, P, PatchHW);
% 用去噪信号替换Sig进行后续处理
Sig = denoisedSig;  
% 验证：绘制去噪时域和FFT（SNR改善）
figure
set(gcf,'Position',[20 100 640 500]);	    
set(gcf,'Color','w'); 
plot(t,Sig,'linewidth',2);
xlabel('Time / S','FontSize',24,'FontName','Times New Roman');
ylabel('Amplitude','FontSize',24,'FontName','Times New Roman');
set(gca,'FontSize',24)
set(gca,'linewidth',2);
%% Fourier spectrum
Spec = 2*abs(fft(Sig))/length(Sig);
Spec = Spec(1:round(end/2));
Freqbin = linspace(0,SampFreq/2,length(Spec));
figure
set(gcf,'Position',[20 100 640 500]);	    
set(gcf,'Color','w'); 
plot(Freqbin,Spec,'linewidth',2);
xlabel('Frequency / Hz','FontSize',24,'FontName','Times New Roman');
ylabel('Amplitude / AU','FontSize',24,'FontName','Times New Roman');
set(gca,'FontSize',24)
set(gca,'linewidth',2);
axis([100 500 0 1.1*max(Spec)])

% ==================== 最终修正版 ====================
% =========================================================================
%  复现论文 "A Novel Underwater Acoustic Target Identification Method..."
%  第三节：The Proposed Method 的仿真部分
% =========================================================================

%% 3.2. 改进的迭代ACMD分解算法 (ACMD Algorithm)

% --- 初始化参数 ---
delta = 20;            % 时频脊检测参数
k_max = 15;            % 设置一个最大可能的模态数，以防循环不停止
L = length(Sig);       % Sig 是去噪后的 1x1001 行向量
subbands = zeros(L, k_max); % 预分配内存，每列存储一个模态
datre = zeros(L, 1);   % 重构信号，初始化为列向量
fs = SampFreq;

% --- 关键：统一所有参与迭代的信号为列向量，以避免维度错误 ---
Sig_iter = Sig';       % 创建一个用于迭代的列向量副本 (1001x1)
Sig_original = Sig';   % 创建一个用于计算相关系数的原始信号列向量副本

fprintf('开始迭代ACMD分解 (停止阈值: 相关系数 >= 0.6)...\n');

k_actual = 0; % 用于记录实际分解出的模态数量
for i = 1:k_max
    
    % 使用STFT进行时频脊检测，以获取初始瞬时频率
    % STFT函数期望输入为列向量
    [TFSpec, f_stft] = STFT(Sig_iter, SampFreq, 512, 32); 
    
    % 检查 findridges 函数是否存在，以避免错误
    if exist('findridges', 'file') && exist('curvesmooth', 'file')
        index1 = findridges(TFSpec, delta);
        iniIF1 = curvesmooth(f_stft(index1), beta);
    else
        % 如果函数不存在，则使用简单的峰值频率作为初始IF
        fprintf('警告: findridges/curvesmooth 函数未找到。使用峰值频率作为初始IF。\n');
        temp_spec = abs(fft(Sig_iter));
        [~, max_idx] = max(temp_spec(1:floor(L/2)));
        peak_freq = (max_idx - 1) * fs / L;
        iniIF1 = peak_freq * ones(1, L);
    end
    
    % 执行ACMD分解
    % ACMD函数期望输入为行向量，因此对 Sig_iter 进行转置
    [~, ~, sest1_row] = ACMD(Sig_iter', fs, iniIF1, alpha0, beta, tol);
    
    % --- 所有后续操作都基于列向量，以确保维度统一 ---
    sest1_col = sest1_row'; % 将ACMD输出的行向量立即转为列向量
    
    % 存储当前模态
    subbands(:, i) = sest1_col;
    
    % 更新残差信号 (列向量 - 列向量)
    Sig_iter = Sig_iter - sest1_col;
    
    % 更新重构信号 (列向量 + 列向量)
    datre = datre + sest1_col;
    
    % 计算重构信号与原始信号的相关系数 (对应论文公式17)
    % corrcoef 输入两个列向量，返回一个2x2矩阵
    corr_matrix = corrcoef(Sig_original, datre);
    ac = corr_matrix(1, 2); % 提取相关系数值
    
    k_actual = i; % 更新实际模态数
    fprintf('模态 %d 分解完成。当前相关系数: %.4f\n', i, ac);
    
    % 检查停止条件
    if ac >= 0.6
        fprintf('相关系数已达到0.6，分解停止。\n');
        break; % 退出循环
    end
end

% 裁剪 subbands 矩阵，只保留有效的模态
subbands = subbands(:, 1:k_actual);

fprintf('分解完成，总共得到 %d 个模态。\n\n', k_actual);

%% 3.3. 分量选择 (对应论文 Figure 9 和 Figure 10)
% 论文中分解出了8个模态，并在Figure 9中展示了它们。
% 然后通过计算谱峭度(SK)，选择了前两个模态进行分析，如Figure 10所示。

% --- 绘制所有分解出的模态的时域波形 (复现论文 Figure 9) ---
figure('Name', '所有分解的子信号 (复现 Figure 9)');
set(gcf, 'Position', [50, 50, 800, 600]);
num_plots = min(8, k_actual); % 最多显示8个，或实际分解出的数量
for i = 1:num_plots
    subplot(ceil(num_plots/2), 2, i);
    plot(t, subbands(:, i));
    title(sprintf('模态 %d', i));
    xlabel('Time / s');
    ylabel('Amplitude');
    grid on;
end
sgtitle(sprintf('分解出的 %d 个子信号', k_actual), 'FontSize', 14, 'FontWeight', 'bold');

% =========================================================================
% =========================================================================
%  3.3. 使用 Fast Kurtogram 计算SK值并选择分量
%  (复现论文 Table 1 和 Figure 10)
% =========================================================================

fprintf('\n开始使用 Fast Kurtogram 计算每个模态的SK值...\n');

% 检查 Fast_Kurtogram2.m 是否存在
if ~exist('Fast_Kurtogram2', 'file')
    error('错误: Fast_Kurtogram2.m 文件未在当前路径中找到。');
end

sk_kurtogram_values = zeros(1, k_actual); % 预分配内存

% --- 循环计算每个模态的SK最大值 ---
for i = 1:k_actual
    current_mode = subbands(:, i);
    
    % 动态计算合适的分解层数 nlevel
    signal_length = length(current_mode);
    nlevel = floor(log2(signal_length) - 7);
    if nlevel < 1, nlevel = 1; end
    
    fprintf('为模态 %d 计算SK值 (信号长度: %d, 使用分解层数: %d)...\n', i, signal_length, nlevel);
    
    % 调用修改后的 Fast_Kurtogram2 函数
    [~, ~, ~, ~, ~, ~, ~, ~, M] = Fast_Kurtogram2(current_mode, nlevel, fs);
    sk_kurtogram_values(i) = M;
end

% --- 在命令行中打印结果，复现 Table 1 ---
fprintf('\n========== 复现 Table 1: 各分量的SK值 ==========\n');
fprintf('%-8s|', '模态');
for i = 1:k_actual
    fprintf('%10d', i);
end
fprintf('\n');
fprintf('%-8s|', 'SK 值');
for i = 1:k_actual
    fprintf('%10.2f', sk_kurtogram_values(i));
end
fprintf('\n\n');

% ==================== 关键修正：添加缺失的代码 ====================
% --- 根据最大的SK值选择最佳模态 ---
% 下面这行代码会创建我们缺失的变量 best_mode_idx
[max_sk, best_mode_idx] = max(sk_kurtogram_values);
fprintf('SK值最大的模态是 模态 %d (SK = %.2f)。\n', best_mode_idx, max_sk);
fprintf('将对该模态进行后续分析...\n');
% =================================================================

% --- 对最佳模态进行包络谱分析，复现 Figure 10/14 ---
best_mode_signal = subbands(:, best_mode_idx);

% 同样，为最佳模态的分析也计算正确的nlevel
signal_length = length(best_mode_signal);
nlevel = floor(log2(signal_length) - 7);
if nlevel < 1, nlevel = 1; end

[c, ~, ~, f_env, S_env, ~, Bw, Fc] = Fast_Kurtogram2(best_mode_signal, nlevel, fs);

figure('Name', '最佳模态的包络谱分析 (复现 Figure 14)');
set(gcf, 'Position', [100, 100, 800, 500]);
plot(f_env, S_env(1:length(f_env)), 'r', 'LineWidth', 1.5);
title(sprintf('模态 %d 的包络谱 (SK_{max}=%.1f)', best_mode_idx, max_sk), 'FontSize', 14);
xlabel('频率 / Hz', 'FontSize', 12);
ylabel('幅值', 'FontSize', 12);
grid on;
xlim([0, max(f_env)]);
fprintf('\n分析完成。最佳频带信息: 中心频率 Fc = %.2f Hz, 带宽 Bw = %.2f Hz.\n', Fc, Bw);

% --- (可选) 绘制论文中的 Figure 10 对比图 ---
figure('Name', '最终分解结果频谱 (复现 Figure 10)');
set(gcf, 'Position', [950, 100, 800, 500]);
hold on;
[~, sorted_indices] = sort(sk_kurtogram_values, 'descend');
selected_indices = sort(sorted_indices(1:min(2, k_actual)));

colors = {'b', 'r'};
f_axis = (0:floor(L/2)-1) * fs / L;

for i = 1:length(selected_indices)
    idx = selected_indices(i);
    fft_data = abs(fft(subbands(:, idx))) / L * 2;
    plot(f_axis, fft_data(1:floor(L/2)), 'Color', colors{i}, 'LineWidth', 2, ...
         'DisplayName', sprintf('模态 %d (SK=%.1f)', idx, sk_kurtogram_values(idx)));
end
hold off;
title('根据SK值选择的最佳模态频谱', 'FontSize', 14);
xlabel('Freq/Hz', 'FontSize', 12);
ylabel('Amplitude', 'FontSize', 12);
xlim([0, 600]);
legend show;
grid on;
set(gca, 'FontSize', 12);