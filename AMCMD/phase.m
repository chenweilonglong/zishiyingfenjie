%%%%%%%%% the signal with fast oscillating IF %%%%%%%%%%%%%%
% Chen S, Yang Y, Peng Z, et al, Detection of Rub-Impact Fault for Rotor-Stator Systems: A Novel Method Based on Adaptive Chirp Mode Decomposition, Journal of Sound and Vibration, 2018.
% instantaneous frequency initialization by finding peaks of Fourier spectrum
clc
clear
close all
SampFreq = 2000;
t = 0:1/SampFreq:2;
Sig1 = exp(-0.3*t).*cos(2*pi*(200*t + 1/2/pi*cos(2*pi*25*t)));
IF1 = 200 - 25*sin(50*pi*t); % instantaneous frequency (IF) 1
Sig2 = exp(-0.6*t).*cos(2*pi*(350*t + 1/2/pi*cos(2*pi*20*t)));
IF2 = 350 - 20*sin(40*pi*t); % IF 2
Sig3 = exp(-0.35*t).*cos(2*pi*(550*t + 1/2/pi*cos(2*pi*40*t)));
IF3 = 550 - 40*sin(2*40*pi*t); 
Sig4 = exp(-0.5*t).*cos(2*pi*(800*t + 1/2/pi*cos(2*pi*15*t))); 
IF4 = 800 - 15*sin(2*15*pi*t);
Sig = Sig1 + Sig2 + Sig3 + Sig4;
% Sig = awgn(Sig, 0, 'measured'); 
figure
set(gcf,'Position',[20 100 640 500]);	    
set(gcf,'Color','w'); 
plot(t,Sig,'linewidth',2);
xlabel('Time / Sec','FontSize',24,'FontName','Times New Roman');
ylabel('Amplitude / AU','FontSize',24,'FontName','Times New Roman');
set(gca,'FontSize',24)
set(gca,'linewidth',2);
title('4分量合成信号');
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
title('4分量信号频谱');
	
%% parameter setting ACMD参数设置
alpha0 = 1e-3; % or 1e-3  %or alpha = 2e-4; % if this parameter is larger, it will help the algorithm to find correct modes even the initial IFs are too rough. But it will introduce more noise and also may increase the interference between the signal modes
% 如果这个参数更大，即使初始的瞬时频率（IFs）设置得太粗糙，它也能帮助算法找到正确的模态。但是，这会引入更多的噪声，也可能增加信号模态之间的干扰。
beta = 1e-4; % 0.5e-4  this parameter can be smaller which will be helpful for the convergence, but it may cannot properly track fast varying IFs
% 这个参数可以设置得更小，这将有助于算法收敛，但它可能无法正确追踪快速变化的瞬时频率（IFs）。
tol = 1e-8;%
%% Component 1 extraction
[~,findex1] = max(Spec);
peakfre1 = Freqbin(findex1); % IF initialization by finding peak frequency of the Fourier spectrum
iniIF1 = peakfre1*ones(1,length(Sig)); % initial IF vector

[IFest1 IAest1 sest1] = ACMD(Sig,SampFreq,iniIF1,alpha0,beta,tol); % extract the signal component and its IA and IF
%% Component 2 extraction
residue1 = Sig - sest1; % obtain the residual signal by removing the extracted component from the raw signal
resSpec1 = 2*abs(fft(residue1))/length(residue1); % FFT of the residual signal
resSpec1 = resSpec1(1:round(end/2));
[~,findex2] = max(resSpec1);
peakfre2 = Freqbin(findex2); % IF initialization by finding peak frequency of the Fourier spectrum of the residue signal
iniIF2 = peakfre2*ones(1,length(Sig)); % initial IF vector

[IFest2 IAest2 sest2] = ACMD(residue1,SampFreq,iniIF2,alpha0,beta,tol); % extract the component 2 and its IA and IF from the residue signal
%% Component 3 extraction
residue2 = residue1 - sest2; % obtain the residual signal by removing the extracted component from the raw signal
resSpec2 = 2*abs(fft(residue2))/length(residue2); % FFT of the residual signal
resSpec2 = resSpec2(1:round(end/2));
[~,findex3] = max(resSpec2);
peakfre3 = Freqbin(findex3); % IF initialization by finding peak frequency of the Fourier spectrum of the residue signal
iniIF3 = peakfre3*ones(1,length(Sig)); % initial IF vector

[IFest3 IAest3 sest3] = ACMD(residue2,SampFreq,iniIF3,alpha0,beta,tol); % extract the component 2 and its IA and IF from the residue signal
%% Component 4 extraction
residue3 = residue2 - sest3; % obtain the residual signal by removing the extracted component from the raw signal
resSpec3 = 2*abs(fft(residue3))/length(residue3); % FFT of the residual signal
resSpec3 = resSpec3(1:round(end/2));
[~,findex4] = max(resSpec3);
peakfre4 = Freqbin(findex4); % IF initialization by finding peak frequency of the Fourier spectrum of the residue signal
iniIF4 = peakfre4*ones(1,length(Sig)); % initial IF vector

[IFest4 IAest4 sest4] = ACMD(residue3,SampFreq,iniIF4,alpha0,beta,tol); % extract the component 4 and its IA and IF from the residue signal

%% 最终残差（用于验证分解效果）
final_residue = residue3 - sest4;
fprintf('最终残差能量: %.6f\n', sum(final_residue.^2));

%% 重新匹配分量顺序 - 基于相关性分析
% 创建估计分量和真实分量的矩阵
estimated_components = [sest1; sest2; sest3; sest4];
estimated_IFs = [IFest1; IFest2; IFest3; IFest4];
estimated_IAs = [IAest1; IAest2; IAest3; IAest4];

true_components = [Sig1; Sig2; Sig3; Sig4];
true_IFs = [IF1; IF2; IF3; IF4];

%% 计算相关性矩阵
correlation_matrix = zeros(4,4);
for i = 1:4
    for j = 1:4
        correlation_matrix(i,j) = corr(estimated_components(i,:)', true_components(j,:)');
    end
end
% 找到最佳匹配
matched_pairs = zeros(1,4);
used_true = zeros(1,4);

for i = 1:4
    max_corr = -1;
    best_match = 0;
    for j = 1:4
        if ~used_true(j) && correlation_matrix(i,j) > max_corr
            max_corr = correlation_matrix(i,j);
            best_match = j;
        end
    end
    matched_pairs(i) = best_match;
    used_true(best_match) = 1;
end

fprintf('\n匹配结果:\n');
for i = 1:4
    fprintf('估计分量%d 匹配到 真实分量%d (相关性: %.4f)\n', ...
            i, matched_pairs(i), correlation_matrix(i, matched_pairs(i)));
end

% 重新排列估计分量
temp_sest = cell(1,4);
temp_IFest = cell(1,4);
temp_IAest = cell(1,4);

for i = 1:4
    true_idx = matched_pairs(i);
    temp_sest{true_idx} = estimated_components(i,:);
    temp_IFest{true_idx} = estimated_IFs(i,:);
    temp_IAest{true_idx} = estimated_IAs(i,:);
end

% 重新赋值
sest1 = temp_sest{1}; IFest1 = temp_IFest{1}; IAest1 = temp_IAest{1};
sest2 = temp_sest{2}; IFest2 = temp_IFest{2}; IAest2 = temp_IAest{2};
sest3 = temp_sest{3}; IFest3 = temp_IFest{3}; IAest3 = temp_IAest{3};
sest4 = temp_sest{4}; IFest4 = temp_IFest{4}; IAest4 = temp_IAest{4};

%% estimated IF估计IF
figure
set(gcf,'Position',[40 200 1280 1000]);	
plot(t, IF1, 'k+', t, IF2, 'k-.', t, IF3, 'k-', t, IF4, 'k--', 'linewidth', 2);
hold on
p1 = plot(t, IFest1, 'r-', 'linewidth', 1);
p2 = plot(t, IFest2, 'g-', 'linewidth', 1);
p3 = plot(t, IFest3, 'b-', 'linewidth', 1);
p4 = plot(t, IFest4, 'm-', 'linewidth', 1); % finally estimated IFs
xlabel('Time / Sec','FontSize',24,'FontName','Times New Roman');
ylabel('Frequency / Hz','FontSize',24,'FontName','Times New Roman');
set(gca,'YDir','normal')
set(gca,'FontSize',24);
set(gca,'linewidth',2);
set(gca,'FontName','Times New Roman')   
axis([0 1 100 500]);
legend('trueIF1','trueIF2','trueIF3','trueIF4','estiIF1','estiIF2','estiIF3','estiIF4',...
       'Location','northeastoutside','NumColumns',2);
title('4分量瞬时频率估计');
set(gcf,'Color','w');	

%% Reconstructed modes重构模态
%% 优化后的重构模态图
figure
set(gcf,'Position',[20 100 640 500]);	  
set(gcf,'Color','w');
% 创建数据对
original_signals = {Sig1, Sig2, Sig3, Sig4};
estimated_signals = {sest1, sest2, sest3, sest4};
component_labels = {'C1', 'C2', 'C3', 'C4'};
for i = 1:4
    subplot(4,1,i);
    % 绘制原始信号和重构信号
    plot(t, original_signals{i}, 'k', 'linewidth', 2);
    hold on;
    plot(t, estimated_signals{i}, 'b--', 'linewidth', 2);
    % 设置标签和格式
    ylabel(component_labels{i}, 'FontSize', 24, 'FontName', 'Times New Roman');
    set(gca, 'YDir', 'normal');
    set(gca, 'FontSize', 24);
    set(gca, 'linewidth', 2);
    axis([0 1 -1 1]);
    % 只在第一个子图添加图例
    if i == 1
        legend('原始', 'ACMD重构', 'Location', 'best');
    end
    % 只在最后两个子图添加x轴标签
    if i >= 3
        xlabel('Time / Sec', 'FontSize', 24, 'FontName', 'Times New Roman');
    end
    grid on; % 可选：添加网格以便更好地观察对齐
end
% 调整子图间距
sgtitle('信号重构对比', 'FontSize', 16, 'FontWeight', 'bold'); % 可选：添加总标题

%% adaptive time-frequency spectrum自适应时频谱
band = [0 SampFreq/2];
IFmulti = [IFest1;IFest2;IFest3;IFest4];
IAmulti = [IAest1;IAest2;IAest3;IAest4];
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
title('4分量自适应时频谱');

fprintf('=== 4分量分解性能评估 ===\n');
SNR1 = SNR(Sig1,sest1);
SNR2 = SNR(Sig2,sest2);
SNR3 = SNR(Sig3,sest3);
SNR4 = SNR(Sig4,sest4);
fprintf('分量1 SNR: %.2f dB\n', SNR1);
fprintf('分量2 SNR: %.2f dB\n', SNR2);
fprintf('分量3 SNR: %.2f dB\n', SNR3);
fprintf('分量4 SNR: %.2f dB\n', SNR4);

%% 计算原始信号的相位
% 原始信号的相位 (根据信号定义)
Phase1_true = 2*pi*(200*t + 1/2/pi*cos(2*pi*25*t));
Phase2_true = 2*pi*(350*t + 1/2/pi*cos(2*pi*20*t));
Phase3_true = 2*pi*(550*t + 1/2/pi*cos(2*pi*40*t));
Phase4_true = 2*pi*(800*t + 1/2/pi*cos(2*pi*15*t));
% 从ACMD估计的IA和IF重构相位
Phase1_est = cumtrapz(t, IFest1 * 2*pi);
Phase2_est = cumtrapz(t, IFest2 * 2*pi);
Phase3_est = cumtrapz(t, IFest3 * 2*pi);
Phase4_est = cumtrapz(t, IFest4 * 2*pi);

%% 优化后的相位对比图
figure
set(gcf,'Position',[20 100 640 500]);	
set(gcf,'Color','w');
% 创建数据对
true_phases = {Phase1_true, Phase2_true, Phase3_true, Phase4_true};
est_phases = {Phase1_est, Phase2_est, Phase3_est, Phase4_est};
phase_labels = {'True Phase 1', 'True Phase 2', 'True Phase 3', 'True Phase 4'};
est_labels = {'Estimated Phase 1', 'Estimated Phase 2', 'Estimated Phase 3', 'Estimated Phase 4'};
for i = 1:4
    subplot(4,1,i);
    % 绘制真实相位和估计相位
    plot(t, true_phases{i}, 'k', 'linewidth', 1);
    hold on;
    plot(t, est_phases{i}, 'r--', 'linewidth', 1);
    % 设置标签和格式
    ylabel('Phase / rad', 'FontSize', 16, 'FontName', 'Times New Roman');
    set(gca, 'FontSize', 16);
    set(gca, 'linewidth', 2);
    % 只在最后一个子图添加x轴标签
    if i == 4
        xlabel('Time / Sec', 'FontSize', 16, 'FontName', 'Times New Roman');
    end
    % 添加图例
    legend(phase_labels{i}, est_labels{i}, 'Location', 'best', 'FontSize', 12);
    grid on; % 可选：添加网格
end
% 调整子图间距
set(gcf, 'Position', [20 100 640 600]); % 调整图形大小以适应所有内容

%% 相位分析 ：Hilbert变换提取相位
% 对原始信号分量和重构信号分量进行Hilbert变换提取相位
original_signals = {Sig1, Sig2, Sig3, Sig4};
estimated_signals = {sest1, sest2, sest3, sest4};
% 预分配相位数组
phase_Sig = cell(1,4);
phase_sest = cell(1,4);
for i = 1:4
    % 计算原始信号的希尔伯特相位
    analytic_Sig = hilbert(original_signals{i});
    phase_Sig{i} = angle(analytic_Sig);
    % 计算ACMD重构信号的希尔伯特相位
    analytic_sest = hilbert(estimated_signals{i});
    phase_sest{i} = angle(analytic_sest);
end
% 将结果赋值给原变量（保持兼容性）
phase_Sig1 = phase_Sig{1}; phase_sest1 = phase_sest{1};
phase_Sig2 = phase_Sig{2}; phase_sest2 = phase_sest{2};
phase_Sig3 = phase_Sig{3}; phase_sest3 = phase_sest{3};
phase_Sig4 = phase_Sig{4}; phase_sest4 = phase_sest{4};

%% 希尔伯特相位对比图
figure('Position', [100, 100, 900, 700]);
% 数据准备
phase_orig = {phase_Sig1, phase_Sig2, phase_Sig3, phase_Sig4};
phase_est = {phase_sest1, phase_sest2, phase_sest3, phase_sest4};
freqs = [200, 350, 550, 800];
for i = 1:4
    % 相位比较
    subplot(4,2,2*i-1);
    plot(t, phase_orig{i}, 'k', t, phase_est{i}, 'r--', 'LineWidth', 1.5);
    title(sprintf('分量%d (%dHz)', i, freqs(i)));
    ylabel('相位 (rad)');
    grid on;
    if i==1, legend('原始', 'ACMD', 'Location', 'northeast'); end
    if i==4, xlabel('时间 (s)'); end
    % 相位误差
    subplot(4,2,2*i);
    phase_error = unwrap(phase_est{i}) - unwrap(phase_orig{i});
    plot(t, phase_error, 'b', 'LineWidth', 1.5);
    title(sprintf('分量%d相位误差', i));
    ylabel('误差 (rad)');
    grid on;
    if i==4, xlabel('时间 (s)'); end
       % 添加误差统计
    text(0.7, 0.8, sprintf('RMSE: %.3f', rms(phase_error)), ...
         'Units', 'normalized', 'BackgroundColor', 'white');
end

%% 输出匹配结果和IF对比
fprintf('\n=== 模态匹配结果和IF对比 ===\n');
% 根据匹配结果创建映射
mapping = zeros(1,4);
for i = 1:4
    mapping(matched_pairs(i)) = i;  % mapping(真实模态) = 估计模态
end

fprintf('模态对应关系:\n');
for true_mode = 1:4
    est_mode = mapping(true_mode);
    fprintf('真实模态%d ←→ 估计模态%d\n', true_mode, est_mode);
end
% 计算并显示IF估计误差
fprintf('\nIF估计:\n');
for mode = 1:4    
    % 获取当前模态的IFest变量
    current_IFest = eval(['IFest' num2str(mode)]);
    % 计算并输出平均值
    fprintf('模态%d IF平均值: %.2f Hz\n', mode, mean(current_IFest));
end

%% ============ FFT相位分析 ============
fprintf('\n=== 原始合成信号的FFT相位分析 ===\n');
N = length(Sig);
X = fft(Sig);
% 取单边频谱
X_single = X(1:floor(N/2)+1);
f_single = (0:floor(N/2))*SampFreq/N;
% 相位
phase_single = angle(X_single);
% 显示主要频率成分的相位
target_freqs = [200, 350, 550, 800]; % 根据您的4个信号频率设置
for i = 1:length(target_freqs)
    [~, idx] = min(abs(f_single - target_freqs(i)));
    fprintf('%dHz成分的相位: %.4f 弧度 (%.2f°)\n', ...
            target_freqs(i), phase_single(idx), rad2deg(phase_single(idx)));
end

%% 对ACMD分解后的分量进行FFT相位分析
fprintf('\n=== ACMD分解信号的FFT相位分析 ===\n');
% 一键式分析所有分量
components = {sest1, sest2, sest3, sest4};
freqs = [200, 350, 550, 800];
for i = 1:4
    N = length(components{i});
    X = fft(components{i});
    f = (0:floor(N/2))*SampFreq/N;
    Phase = angle(X(1:floor(N/2)+1));
    [~, idx] = min(abs(f - freqs(i)));
    fprintf('%dHz成分的相位: %.4f rad (%.2f°)\n', freqs(i), Phase(idx), rad2deg(Phase(idx)));
end

%% ========== 滤波器验证实验：验证AMCMD相位保持特性 ==========
fprintf('\n=== 滤波器验证实验：验证ACMD相位保持特性 ===\n');
%% 设计带通滤波器组
% 为每个模态设计相应的带通滤波器
f_centers = [200, 350, 550, 800];  % 中心频率
bandwidth = 30;  % 带宽 ±25Hz
fprintf('\n设计带通滤波器组:\n');
for i = 1:4
    fc = f_centers(i);
    f_low = fc - bandwidth/2;
    f_high = fc + bandwidth/2;
    fprintf('滤波器%d: 中心频率=%dHz, 通带=[%d-%d]Hz\n', i, fc, f_low, f_high);
    % 设计Butterworth带通滤波器
    [b{i}, a{i}] = butter(4, [f_low, f_high]/(SampFreq/2), 'bandpass');
end

%% 零相位滤波（作为理想参考）
fprintf('\n--- 零相位滤波结果 ---\n');
for i = 1:4
    % 使用filtfilt进行零相位滤波
    sig_filtered_zero = filtfilt(b{i}, a{i}, Sig);
    % 计算滤波后信号的FFT相位
    N = length(sig_filtered_zero);
    X = fft(sig_filtered_zero);
    X_single = X(1:floor(N/2)+1);
    f_single = (0:floor(N/2))*SampFreq/N;
    phase_filtered = angle(X_single);
    % 找到目标频率处的相位
    [~, idx] = min(abs(f_single - f_centers(i)));
    fprintf('%dHz成分的相位: %.4f 弧度 (%.2f°)\n', ...
            f_centers(i), phase_filtered(idx), rad2deg(phase_filtered(idx)));
end

%% 相位对比分析
fprintf('\n=== 相位对比分析 ===\n');
fprintf('频率(Hz)   原始信号   零相位滤波   ACMD分解\n');
fprintf('--------------------------------------------------------\n');
% 原始信号的相位（重新计算以确保一致性）
N = length(Sig);
X_orig = fft(Sig);
X_orig_single = X_orig(1:floor(N/2)+1);
f_single = (0:floor(N/2))*SampFreq/N;
phase_orig = angle(X_orig_single);
% 预存储ACMD相位值
phase_acmd_dynamic = zeros(1,4);
for i = 1:4
    fc = f_centers(i);
    [~, idx] = min(abs(f_single - fc));
    % 获取各种方法的相位
    phase_original = phase_orig(idx);
    % 零相位滤波相位
    sig_zero = filtfilt(b{i}, a{i}, Sig);
    X_zero = fft(sig_zero);
    X_zero_single = X_zero(1:floor(N/2)+1);
    phase_zero = angle(X_zero_single);
    phase_zero_val = phase_zero(idx);
    % 动态计算ACMD相位
    current_component = eval(['sest' num2str(i)]);
    N_acmd = length(current_component);
    X_acmd = fft(current_component);
    X_acmd_single = X_acmd(1:floor(N_acmd/2)+1);
    f_acmd_single = (0:floor(N_acmd/2))*SampFreq/N_acmd;
    phase_acmd = angle(X_acmd_single);
    [~, idx_acmd] = min(abs(f_acmd_single - fc));
    phase_acmd_val = phase_acmd(idx_acmd);
    phase_acmd_dynamic(i) = phase_acmd_val;
    fprintf('%4d      %7.4f     %7.4f     %7.4f\n', ...
            fc, phase_original, phase_zero_val, phase_acmd_val);
end

%% 相位误差计算
fprintf('\n=== 相位误差分析（相对于原始信号） ===\n');
fprintf('频率(Hz)   零相位滤波误差   ACMD误差\n');
fprintf('----------------------------------------\n');
for i = 1:4
    fc = f_centers(i);
    [~, idx] = min(abs(f_single - fc));
    phase_original = phase_orig(idx);
    
    % 计算各种方法的相位误差
    % 零相位滤波误差
    sig_zero = filtfilt(b{i}, a{i}, Sig);
    X_zero = fft(sig_zero);
    X_zero_single = X_zero(1:floor(N/2)+1);
    phase_zero = angle(X_zero_single);
    error_zero = abs(phase_zero(idx) - phase_original);
    % ACMD误差（使用动态计算的值）
    error_acmd = abs(phase_acmd_dynamic(i) - phase_original);
    fprintf('%4d        %8.4f        %8.4f\n', ...
            fc, error_zero, error_acmd);
end

%% 可视化对比（修正版）
figure('Position', [100, 100, 1200, 800]);
set(gcf, 'Color', 'w');
% 选择第一个模态进行详细分析（200Hz）
fc = 200;
i = 1;
% 原始信号
subplot(2,3,1);
plot(t, Sig, 'b', 'LineWidth', 1);
title('原始混合信号');
xlabel('时间 (s)');
ylabel('幅值');
grid on;
% 零相位滤波结果
sig_zero = filtfilt(b{i}, a{i}, Sig);
subplot(2,3,2);
plot(t, sig_zero, 'g', 'LineWidth', 1);
title('零相位滤波结果 (200Hz)');
xlabel('时间 (s)');
ylabel('幅值');
grid on;
% ACMD分解结果
subplot(2,3,3);
plot(t, sest1, 'm', 'LineWidth', 1);
title('ACMD分解结果 (200Hz)');
xlabel('时间 (s)');
ylabel('幅值');
grid on;
% 相位对比（局部）
subplot(2,3,4);
t_zoom = 0.1:0.001:0.2;  % 放大时间区间
idx_zoom = find(t >= 0.1 & t <= 0.2);
% 归一化以便比较
sig_zero_norm = sig_zero / max(abs(sig_zero));
sest1_norm = sest1 / max(abs(sest1));
plot(t(idx_zoom), sig_zero_norm(idx_zoom), 'g-', 'LineWidth', 2);
hold on;
plot(t(idx_zoom), sest1_norm(idx_zoom), 'm:', 'LineWidth', 2);
title('相位对比（局部放大）');
xlabel('时间 (s)');
ylabel('归一化幅值');
legend('零相位滤波', 'ACMD分解', 'Location', 'best');
grid on;
% 相位误差柱状图
subplot(2,3,5);
errors = zeros(1,2);
for j = 1:4
    [~, idx] = min(abs(f_single - f_centers(j)));
    phase_original = phase_orig(idx);
    % 零相位滤波误差
    sig_zero_j = filtfilt(b{j}, a{j}, Sig);
    X_zero_j = fft(sig_zero_j);
    phase_zero_j = angle(X_zero_j(1:floor(N/2)+1));
    errors(1) = errors(1) + abs(phase_zero_j(idx) - phase_original);
    % ACMD误差（使用动态计算的值）
    errors(2) = errors(2) + abs(phase_acmd_dynamic(j) - phase_original);
end

errors = errors / 4;  % 平均误差
bar(errors);
set(gca, 'XTickLabel', {'零相位滤波', 'ACMD分解'});
ylabel('平均相位误差 (弧度)');
title('平均相位误差对比');
grid on;
% 添加FFT相位对比图
subplot(2,3,6);
% 选择第一个频率进行详细FFT相位对比
fc_idx = 1;
freq_range = (f_centers(fc_idx)-30):(f_centers(fc_idx)+30);
[~, idx_start] = min(abs(f_single - (f_centers(fc_idx)-30)));
[~, idx_end] = min(abs(f_single - (f_centers(fc_idx)+30)));
% 原始信号相位
plot(f_single(idx_start:idx_end), phase_orig(idx_start:idx_end), 'b-', 'LineWidth', 1.5);
hold on;
% 零相位滤波相位
sig_zero_plot = filtfilt(b{fc_idx}, a{fc_idx}, Sig);
X_zero_plot = fft(sig_zero_plot);
X_zero_single_plot = X_zero_plot(1:floor(N/2)+1);
phase_zero_plot = angle(X_zero_single_plot);
plot(f_single(idx_start:idx_end), phase_zero_plot(idx_start:idx_end), 'g--', 'LineWidth', 1.5);
% ACMD相位
current_component_plot = eval(['sest' num2str(fc_idx)]);
N_acmd_plot = length(current_component_plot);
X_acmd_plot = fft(current_component_plot);
X_acmd_single_plot = X_acmd_plot(1:floor(N_acmd_plot/2)+1);
f_acmd_single_plot = (0:floor(N_acmd_plot/2))*SampFreq/N_acmd_plot;
phase_acmd_plot = angle(X_acmd_single_plot);
[~, idx_start_acmd] = min(abs(f_acmd_single_plot - (f_centers(fc_idx)-30)));
[~, idx_end_acmd] = min(abs(f_acmd_single_plot - (f_centers(fc_idx)+30)));
plot(f_acmd_single_plot(idx_start_acmd:idx_end_acmd), phase_acmd_plot(idx_start_acmd:idx_end_acmd), 'm:', 'LineWidth', 1.5);
xlabel('频率 (Hz)');
ylabel('相位 (弧度)');
title('FFT相位对比 (200Hz附近)');
legend('原始信号', '零相位滤波', 'ACMD分解', 'Location', 'best');
grid on;
sgtitle('ACMD相位保持特性验证', 'FontSize', 16, 'FontWeight', 'bold');

%% 结论分析
fprintf('\n=== 实验结论 ===\n');
% 计算平均相位误差
avg_error_zero = 0;
avg_error_acmd = 0;
for i = 1:4
    fc = f_centers(i);
    [~, idx] = min(abs(f_single - fc));
    phase_original = phase_orig(idx);
    % 零相位滤波误差
    sig_zero = filtfilt(b{i}, a{i}, Sig);
    X_zero = fft(sig_zero);
    phase_zero = angle(X_zero(1:floor(N/2)+1));
    avg_error_zero = avg_error_zero + abs(phase_zero(idx) - phase_original);
    % ACMD误差（使用动态计算的值）
    avg_error_acmd = avg_error_acmd + abs(phase_acmd_dynamic(i) - phase_original);
end

avg_error_zero = avg_error_zero / 4;
avg_error_acmd = avg_error_acmd / 4;

fprintf('平均相位误差:\n');
fprintf('  零相位滤波: %.4f 弧度\n', avg_error_zero);
fprintf('  ACMD分解:   %.4f 弧度\n', avg_error_acmd);

% 添加详细的性能评估
fprintf('\n=== 详细性能评估 ===\n');
fprintf('分量   频率(Hz)   原始相位(°)   ACMD相位(°)   相位差(°)\n');
fprintf('----------------------------------------------------\n');

for i = 1:4
    fc = f_centers(i);
    [~, idx] = min(abs(f_single - fc));
    phase_original = phase_orig(idx);
    
    phase_diff = rad2deg(abs(phase_acmd_dynamic(i) - phase_original));
    
    fprintf('M%d      %5d       %7.2f       %7.2f       %6.2f\n', ...
            i, fc, rad2deg(phase_original), rad2deg(phase_acmd_dynamic(i)), phase_diff);
end
