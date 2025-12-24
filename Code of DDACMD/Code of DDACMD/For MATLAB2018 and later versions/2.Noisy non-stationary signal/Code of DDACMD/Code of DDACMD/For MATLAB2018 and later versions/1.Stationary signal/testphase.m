%%%%%%%%% Stationary signal with Phase Analysis %%%%%%%%%
clc;
clear;
close all;
SampFreq = 300;
t = 0:1/SampFreq:1-1/SampFreq;
Sig1 = sin(20*pi*t); % mode 1
Sig2 = 0.5*cos(40*pi*t+pi/6); % mode 2
IF2 = linspace(20,20,length(t)); % instantaneous frequency (IF) 2
Sig3 = 0.5*cos(50*pi*t+pi/3); % mode 3
IF3 = linspace(25,25,length(t)); % IF 3
Sig4 = 0.5*cos(60*pi*t+pi/2); % mode 4
IF4 = linspace(30,30,length(t)); % IF 4

Sig = Sig1 + Sig2 + Sig3 + Sig4;
% noise = addnoise(length(Sig),0,0.3);
% Sign = Sig+noise; 
Sign = Sig;
figure
set(gcf,'Position',[20 100 640 500]);
plot(t,Sign,'b','linewidth',2);
xlabel('Time (s)','FontSize',24);
ylabel('Amplitude','FontSize',24);
set(gca,'FontSize',24,'FontName','Times New Roman','linewidth',2);
set(gca,'looseInset',[0.02 0.02 0.02 0.02])
axis([0 1 -2 6]);

%% Fourier spectrum
Spec = 2*abs(fft(Sign))/length(Sign);
Spec = Spec(1:round(end/2));
Freqbin = linspace(0,SampFreq/2,length(Spec));
figure
set(gcf,'Position',[20 100 640 500]);
plot(Freqbin,Spec,'b','linewidth',2)
xlabel('Frequency (Hz)','FontSize',24);
ylabel('Amplitude','FontSize',24);
set(gca,'FontSize',24,'FontName','Times New Roman','linewidth',2);
set(gca,'looseInset',[0.02 0.02 0.02 0.02])

%%
fprintf('\n========== 原始各模式信号的相位分析 ==========\n');

N = length(Sig2);

% 对原始的单独模式信号做FFT
X_sig2 = fft(Sig2);
X_sig3 = fft(Sig3);
X_sig4 = fft(Sig4);

X_single_sig2 = X_sig2(1:floor(N/2)+1);
X_single_sig3 = X_sig3(1:floor(N/2)+1);
X_single_sig4 = X_sig4(1:floor(N/2)+1);

f_single = (0:floor(N/2))*SampFreq/N;

phase_sig2 = angle(X_single_sig2);
phase_sig3 = angle(X_single_sig3);
phase_sig4 = angle(X_single_sig4);

% 检测各个模式的相位
[~, idx20] = min(abs(f_single - 20));  % Sig2: 20Hz
[~, idx25] = min(abs(f_single - 25));  % Sig3: 25Hz
[~, idx30] = min(abs(f_single - 30));  % Sig4: 30Hz

fprintf('原始单独模式信号:\n');
fprintf('  Sig2 @ %.2f Hz: 相位 = %.4f 弧度 (%.2f°)\n', ...
        f_single(idx20), phase_sig2(idx20), rad2deg(phase_sig2(idx20)));
fprintf('  Sig3 @ %.2f Hz: 相位 = %.4f 弧度 (%.2f°)\n', ...
        f_single(idx25), phase_sig3(idx25), rad2deg(phase_sig3(idx25)));
fprintf('  Sig4 @ %.2f Hz: 相位 = %.4f 弧度 (%.2f°)\n', ...
        f_single(idx30), phase_sig4(idx30), rad2deg(phase_sig4(idx30)));

% %%
% fprintf('\n========== 混合信号的相位分析（仅供参考）==========\n');
% 
% X_mixed = fft(Sign);
% X_single_mixed = X_mixed(1:floor(N/2)+1);
% phase_mixed = angle(X_single_mixed);
% 
% fprintf('混合信号Sign（注意：这是叠加后的相位，不是真实的单模式相位）:\n');
% fprintf('  @ %.2f Hz: 相位 = %.4f 弧度 (%.2f°)\n', ...
%         f_single(idx20), phase_mixed(idx20), rad2deg(phase_mixed(idx20)));
% fprintf('  @ %.2f Hz: 相位 = %.4f 弧度 (%.2f°)\n', ...
%         f_single(idx25), phase_mixed(idx25), rad2deg(phase_mixed(idx25)));
% fprintf('  @ %.2f Hz: 相位 = %.4f 弧度 (%.2f°)\n', ...
%         f_single(idx30), phase_mixed(idx30), rad2deg(phase_mixed(idx30)));

%% DDACMD
tic
[iniIF,eIF,eIA,IMF] = DDACMD(Sign,SampFreq);
toc

%%
fprintf('\n========== 重构信号相位分析 ==========\n');

% 检测IMF(2,:) - 对应30Hz (Sig4)
X_imf2 = fft(IMF(2,:));
X_single_imf2 = X_imf2(1:floor(N/2)+1);
phase_imf2 = angle(X_single_imf2);

% 检测IMF(3,:) - 对应25Hz (Sig3)
X_imf3 = fft(IMF(3,:));
X_single_imf3 = X_imf3(1:floor(N/2)+1);
phase_imf3 = angle(X_single_imf3);

% 检测IMF(4,:) - 对应20Hz (Sig2)
X_imf4 = fft(IMF(4,:));
X_single_imf4 = X_imf4(1:floor(N/2)+1);
phase_imf4 = angle(X_single_imf4);

fprintf('重构信号IMF:\n');
fprintf('  IMF(4) @ %.2f Hz: 相位 = %.4f 弧度 (%.2f°)\n', ...
        f_single(idx20), phase_imf4(idx20), rad2deg(phase_imf4(idx20)));
fprintf('  IMF(3) @ %.2f Hz: 相位 = %.4f 弧度 (%.2f°)\n', ...
        f_single(idx25), phase_imf3(idx25), rad2deg(phase_imf3(idx25)));
fprintf('  IMF(2) @ %.2f Hz: 相位 = %.4f 弧度 (%.2f°)\n', ...
        f_single(idx30), phase_imf2(idx30), rad2deg(phase_imf2(idx30)));

%%
fprintf('\n========== 相位变化分析（原始单模式 vs 重构IMF）==========\n');

phase_diff_20 = phase_imf4(idx20) - phase_sig2(idx20);
phase_diff_25 = phase_imf3(idx25) - phase_sig3(idx25);
phase_diff_30 = phase_imf2(idx30) - phase_sig4(idx30);

fprintf('20Hz模式 (Sig2 vs IMF4):\n');
fprintf('  相位变化: %.4f 弧度 (%.2f°)\n', phase_diff_20, rad2deg(phase_diff_20));

fprintf('25Hz模式 (Sig3 vs IMF3):\n');
fprintf('  相位变化: %.4f 弧度 (%.2f°)\n', phase_diff_25, rad2deg(phase_diff_25));

fprintf('30Hz模式 (Sig4 vs IMF2):\n');
fprintf('  相位变化: %.4f 弧度 (%.2f°)\n', phase_diff_30, rad2deg(phase_diff_30));

%%
figure
set(gcf,'Position',[20 100 1400 500]);

subplot(1,3,1)
freq_range = max(1,idx20-10):min(length(f_single),idx20+10);%创建一个从 idx20 左侧10个点到右侧10个点的索引范围，同时通过 max 和 min 函数确保这个范围的边界不会超出数组的有效索引区间 [1, length(f_single)]。
plot(f_single(freq_range), rad2deg(phase_sig2(freq_range)), 'b-', 'linewidth', 2);
hold on;
plot(f_single(freq_range), rad2deg(phase_imf4(freq_range)), 'r--', 'linewidth', 2);
plot(f_single(idx20), rad2deg(phase_sig2(idx20)), 'bo', 'MarkerSize', 10, 'linewidth', 2);
plot(f_single(idx20), rad2deg(phase_imf4(idx20)), 'ro', 'MarkerSize', 10, 'linewidth', 2);
xlabel('Frequency (Hz)','FontSize',14);
ylabel('Phase (°)','FontSize',14);
title('20Hz (Sig2 vs IMF4)','FontSize',16);
legend('Original Sig2', 'Reconstructed IMF4', 'Location', 'best');
grid on;
set(gca,'FontSize',12,'FontName','Times New Roman','linewidth',1.5);

subplot(1,3,2)
freq_range = max(1,idx25-10):min(length(f_single),idx25+10);
plot(f_single(freq_range), rad2deg(phase_sig3(freq_range)), 'b-', 'linewidth', 2);
hold on;
plot(f_single(freq_range), rad2deg(phase_imf3(freq_range)), 'r--', 'linewidth', 2);
plot(f_single(idx25), rad2deg(phase_sig3(idx25)), 'bo', 'MarkerSize', 10, 'linewidth', 2);
plot(f_single(idx25), rad2deg(phase_imf3(idx25)), 'ro', 'MarkerSize', 10, 'linewidth', 2);
xlabel('Frequency (Hz)','FontSize',14);
ylabel('Phase (°)','FontSize',14);
title('25Hz (Sig3 vs IMF3)','FontSize',16);
legend('Original Sig3', 'Reconstructed IMF3', 'Location', 'best');
grid on;
set(gca,'FontSize',12,'FontName','Times New Roman','linewidth',1.5);

subplot(1,3,3)
freq_range = max(1,idx30-10):min(length(f_single),idx30+10);
plot(f_single(freq_range), rad2deg(phase_sig4(freq_range)), 'b-', 'linewidth', 2);
hold on;
plot(f_single(freq_range), rad2deg(phase_imf2(freq_range)), 'r--', 'linewidth', 2);
plot(f_single(idx30), rad2deg(phase_sig4(idx30)), 'bo', 'MarkerSize', 10, 'linewidth', 2);
plot(f_single(idx30), rad2deg(phase_imf2(idx30)), 'ro', 'MarkerSize', 10, 'linewidth', 2);
xlabel('Frequency (Hz)','FontSize',14);
ylabel('Phase (°)','FontSize',14);
title('30Hz (Sig4 vs IMF2)','FontSize',16);
legend('Original Sig4', 'Reconstructed IMF2', 'Location', 'best');
grid on;
set(gca,'FontSize',12,'FontName','Times New Roman','linewidth',1.5);

%% Estimated IF
figure
set(gcf,'Position',[20 100 640 500]);
plot(t,IF2,'b-',t,iniIF(4,:),'k-.',t,eIF(4,:),'r--','linewidth',2) 
hold on
plot(t,IF3,'b-',t,iniIF(3,:),'k-.',t,eIF(3,:),'r--','linewidth',2)
hold on
plot(t,IF4,'b-',t,iniIF(2,:),'k-.',t,eIF(2,:),'r--','linewidth',2) 
xlabel('Time (s)','FontSize',24);
ylabel('Frequency (Hz)','FontSize',24);
set(gca,'FontSize',24,'FontName','Times New Roman','linewidth',2);
set(gca,'looseInset',[0.02 0.02 0.02 0.02])
axis([0 1 0 50]);

%% Reconstructed modes
figure
set(gcf,'Position',[20 100 640 500]);

axes('position',[0.13 0.81 0.83 0.14]);
plot(t,Sig1,'r-','MarkerIndices',1:60:length(t),'linewidth',2);
hold on
plot(t,IMF(1,:),'b--','linewidth',2);	
axis([0 1 -1 5]);
set(gca,'xtick',[]);set(gca,'ytick',[-1 2 5]);
ylabel('m1','FontSize',24);
set(gca,'FontSize',24,'FontName','Times New Roman','linewidth',2);

axes('position',[0.13 0.60 0.83 0.14]);
plot(t,Sig4,'r-','MarkerIndices',1:60:length(t),'linewidth',2);
hold on
plot(t,IMF(2,:),'b--','linewidth',2);
axis([0 1 -1.2 1.2]);
set(gca,'xtick',[]);set(gca,'ytick',[-1 0 1]);
ylabel('m2','FontSize',24);
set(gca,'FontSize',24,'FontName','Times New Roman','linewidth',2);

axes('position',[0.13 0.39 0.83 0.14]);
plot(t,Sig3,'r-','MarkerIndices',1:60:length(t),'linewidth',2);
hold on
plot(t,IMF(3,:),'b--','linewidth',2);
axis([0 1 -1.2 1.2]);
set(gca,'xtick',[]);set(gca,'ytick',[-1 0 1]);
ylabel('m3','FontSize',24);
set(gca,'FontSize',24,'FontName','Times New Roman','linewidth',2);

axes('position',[0.13 0.18 0.83 0.14]);
plot(t,Sig2,'r-','MarkerIndices',1:60:length(t),'linewidth',2);
hold on
plot(t,IMF(4,:),'b--','linewidth',2);
axis([0 1 -1.2 1.2]);
set(gca,'xtick',[0:0.2:3]);set(gca,'ytick',[-1 0 1]);
ylabel('m4','FontSize',24);
xlabel('Time (s)','FontSize',24);
set(gca,'FontSize',24,'FontName','Times New Roman','linewidth',2);





%%%%%%%%% Stationary signal with Phase Analysis (Robust Version) %%%%%%%%%
clc;
clear;
close all;

%% 1. 信号生成
SampFreq = 300;
t = 0:1/SampFreq:1-1/SampFreq;
N = length(t);

% 定义原始信号模态及其理论参数
% 模态1: 10Hz, 相位 -pi/2 (-90 deg)
Sig1 = sin(20*pi*t);         
IF1 = 10;
Phase1_theory_deg = -90;

% 模态2: 20Hz, 相位 +pi/6 (30 deg)
Sig2 = 0.5*cos(40*pi*t + pi/6); 
IF2 = 20;
Phase2_theory_deg = 30;

% 模态3: 25Hz, 相位 +pi/3 (60 deg)
Sig3 = 0.5*cos(50*pi*t + pi/3); 
IF3 = 25;
Phase3_theory_deg = 60;

% 模态4: 30Hz, 相位 +pi/2 (90 deg)
Sig4 = 0.5*cos(60*pi*t + pi/2); 
IF4 = 30;
Phase4_theory_deg = 90;

% 混合信号
Sign = Sig1 + Sig2 + Sig3 + Sig4;

%% 2. 建立基准相位 (黄金标准)
fprintf('\n========== 建立基准相位 (黄金标准) ==========\n');
f_single = (0:floor(N/2))*SampFreq/N;

% 将所有原始信号和理论参数放入 cell array 以便循环处理
OriginalSigs = {Sig1, Sig2, Sig3, Sig4};
TargetFreqs = [IF1, IF2, IF3, IF4];
TheoryPhases_deg = [Phase1_theory_deg, Phase2_theory_deg, Phase3_theory_deg, Phase4_theory_deg];
GoldenPhases_rad = zeros(1, 4);

for i = 1:4
    X_sig = fft(OriginalSigs{i});
    X_single_sig = X_sig(1:floor(N/2)+1);
    phase_sig = angle(X_single_sig);
    
    [~, idx] = min(abs(f_single - TargetFreqs(i)));
    GoldenPhases_rad(i) = phase_sig(idx);
    
    fprintf('模态 %d (%d Hz):\n', i, TargetFreqs(i));
    fprintf('  理论相位: %.2f°\n', TheoryPhases_deg(i));
    fprintf('  FFT计算基准相位: %.4f rad (%.2f°)\n', GoldenPhases_rad(i), rad2deg(GoldenPhases_rad(i)));
end

%% 3. DDACMD分解
fprintf('\n========== 运行DDACMD ==========\n');
tic
[iniIF, eIF, eIA, IMF] = DDACMD(Sign, SampFreq);
toc
fprintf('DDACMD分解得到 %d 个模态。\n', size(IMF,1));

%% 4. 智能匹配IMF与原始信号 (核心改进)
fprintf('\n========== 自动匹配IMF与原始信号 ==========\n');

num_imfs = size(IMF, 1);
matched_imfs = cell(1, 4);
imf_is_matched = zeros(1, num_imfs); % 标记IMF是否已被匹配

for i = 1:4 % 遍历每一个目标频率
    target_freq = TargetFreqs(i);
    best_match_idx = -1;
    min_freq_diff = inf;
    
    for j = 1:num_imfs % 遍历所有分解出的IMF
        if imf_is_matched(j) == 1, continue; end % 如果此IMF已被匹配，则跳过
        
        % 计算当前IMF的主频
        X_imf_temp = fft(IMF(j, :));
        [~, max_idx] = max(abs(X_imf_temp(1:floor(N/2)+1)));
        main_freq = f_single(max_idx);
        
        freq_diff = abs(main_freq - target_freq);
        if freq_diff < min_freq_diff
            min_freq_diff = freq_diff;
            best_match_idx = j;
        end
    end
    
    matched_imfs{i} = IMF(best_match_idx, :); % 将匹配到的IMF存起来
    imf_is_matched(best_match_idx) = 1; % 标记
    fprintf('  原始模态 %d (%.1f Hz) -> 匹配到 IMF(%d)\n', i, target_freq, best_match_idx);
end

%% 5. 计算重构信号相位并对比
fprintf('\n========== 相位误差分析 ==========\n');
fprintf('模态  频率(Hz)  基准相位(°)  重构相位(°)  相位差(°)\n');
fprintf('----------------------------------------------------------\n');

for i = 1:4
    % 对匹配到的IMF进行FFT
    X_imf = fft(matched_imfs{i});
    X_single_imf = X_imf(1:floor(N/2)+1);
    phase_imf = angle(X_single_imf);
    
    [~, idx] = min(abs(f_single - TargetFreqs(i)));
    reconstructed_phase_rad = phase_imf(idx);
    
    % 计算相位差 (使用 angdiff 处理周期性)
    phase_diff_rad = angdiff(reconstructed_phase_rad, GoldenPhases_rad(i));
    
    fprintf(' %d    %5.1f      %8.2f      %8.2f       %7.2f\n', ...
            i, TargetFreqs(i), rad2deg(GoldenPhases_rad(i)), ...
            rad2deg(reconstructed_phase_rad), rad2deg(phase_diff_rad));
end