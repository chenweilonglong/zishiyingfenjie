%%%%%%%%% Noisy non-stationary signal with Phase Analysis %%%%%%%%%
clc;
clear;
close all;
SampFreq = 1500;
t = 0:1/SampFreq:3-1/SampFreq;
a1 = 1+0.3*cos(2*pi*t); % Instantaneous amplitude (IA) 1
Sig1 = a1.*cos(2*pi*(8*t.^3+16*t.^2+80*t)+sin(10*pi*t)); % mode 1
IF1 = 24*t.^2+32*t+80+5*cos(10*pi*t); % instantaneous frequency (IF) 1
a2 =1+0.3*cos(2*pi*t+pi/4); % IA 2
Sig2 = a2.*cos(2*pi*(6*t.^3+12*t.^2+60*t)+sin(10*pi*t)); % mode 2
IF2 = 18*t.^2+24*t+60+5*cos(10*pi*t); % IF 2
a3 =1+0.3*cos(2*pi*t+pi/2); % IA 3
Sig3 = a3.*cos(2*pi*(4*t.^3+8*t.^2+40*t)+sin(10*pi*t));  % mode 3
IF3 = 12*t.^2+16*t+40+5*cos(10*pi*t); % IF 3
Sig = Sig1 + Sig2 + Sig3;
% noise = addnoise(length(Sig),0,0.5);
% Sign = Sig+noise; 
Sign = Sig;

figure
set(gcf,'Position',[20 100 640 500]);
set(gcf,'Color','w');
plot(t,Sign,'b-','linewidth',1);
axis([0 3 -6 6]);
set(gca,'xtick',[0:1:3]);set(gca,'ytick',[-6:2:6]);
xlabel('Time (s)','FontSize',24);
ylabel('Amplitude','FontSize',24);
set(gca,'FontSize',24,'FontName','Times New Roman','linewidth',2);
set(gca,'looseInset',[0.02 0.02 0.02 0.02])

%% Time-frequency distribution (TFD) by STFT
figure
[Spec,f] = STFT(Sign',SampFreq,512,218);
imagesc(t,f,abs(Spec));  
set(gcf,'Position',[20 100 640 500]);	
axis([0 3 0 500]);
xlabel('Time (s)','FontSize',24);
ylabel('Frequency (Hz)','FontSize',24);
set(gca,'YDir','normal');colormap('jet')
set(gca,'FontSize',24,'FontName','Times New Roman','linewidth',2);
set(gca,'looseInset',[0.02 0.02 0.02 0.02])

%% ========== 原始各模式信号的相位分析 ==========
fprintf('\n========== 原始各模式信号的相位分析 ==========\n');

% Mode 1 (Sig1) - 使用FFT方法
N1 = length(Sig1);
X1 = fft(Sig1);
X1_single = X1(1:floor(N1/2)+1);
f1_single = (0:floor(N1/2))*SampFreq/N1;
phase1_single = angle(X1_single);

% Mode 2 (Sig2)
N2 = length(Sig2);
X2 = fft(Sig2);
X2_single = X2(1:floor(N2/2)+1);
f2_single = (0:floor(N2/2))*SampFreq/N2;
phase2_single = angle(X2_single);

% Mode 3 (Sig3)
N3 = length(Sig3);
X3 = fft(Sig3);
X3_single = X3(1:floor(N3/2)+1);
f3_single = (0:floor(N3/2))*SampFreq/N3;
phase3_single = angle(X3_single);

% 由于是非平稳信号,选择平均频率附近的峰值
% Mode 1平均频率约为80+32*1.5+24*1.5^2 = 188Hz
% Mode 2平均频率约为60+24*1.5+18*1.5^2 = 136.5Hz  
% Mode 3平均频率约为40+16*1.5+12*1.5^2 = 91Hz

% 寻找频谱峰值
[~, idx1_peak] = max(abs(X1_single(f1_single>150 & f1_single<250)));
idx1_peak = idx1_peak + find(f1_single>150, 1) - 1;

[~, idx2_peak] = max(abs(X2_single(f2_single>100 & f2_single<180)));
idx2_peak = idx2_peak + find(f2_single>100, 1) - 1;

[~, idx3_peak] = max(abs(X3_single(f3_single>60 & f3_single<120)));
idx3_peak = idx3_peak + find(f3_single>60, 1) - 1;

fprintf('\n原始模式信号的主频率成分相位:\n');
fprintf('  Sig1 (%.2f Hz): 相位 = %.4f 弧度 (%.2f°)\n', ...
        f1_single(idx1_peak), phase1_single(idx1_peak), rad2deg(phase1_single(idx1_peak)));
fprintf('  Sig2 (%.2f Hz): 相位 = %.4f 弧度 (%.2f°)\n', ...
        f2_single(idx2_peak), phase2_single(idx2_peak), rad2deg(phase2_single(idx2_peak)));
fprintf('  Sig3 (%.2f Hz): 相位 = %.4f 弧度 (%.2f°)\n', ...
        f3_single(idx3_peak), phase3_single(idx3_peak), rad2deg(phase3_single(idx3_peak)));

%% ========== 原始混合信号的相位分析 ==========
fprintf('\n========== 原始混合信号的相位分析 ==========\n');

N_sign = length(Sign);
X_sign = fft(Sign);
X_sign_single = X_sign(1:floor(N_sign/2)+1);
f_sign_single = (0:floor(N_sign/2))*SampFreq/N_sign;
phase_sign_single = angle(X_sign_single);

% 在各模式的主频率附近寻找混合信号的相位
[~, idx_sign1] = min(abs(f_sign_single - f1_single(idx1_peak)));
[~, idx_sign2] = min(abs(f_sign_single - f2_single(idx2_peak)));
[~, idx_sign3] = min(abs(f_sign_single - f3_single(idx3_peak)));

fprintf('\n混合信号Sign在各主频率处的相位:\n');
fprintf('  %.2f Hz: 相位 = %.4f 弧度 (%.2f°)\n', ...
        f_sign_single(idx_sign1), phase_sign_single(idx_sign1), rad2deg(phase_sign_single(idx_sign1)));
fprintf('  %.2f Hz: 相位 = %.4f 弧度 (%.2f°)\n', ...
        f_sign_single(idx_sign2), phase_sign_single(idx_sign2), rad2deg(phase_sign_single(idx_sign2)));
fprintf('  %.2f Hz: 相位 = %.4f 弧度 (%.2f°)\n', ...
        f_sign_single(idx_sign3), phase_sign_single(idx_sign3), rad2deg(phase_sign_single(idx_sign3)));

%% DDACMD
tic
[iniIF,eIF,eIA,IMF] = DDACMD(Sign,SampFreq);
toc

%% ========== 重构信号的相位分析 ==========
fprintf('\n========== 重构信号的相位分析 ==========\n');

% IMF(1,:) - 对应 Sig1
N_imf1 = length(IMF(1,:));
X_imf1 = fft(IMF(1,:));
X_imf1_single = X_imf1(1:floor(N_imf1/2)+1);
f_imf1_single = (0:floor(N_imf1/2))*SampFreq/N_imf1;
phase_imf1_single = angle(X_imf1_single);

% IMF(2,:) - 对应 Sig2
N_imf2 = length(IMF(2,:));
X_imf2 = fft(IMF(2,:));
X_imf2_single = X_imf2(1:floor(N_imf2/2)+1);
f_imf2_single = (0:floor(N_imf2/2))*SampFreq/N_imf2;
phase_imf2_single = angle(X_imf2_single);

% IMF(3,:) - 对应 Sig3
N_imf3 = length(IMF(3,:));
X_imf3 = fft(IMF(3,:));
X_imf3_single = X_imf3(1:floor(N_imf3/2)+1);
f_imf3_single = (0:floor(N_imf3/2))*SampFreq/N_imf3;
phase_imf3_single = angle(X_imf3_single);

% 在相同频率处检测相位
[~, idx_imf1] = min(abs(f_imf1_single - f1_single(idx1_peak)));
[~, idx_imf2] = min(abs(f_imf2_single - f2_single(idx2_peak)));
[~, idx_imf3] = min(abs(f_imf3_single - f3_single(idx3_peak)));

fprintf('\n重构信号IMF在各主频率处的相位:\n');
fprintf('  IMF(1) at %.2f Hz: 相位 = %.4f 弧度 (%.2f°)\n', ...
        f_imf1_single(idx_imf1), phase_imf1_single(idx_imf1), rad2deg(phase_imf1_single(idx_imf1)));
fprintf('  IMF(2) at %.2f Hz: 相位 = %.4f 弧度 (%.2f°)\n', ...
        f_imf2_single(idx_imf2), phase_imf2_single(idx_imf2), rad2deg(phase_imf2_single(idx_imf2)));
fprintf('  IMF(3) at %.2f Hz: 相位 = %.4f 弧度 (%.2f°)\n', ...
        f_imf3_single(idx_imf3), phase_imf3_single(idx_imf3), rad2deg(phase_imf3_single(idx_imf3)));

%% ========== 相位变化分析 ==========
fprintf('\n========== 相位变化分析 ==========\n');
fprintf('处理前后相位差异:\n');
fprintf('  Mode1: Δ相位 = %.4f 弧度 (%.2f°)\n', ...
        phase_imf1_single(idx_imf1) - phase1_single(idx1_peak), ...
        rad2deg(phase_imf1_single(idx_imf1) - phase1_single(idx1_peak)));
fprintf('  Mode2: Δ相位 = %.4f 弧度 (%.2f°)\n', ...
        phase_imf2_single(idx_imf2) - phase2_single(idx2_peak), ...
        rad2deg(phase_imf2_single(idx_imf2) - phase2_single(idx2_peak)));
fprintf('  Mode3: Δ相位 = %.4f 弧度 (%.2f°)\n', ...
        phase_imf3_single(idx_imf3) - phase3_single(idx3_peak), ...
        rad2deg(phase_imf3_single(idx_imf3) - phase3_single(idx3_peak)));

%% ========== 相位谱可视化对比 ==========
figure
set(gcf,'Position',[20 100 1400 500]);

subplot(1,3,1)
plot(f1_single, rad2deg(phase1_single), 'b-', 'linewidth', 1.5);
hold on;
plot(f_imf1_single, rad2deg(phase_imf1_single), 'r--', 'linewidth', 1.5);
plot(f1_single(idx1_peak), rad2deg(phase1_single(idx1_peak)), 'bo', 'MarkerSize', 10, 'linewidth', 2);
plot(f_imf1_single(idx_imf1), rad2deg(phase_imf1_single(idx_imf1)), 'ro', 'MarkerSize', 10, 'linewidth', 2);
xlabel('Frequency (Hz)','FontSize',14);
ylabel('Phase (°)','FontSize',14);
title('Mode 1 相位谱对比','FontSize',16);
legend('Original Sig1', 'Reconstructed IMF1', 'Location', 'best');
xlim([150 250]);
grid on;
set(gca,'FontSize',12,'FontName','Times New Roman','linewidth',1.5);

subplot(1,3,2)
plot(f2_single, rad2deg(phase2_single), 'b-', 'linewidth', 1.5);
hold on;
plot(f_imf2_single, rad2deg(phase_imf2_single), 'r--', 'linewidth', 1.5);
plot(f2_single(idx2_peak), rad2deg(phase2_single(idx2_peak)), 'bo', 'MarkerSize', 10, 'linewidth', 2);
plot(f_imf2_single(idx_imf2), rad2deg(phase_imf2_single(idx_imf2)), 'ro', 'MarkerSize', 10, 'linewidth', 2);
xlabel('Frequency (Hz)','FontSize',14);
ylabel('Phase (°)','FontSize',14);
title('Mode 2 相位谱对比','FontSize',16);
legend('Original Sig2', 'Reconstructed IMF2', 'Location', 'best');
xlim([100 180]);
grid on;
set(gca,'FontSize',12,'FontName','Times New Roman','linewidth',1.5);

subplot(1,3,3)
plot(f3_single, rad2deg(phase3_single), 'b-', 'linewidth', 1.5);
hold on;
plot(f_imf3_single, rad2deg(phase_imf3_single), 'r--', 'linewidth', 1.5);
plot(f3_single(idx3_peak), rad2deg(phase3_single(idx3_peak)), 'bo', 'MarkerSize', 10, 'linewidth', 2);
plot(f_imf3_single(idx_imf3), rad2deg(phase_imf3_single(idx_imf3)), 'ro', 'MarkerSize', 10, 'linewidth', 2);
xlabel('Frequency (Hz)','FontSize',14);
ylabel('Phase (°)','FontSize',14);
title('Mode 3 相位谱对比','FontSize',16);
legend('Original Sig3', 'Reconstructed IMF3', 'Location', 'best');
xlim([60 120]);
grid on;
set(gca,'FontSize',12,'FontName','Times New Roman','linewidth',1.5);

%% Estimated IF
figure
set(gcf,'Position',[20 100 640 500]);
plot(t,IF1,'b-',t,iniIF(1,:),'k-.',t,eIF(1,:),'r--','linewidth',2) 
hold on
plot(t,IF2,'b-',t,iniIF(2,:),'k-.',t,eIF(2,:),'r--','linewidth',2)
hold on
plot(t,IF3,'b-',t,iniIF(3,:),'k-.',t,eIF(3,:),'r--','linewidth',2) 
xlabel('Time (s)','FontSize',24);
ylabel('Frequency (Hz)','FontSize',24);
set(gca,'FontSize',24,'FontName','Times New Roman','linewidth',2);
axis([0 3 0 500]);
set(gca,'looseInset',[0.02 0.02 0.02 0.02])

%% Reconstructed modes
figure
set(gcf,'Position',[20 100 640 500]);

axes('position',[0.13 0.80 0.84 0.17]);
plot(t,IMF(1,:),'b-','linewidth',1);
hold on
plot(t,Sig1-IMF(1,:),'k--','MarkerIndices',1:60:length(t),'linewidth',1);
axis([0 3 -2 2]);set(gca,'xtick',[0:1:3]);set(gca,'ytick',[-2 0 2]);
ylabel('m1','FontSize',24);
set(gca,'FontSize',24,'FontName','Times New Roman','linewidth',2);

axes('position',[0.13 0.49 0.84 0.17]);
plot(t,IMF(2,:),'b-','linewidth',1);
hold on
plot(t,Sig2-IMF(2,:),'k--','MarkerIndices',1:60:length(t),'linewidth',2);
axis([0 3 -2 2]);set(gca,'xtick',[0:1:3]);set(gca,'ytick',[-2 0 2]);
ylabel('m2','FontSize',24);
set(gca,'FontSize',24,'FontName','Times New Roman','linewidth',1);

axes('position',[0.13 0.18 0.84 0.17]);
plot(t,IMF(3,:),'b-','linewidth',1);
hold on
plot(t,Sig3-IMF(3,:),'k--','MarkerIndices',1:60:length(t),'linewidth',2);
axis([0 3 -2 2]);set(gca,'xtick',[0:1:3]);set(gca,'ytick',[-2 0 2]);
ylabel('m3','FontSize',24);
set(gca,'FontSize',24,'FontName','Times New Roman','linewidth',2);
xlabel('Time (s)','FontSize',24);

%% Adaptive time-frequency spectrum
band = [0 SampFreq/2];
[ASpec,fbin] = TFspec(eIF(1:3,:),eIA(1:3,:),band);
figure
imagesc(t,fbin,abs(ASpec)); 
set(gcf,'Position',[20 100 640 500]);	
axis([0 3 0 500]);
xlabel('Time (s)','FontSize',24);
ylabel('Frequency (Hz)','FontSize',24);
set(gca,'FontSize',24,'FontName','Times New Roman','linewidth',2);
set(gca,'YDir','normal');set(gca,'looseInset',[0.02 0.02 0.02 0.02]);
colormap('jet')

fprintf('\n========== 相位分析完成 ==========\n');