%%%%%%%%% Signal with Close modes - Phase Analysis %%%%%%%%%
clc;
clear;
close all;
SampFreq = 800;
t = 0:1/SampFreq:2-1/SampFreq;
a1 =exp(-0.1*t); % Instantaneous amplitude (IA) 1
Sig1 = a1.*cos(2*pi*(-60*t.^3+180*t.^2+100*t)); % mode 1
IF1 = -180*t.^2+360*t+100;% instantaneous frequency (IF) 1
a2 =exp(-0.2*t);% IA 2
Sig2 = a2.*cos(2*pi*(-60*t.^3+180*t.^2+90*t)); % mode 2
IF2 = -180*t.^2+360*t+90;% IF 2
a3 =exp(-0.3*t);% IA 3  
Sig3 = a3.*cos(2*pi*(-60*t.^3+180*t.^2+80*t)); % mode 3
IF3 = -180*t.^2+360*t+80;% IF 3
Sig = Sig1 + Sig2 + Sig3;
% noise = addnoise(length(Sig),0,0);
% Sign = Sig+noise; 
Sign = Sig;

figure
set(gcf,'Position',[20 100 640 500]);
plot(t,Sign,'b-','linewidth',1);
axis([0 2 -4 4]);
set(gca,'xtick',[0:1:2]);set(gca,'ytick',[-4:2:4]);
xlabel('Time (s)','FontSize',24);
ylabel('Amplitude','FontSize',24);
set(gca,'FontSize',24,'FontName','Times New Roman','linewidth',2);
set(gca,'looseInset',[0.02 0.02 0.02 0.02])

%% Time-frequency distribution (TFD) by STFT
figure
[Spec,f] = STFT(Sign',SampFreq,512,218);
imagesc(t,f,abs(Spec));  
set(gcf,'Position',[20 100 640 500]);	
axis([0 2 0 400]);
xlabel('Time (s)','FontSize',24);
ylabel('Frequency (Hz)','FontSize',24);
set(gca,'YDir','normal');set(gca,'looseInset',[0.02 0.02 0.02 0.02])
set(gca,'FontSize',24,'FontName','Times New Roman','linewidth',2);
colormap('jet')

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

% 计算各模式的平均频率
% IF1 = -180*t^2+360*t+100, 平均值约在t=1时: -180+360+100=280Hz
% IF2 = -180*t^2+360*t+90,  平均值约在t=1时: -180+360+90=270Hz
% IF3 = -180*t^2+360*t+80,  平均值约在t=1时: -180+360+80=260Hz

% 寻找频谱峰值
[~, idx1_peak] = max(abs(X1_single(f1_single>250 & f1_single<310)));
idx1_peak = idx1_peak + find(f1_single>250, 1) - 1;

[~, idx2_peak] = max(abs(X2_single(f2_single>240 & f2_single<300)));
idx2_peak = idx2_peak + find(f2_single>240, 1) - 1;

[~, idx3_peak] = max(abs(X3_single(f3_single>230 & f3_single<290)));
idx3_peak = idx3_peak + find(f3_single>230, 1) - 1;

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

phase_diff1 = phase_imf1_single(idx_imf1) - phase1_single(idx1_peak);
phase_diff2 = phase_imf2_single(idx_imf2) - phase2_single(idx2_peak);
phase_diff3 = phase_imf3_single(idx_imf3) - phase3_single(idx3_peak);

fprintf('  Mode1: Δ相位 = %.4f 弧度 (%.2f°)\n', ...
        phase_diff1, rad2deg(phase_diff1));
fprintf('  Mode2: Δ相位 = %.4f 弧度 (%.2f°)\n', ...
        phase_diff2, rad2deg(phase_diff2));
fprintf('  Mode3: Δ相位 = %.4f 弧度 (%.2f°)\n', ...
        phase_diff3, rad2deg(phase_diff3));

% 计算相位差异的统计量
phase_diffs = [abs(phase_diff1), abs(phase_diff2), abs(phase_diff3)];
fprintf('\n相位差异统计:\n');
fprintf('  平均相位差异: %.4f 弧度 (%.2f°)\n', ...
        mean(phase_diffs), rad2deg(mean(phase_diffs)));
fprintf('  最大相位差异: %.4f 弧度 (%.2f°)\n', ...
        max(phase_diffs), rad2deg(max(phase_diffs)));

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
title(sprintf('Mode 1 相位谱 (峰值@%.1fHz)', f1_single(idx1_peak)),'FontSize',16);
legend('Original Sig1', 'Reconstructed IMF1', 'Location', 'best');
xlim([250 310]);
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
title(sprintf('Mode 2 相位谱 (峰值@%.1fHz)', f2_single(idx2_peak)),'FontSize',16);
legend('Original Sig2', 'Reconstructed IMF2', 'Location', 'best');
xlim([240 300]);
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
title(sprintf('Mode 3 相位谱 (峰值@%.1fHz)', f3_single(idx3_peak)),'FontSize',16);
legend('Original Sig3', 'Reconstructed IMF3', 'Location', 'best');
xlim([230 290]);
grid on;
set(gca,'FontSize',12,'FontName','Times New Roman','linewidth',1.5);

%% ========== 相位差异条形图 ==========
figure
set(gcf,'Position',[20 100 600 400]);
bar_data = rad2deg([abs(phase_diff1), abs(phase_diff2), abs(phase_diff3)]);
bar(bar_data, 'FaceColor', [0.2 0.6 0.8], 'EdgeColor', 'k', 'LineWidth', 1.5);
xlabel('Mode','FontSize',16);
ylabel('相位差异 (°)','FontSize',16);
title('DDACMD处理前后的相位差异','FontSize',18);
set(gca,'XTickLabel',{'Mode 1', 'Mode 2', 'Mode 3'});
grid on;
set(gca,'FontSize',14,'FontName','Times New Roman','linewidth',1.5);
% 在每个柱子上标注数值
for i = 1:3
    text(i, bar_data(i) + max(bar_data)*0.02, sprintf('%.2f°', bar_data(i)), ...
        'HorizontalAlignment', 'center', 'FontSize', 12, 'FontWeight', 'bold');
end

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
axis([0 2 0 400]);
set(gca,'looseInset',[0.02 0.02 0.02 0.02])

%% Reconstructed modes
figure
set(gcf,'Position',[20 100 640 500]);

axes('position',[0.13 0.80 0.84 0.17]);
plot(t,IMF(1,:),'b-','linewidth',1);
hold on
plot(t,Sig1-IMF(1,:),'k--','MarkerIndices',1:60:length(t),'linewidth',1);
axis([0 2 -1.5 1.5]);set(gca,'xtick',[0:0.5:2]);set(gca,'ytick',[-1 0 1]);
ylabel('m1','FontSize',24);
set(gca,'FontSize',24,'FontName','Times New Roman','linewidth',2);

axes('position',[0.13 0.49 0.84 0.17]);
plot(t,IMF(2,:),'b-','linewidth',1);
hold on
plot(t,Sig2-IMF(2,:),'k--','MarkerIndices',1:60:length(t),'linewidth',1);
axis([0 2 -1.5 1.5]);set(gca,'xtick',[0:0.5:2]);set(gca,'ytick',[-1 0 1]);
ylabel('m2','FontSize',24);
set(gca,'FontSize',24,'FontName','Times New Roman','linewidth',2);

axes('position',[0.13 0.18 0.84 0.17]);
plot(t,IMF(3,:),'b-','linewidth',1);
hold on
plot(t,Sig3-IMF(3,:),'k--','MarkerIndices',1:60:length(t),'linewidth',1);
axis([0 2 -1.5 1.5]);set(gca,'xtick',[0:0.5:2]);set(gca,'ytick',[-1 0 1]);
ylabel('m3','FontSize',24);
set(gca,'FontSize',24,'FontName','Times New Roman','linewidth',2);
xlabel('Time (s)','FontSize',24);

%% Adaptive time-frequency spectrum
band = [0 SampFreq/2];
[ASpec,fbin] = TFspec(eIF(1:3,:),eIA(1:3,:),band);
figure
imagesc(t,fbin,abs(ASpec)); 
set(gcf,'Position',[20 100 640 500]);	
axis([0 2 0 400]);
xlabel('Time (s)','FontSize',24);
ylabel('Frequency (Hz)','FontSize',24);
set(gca,'YDir','normal');set(gca,'looseInset',[0.02 0.02 0.02 0.02])
set(gca,'FontSize',24,'FontName','Times New Roman','linewidth',2);
colormap('jet')

fprintf('\n========== 相位分析完成 ==========\n');