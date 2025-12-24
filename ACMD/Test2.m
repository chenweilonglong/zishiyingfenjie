%%%%%%%%% instantaneous frequency initialization by detecting time-frequency ridge from STFT %%%%%%%%%%%%%%

clc
clear
close all
SampFreq = 500;
t = 0:1/SampFreq:6;
Sig1 = exp(-0.03*t).*cos(2*pi*(1.3+25*t + 4*t.^2 - 0.8*t.^3 + 0.07*t.^4));
IF1 = 25 + 8*t - 2.4*t.^2 + 0.28*t.^3;
Sig2 = 0.9*exp(-0.06*t).*cos(2*pi*(2.6+40*t + 8*t.^2 -1.6*t.^3 + 0.14*t.^4));
IF2 = 40 + 16*t - 4.8*t.^2 + 0.56*t.^3;
Sig3 = 0.8*exp(-0.09*t).*cos(2*pi*(3.9+60*t + 12*t.^2 -2.4*t.^3 + 0.21*t.^4));
IF3 = 60 + 24*t - 7.2*t.^2 + 0.84*t.^3;


Sig = Sig1 + Sig2 + Sig3;

STD = 0.5;
noise = addnoise(length(Sig),0,STD);

Sign = Sig + noise;

figure
set(gcf,'Position',[20 100 320 250]);	    
set(gcf,'Color','w'); 
plot(t,Sign,'linewidth',1);
xlabel('Time / Sec','FontSize',12,'FontName','Times New Roman');
ylabel('Amplitude','FontSize',12,'FontName','Times New Roman');
set(gca,'FontSize',12)
set(gca,'linewidth',1);
axis([0 6 -4 4])

%% STFT
Ratio = 0;
figure
[tfSpec1,f] = STFT(Sign',SampFreq,1024,256);%128
imagesc(t,f,abs(tfSpec1)); 
axis([0 6 0 150]);
set(gcf,'Position',[20 100 320 250]);	 
xlabel('Time / Sec','FontSize',12,'FontName','Times New Roman');
ylabel('Frequency / Hz','FontSize',12,'FontName','Times New Roman');
set(gca,'YDir','normal')
set(gca,'FontSize',12);
set(gcf,'Color','w');	
%% parameter setting
alpha0 = 1e-6; % or 1e-3  %or alpha = 2e-4; % if this parameter is larger, it will help the algorithm to find correct modes even the initial IFs are too rough. But it will introduce more noise and also may increase the interference between the signal modes
beta = 1e-9; % 0.5e-4  this parameter can be smaller which will be helpful for the convergence, but it may cannot properly track fast varying IFs
delta = 20; % control parameter for ridge detection
tol = 1e-8;%
%% Component 1 extraction
index1 = findridges(tfSpec1,delta); % Time-frequency ridge detection
iniIF1 = curvesmooth(f(index1),beta); % the initial guess for the IFs by ridge detection; the initial IFs should be smooth and thus we smooth the detected ridges
[IFest1 IAest1 sest1] = ACMD(Sign,SampFreq,iniIF1,alpha0,beta,tol); % extract the signal component and its IA and IF
%% Component 2 extraction
residue1 = Sign - sest1; % obtain the residual signal by removing the extracted component from the raw signal
[tfSpec2,f] = STFT(residue1',SampFreq,1024,256); % STFT of the residual signal
index2 = findridges(tfSpec2,delta); % IF initialization by finding ridge curve of the STFT of the residue signal
iniIF2 = curvesmooth(f(index2),beta); % smooth the ridge curve

[IFest2 IAest2 sest2] = ACMD(residue1,SampFreq,iniIF2,alpha0,beta,tol); % extract the component 2 and its IA and IF from the residue signal
%% Component 3 extraction
residue2 = residue1 - sest2; % obtain the residual signal by removing the extracted component 
[tfSpec3,f] = STFT(residue2',SampFreq,1024,256); % STFT of the residual signal
index3 = findridges(tfSpec3,delta); % IF initialization by finding ridge curve of the STFT of the residue signal
iniIF3 = curvesmooth(f(index3),beta); % smooth the ridge curve

[IFest3 IAest3 sest3] = ACMD(residue2,SampFreq,iniIF3,alpha0,beta,tol); % extract the component 2 and its IA and IF from the residue signal
%% initial IF
figure
plot(t,[IF1;IF2;IF3],'k','linewidth',3) % true IFs
hold on
plot(t,[iniIF1;iniIF2;iniIF3],'r--','linewidth',3) % initial IFs
set(gcf,'Position',[20 100 640 500]);	 
xlabel('Time / Sec','FontSize',24,'FontName','Times New Roman');
ylabel('Frequency / Hz','FontSize',24,'FontName','Times New Roman');
set(gca,'YDir','normal')
set(gca,'FontSize',24);
set(gca,'linewidth',2);
set(gca,'FontName','Times New Roman')
set(gcf,'Color','w');	
axis([0 6 0 150]);
%% estimated IF
figure
plot(t,[IF1;IF2;IF3],'k','linewidth',3) % true IFs
hold on
plot(t,[IFest1;IFest2;IFest3],'r--','linewidth',3) % finally estimated IFs
set(gcf,'Position',[20 100 640 500]);	 
xlabel('Time / Sec','FontSize',24,'FontName','Times New Roman');
ylabel('Frequency / Hz','FontSize',24,'FontName','Times New Roman');
set(gca,'YDir','normal')
set(gca,'FontSize',24);
set(gca,'linewidth',2);
set(gca,'FontName','Times New Roman')
set(gcf,'Color','w');	
axis([0 6 0 150]);

%% Reconstructed modes
figure
set(gcf,'Position',[20 100 640 500]);	  
subplot(3,1,1)
set(gcf,'Color','w'); 
plot(t,Sig1,'k','linewidth',2) % true signal mode
hold on
plot(t,sest1,'b--','linewidth',2)	% estimated mode
ylabel('C1','FontSize',24,'FontName','Times New Roman');set(gca,'YDir','normal')
set(gca,'FontSize',24);
set(gca,'linewidth',2);
axis([0 1 -1 1])
subplot(3,1,2)    
set(gcf,'Color','w'); 
plot(t,Sig2,'k','linewidth',2)
hold on
plot(t,sest2,'b--','linewidth',2)	% estimated mode
ylabel('C2','FontSize',24,'FontName','Times New Roman');
set(gca,'YDir','normal')
set(gca,'FontSize',24);
set(gca,'linewidth',2);	
axis([0 1 -1 1])
subplot(3,1,3)    
set(gcf,'Color','w'); 
plot(t,Sig3,'k','linewidth',2)
hold on
plot(t,sest3,'b--','linewidth',2)	% estimated mode
ylabel('C3','FontSize',24,'FontName','Times New Roman');
xlabel('Time / Sec','FontSize',24,'FontName','Times New Roman')
set(gca,'YDir','normal')
set(gca,'FontSize',24);
set(gca,'linewidth',2);	
axis([0 1 -1 1])
%% adaptive time-frequency spectrum
band = [0 SampFreq/2];
IFmulti = [IFest1;IFest2;IFest3];
IAmulti = [IAest1;IAest2;IAest3];
[ASpec fbin] = TFspec(IFmulti,IAmulti,band);
figure
imagesc(t,fbin,abs(ASpec)); 
axis([0 6 0 150]);
set(gcf,'Position',[20 100 640 500]);	 
xlabel('Time / Sec','FontSize',24,'FontName','Times New Roman');
ylabel('Frequency / Hz','FontSize',24,'FontName','Times New Roman');
set(gca,'YDir','normal')
set(gca,'FontSize',24);
set(gcf,'Color','w');	
colorbar('YTickLabel',{' '})

%% SNR of the reconstructed signal mode 
SNR1 = SNR(Sig1,sest1) %
SNR2 = SNR(Sig2,sest2)
SNR3 = SNR(Sig3,sest3)
%% Relative errors of the initial IFs
iniRE1 =  norm(iniIF1-IF1)/norm(IF1)
iniRE2 =  norm(iniIF2-IF2)/norm(IF2)
iniRE3 =  norm(iniIF3-IF3)/norm(IF3)
%% Relative errors of the finally estimated IFs
RE1 =  norm(IFest1-IF1)/norm(IF1)   % one can find that the accuracy of the finally estimated IFs is significantly improved compared with the initial IFs (by ridge detection) whose accuracy is limited by the resolution of the TFR.
RE2 =  norm(IFest2-IF2)/norm(IF2)
RE3 =  norm(IFest3-IF3)/norm(IF3)

%%%%% In practice, the above procedure can be executed iteratively until the energy of the residual signal is smaller than a threshold
% 图 1：含噪混合信号的时域波形
% 图 2：混合信号的 STFT 时频图
% 图 3：初始瞬时频率（IF）对比图
% 图 4：最终估计的瞬时频率（IF）对比图
% 图 5：重构模态的时域波形对比
% 图 6：自适应时频谱（Adaptive Time-Frequency Spectrum）
figure
set(gcf,'Position',[20 50 640 600]); % 调整窗口大小以容纳频谱图
set(gcf,'Color','w');
L = length(t); % 信号长度
f = SampFreq*(0:(L/2))/L; % 频率向量

% --- Component 1 Spectrum ---
subplot(3,1,1)
% 计算真实信号频谱
Y_true1 = fft(Sig1);
P2_true1 = abs(Y_true1/L);
P1_true1 = P2_true1(1:L/2+1);
P1_true1(2:end-1) = 2*P1_true1(2:end-1);

% 计算估计信号频谱
Y_est1 = fft(sest1);
P2_est1 = abs(Y_est1/L);
P1_est1 = P2_est1(1:L/2+1);
P1_est1(2:end-1) = 2*P1_est1(2:end-1);

plot(f,P1_true1,'k','linewidth',2) % 真实频谱
hold on
plot(f,P1_est1,'b--','linewidth',2) % 估计频谱
ylabel('Amp (C1)','FontSize',24,'FontName','Times New Roman');
set(gca,'FontSize',24,'FontName','Times New Roman','linewidth',2);
xlim([0 150]); % 根据您的信号频率范围(约20-80Hz)设置显示范围
grid on;
title('Reconstructed Modes Spectrum', 'FontSize', 24, 'FontName', 'Times New Roman');

% --- Component 2 Spectrum ---
subplot(3,1,2)
% 真实
Y_true2 = fft(Sig2);
P2_true2 = abs(Y_true2/L);
P1_true2 = P2_true2(1:L/2+1);
P1_true2(2:end-1) = 2*P1_true2(2:end-1);
% 估计
Y_est2 = fft(sest2);
P2_est2 = abs(Y_est2/L);
P1_est2 = P2_est2(1:L/2+1);
P1_est2(2:end-1) = 2*P1_est2(2:end-1);

plot(f,P1_true2,'k','linewidth',2)
hold on
plot(f,P1_est2,'b--','linewidth',2)
ylabel('Amp (C2)','FontSize',24,'FontName','Times New Roman');
set(gca,'FontSize',24,'FontName','Times New Roman','linewidth',2);
xlim([0 150]);
grid on;

% --- Component 3 Spectrum ---
subplot(3,1,3)
% 真实
Y_true3 = fft(Sig3);
P2_true3 = abs(Y_true3/L);
P1_true3 = P2_true3(1:L/2+1);
P1_true3(2:end-1) = 2*P1_true3(2:end-1);
% 估计
Y_est3 = fft(sest3);
P2_est3 = abs(Y_est3/L);
P1_est3 = P2_est3(1:L/2+1);
P1_est3(2:end-1) = 2*P1_est3(2:end-1);

plot(f,P1_true3,'k','linewidth',2)
hold on
plot(f,P1_est3,'b--','linewidth',2)
ylabel('Amp (C3)','FontSize',24,'FontName','Times New Roman');
xlabel('Frequency / Hz','FontSize',24,'FontName','Times New Roman');
set(gca,'FontSize',24,'FontName','Times New Roman','linewidth',2);
xlim([0 150]);
grid on;

%% Spectrum of Each Mode (Frequency Domain Analysis)
figure
set(gcf,'Position',[20 50 640 600]); % 设置画布大小，与时域图保持一致
set(gcf,'Color','w');

L = length(t);             % 信号长度
f = SampFreq*(0:(L/2))/L;  % 构造频率轴向量

% ==================== Mode 1 Spectrum ====================
subplot(3,1,1)
% 1. 计算真实分量 C1 的频谱
Y1_true = fft(Sig1);
P2_1 = abs(Y1_true/L);
P1_1 = P2_1(1:L/2+1);
P1_1(2:end-1) = 2*P1_1(2:end-1);

% 2. 计算重构分量 C1 的频谱
Y1_est = fft(sest1);
P2_1e = abs(Y1_est/L);
P1_1e = P2_1e(1:L/2+1);
P1_1e(2:end-1) = 2*P1_1e(2:end-1);

% 3. 绘图
plot(f, P1_1, 'k', 'linewidth', 2);       % 真实值用黑色实线
hold on
plot(f, P1_1e, 'b--', 'linewidth', 2);    % 估计值用蓝色虚线
ylabel('Amp (C1)', 'FontSize', 24, 'FontName', 'Times New Roman');
set(gca, 'FontSize', 24, 'FontName', 'Times New Roman', 'linewidth', 2);
xlim([0 150]); % 限制显示范围 (根据您的信号频率约在20-80Hz之间设定)
grid on;
title('Spectrum of Each Mode', 'FontSize', 24, 'FontName', 'Times New Roman');

% ==================== Mode 2 Spectrum ====================
subplot(3,1,2)
% 1. 真实 C2
Y2_true = fft(Sig2);
P2_2 = abs(Y2_true/L);
P1_2 = P2_2(1:L/2+1);
P1_2(2:end-1) = 2*P1_2(2:end-1);

% 2. 重构 C2
Y2_est = fft(sest2);
P2_2e = abs(Y2_est/L);
P1_2e = P2_2e(1:L/2+1);
P1_2e(2:end-1) = 2*P1_2e(2:end-1);

% 3. 绘图
plot(f, P1_2, 'k', 'linewidth', 2);
hold on
plot(f, P1_2e, 'b--', 'linewidth', 2);
ylabel('Amp (C2)', 'FontSize', 24, 'FontName', 'Times New Roman');
set(gca, 'FontSize', 24, 'FontName', 'Times New Roman', 'linewidth', 2);
xlim([0 150]);
grid on;

% ==================== Mode 3 Spectrum ====================
subplot(3,1,3)
% 1. 真实 C3
Y3_true = fft(Sig3);
P2_3 = abs(Y3_true/L);
P1_3 = P2_3(1:L/2+1);
P1_3(2:end-1) = 2*P1_3(2:end-1);

% 2. 重构 C3
Y3_est = fft(sest3);
P2_3e = abs(Y3_est/L);
P1_3e = P2_3e(1:L/2+1);
P1_3e(2:end-1) = 2*P1_3e(2:end-1);

% 3. 绘图
plot(f, P1_3, 'k', 'linewidth', 2);
hold on
plot(f, P1_3e, 'b--', 'linewidth', 2);
ylabel('Amp (C3)', 'FontSize', 24, 'FontName', 'Times New Roman');
xlabel('Frequency / Hz', 'FontSize', 24, 'FontName', 'Times New Roman');
set(gca, 'FontSize', 24, 'FontName', 'Times New Roman', 'linewidth', 2);
xlim([0 150]);
grid on;