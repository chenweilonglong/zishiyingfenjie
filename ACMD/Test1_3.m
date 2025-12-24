%%%%%%%%% the signal with fast oscillating IF %%%%%%%%%%%%%%
% Chen S, Yang Y, Peng Z, et al, Detection of Rub-Impact Fault for Rotor-Stator Systems: A Novel Method Based on Adaptive Chirp Mode Decomposition, Journal of Sound and Vibration, 2018.
% instantaneous frequency initialization by finding peaks of Fourier spectrum
clc
clear
close all
SampFreq = 1000;
t = 0:1/SampFreq:1;
Sig1 = exp(-0.3*t).*cos(2*pi*(350*t + 1/2/pi*cos(2*pi*25*t)));% component 1
IF1 = 350 - 25*sin(50*pi*t); % instantaneous frequency (IF) 1
Sig2 = exp(-0.6*t).*cos(2*pi*(250*t + 1/2/pi*cos(2*pi*20*t))); % component 2
IF2 = 250 - 20*sin(40*pi*t); % IF 2
% Sig1 = exp(-0.35*t).*cos(2*pi*(400*t + 1/2/pi*cos(2*pi*40*t)));% component 1
% IF1 = 400 - 40*sin(2*40*pi*t); % instantaneous frequency (IF) 1
% Sig2 = exp(-0.5*t).*cos(2*pi*(100*t + 1/2/pi*cos(2*pi*15*t))); % component 2
% IF2 = 100 - 15*sin(2*15*pi*t); % IF 2
Sig = Sig1 + Sig2;

figure
set(gcf,'Position',[20 100 640 500]);	    
set(gcf,'Color','w'); 
plot(t,Sig,'linewidth',2);
xlabel('Time / Sec','FontSize',24,'FontName','Times New Roman');
ylabel('Amplitude / AU','FontSize',24,'FontName','Times New Roman');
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
resSpec = 2*abs(fft(residue1))/length(residue1); % FFT of the residual signal
resSpec = resSpec(1:round(end/2));
[~,findex2] = max(resSpec);
peakfre2 = Freqbin(findex2); % IF initialization by finding peak frequency of the Fourier spectrum of the residue signal
iniIF2 = peakfre2*ones(1,length(Sig)); % initial IF vector

[IFest2 IAest2 sest2] = ACMD(residue1,SampFreq,iniIF2,alpha0,beta,tol); % extract the component 2 and its IA and IF from the residue signal
%% 最终残差（用于验证分解效果）
final_residue = residue1 - sest2;
fprintf('最终残差能量: %.6f\n', sum(final_residue.^2));
%% estimated IF
figure
plot(t,[IF1;IF2],'k','linewidth',3) % true IFs
hold on
plot(t,[IFest1;IFest2],'r--','linewidth',3) % finally estimated IFs
set(gcf,'Position',[20 100 640 500]);	 
xlabel('Time / Sec','FontSize',24,'FontName','Times New Roman');
ylabel('Frequency / Hz','FontSize',24,'FontName','Times New Roman');
set(gca,'YDir','normal')
set(gca,'FontSize',24);
set(gca,'linewidth',2);
set(gca,'FontName','Times New Roman')
set(gcf,'Color','w');	
axis([0 1 100 500]);

%% Reconstructed modes
figure
set(gcf,'Position',[20 100 640 500]);	  
subplot(2,1,1)
set(gcf,'Color','w'); 
plot(t,Sig1,'k','linewidth',2)
hold on
plot(t,sest1,'b--','linewidth',2)	% estimated mode
ylabel('C1','FontSize',24,'FontName','Times New Roman');set(gca,'YDir','normal')
set(gca,'FontSize',24);
set(gca,'linewidth',2);
axis([0 1 -1 1])
subplot(2,1,2)    
set(gcf,'Color','w'); 
plot(t,Sig2,'k','linewidth',2)
hold on
plot(t,sest2,'b--','linewidth',2)	% estimated mode
ylabel('C2','FontSize',24,'FontName','Times New Roman');
xlabel('Time / Sec','FontSize',24,'FontName','Times New Roman')
set(gca,'YDir','normal')
set(gca,'FontSize',24);
set(gca,'linewidth',2);	
axis([0 1 -1 1])
%% adaptive time-frequency spectrum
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

SNR(Sig1,sest1)
SNR(Sig2,sest2)

%% 计算原始信号的相位
% 原始信号的相位 (根据信号定义)
Phase1_true = 2*pi*(350*t + 1/2/pi*cos(2*pi*25*t));
Phase2_true = 2*pi*(250*t + 1/2/pi*cos(2*pi*20*t));

% 从ACMD估计的IA和IF重构相位
Phase1_est = cumtrapz(t, IFest1 * 2*pi);
Phase2_est = cumtrapz(t, IFest2 * 2*pi);

% 绘制相位对比
figure
set(gcf,'Position',[20 100 640 500]);	
subplot(2,1,1)
plot(t, Phase1_true, 'k', 'linewidth', 2)
hold on
plot(t, Phase1_est, 'r--', 'linewidth', 2)
xlabel('Time / Sec','FontSize',20,'FontName','Times New Roman');
ylabel('Phase / rad','FontSize',20,'FontName','Times New Roman');
legend('True Phase 1', 'Estimated Phase 1')
set(gca,'FontSize',20)
set(gca,'linewidth',2);
set(gcf,'Color','w');

subplot(2,1,2)
plot(t, Phase2_true, 'k', 'linewidth', 2)
hold on
plot(t, Phase2_est, 'r--', 'linewidth', 2)
xlabel('Time / Sec','FontSize',20,'FontName','Times New Roman');
ylabel('Phase / rad','FontSize',20,'FontName','Times New Roman');
legend('True Phase 2', 'Estimated Phase 2')
set(gca,'FontSize',20)
set(gca,'linewidth',2);
set(gcf,'Color','w');

%% 相位分析 - 方法一：Hilbert变换提取相位
% 对原始信号分量和重构信号分量进行Hilbert变换提取相位
analytic_Sig1 = hilbert(Sig1);
phase_Sig1 = angle(analytic_Sig1);

analytic_sest1 = hilbert(sest1);
phase_sest1 = angle(analytic_sest1);

analytic_Sig2 = hilbert(Sig2);
phase_Sig2 = angle(analytic_Sig2);

analytic_sest2 = hilbert(sest2);
phase_sest2 = angle(analytic_sest2);

%% 绘制相位比较图
figure
set(gcf,'Position',[100 100 800 600]);	 
subplot(2,2,1)
plot(t, phase_Sig1, 'k', 'linewidth', 2)
hold on
plot(t, phase_sest1, 'r--', 'linewidth', 1.5)
title('分量1相位比较')
xlabel('时间/s')
ylabel('相位/rad')
legend('原始相位', 'ACMD重构相位')
grid on

subplot(2,2,2)
plot(t, phase_Sig2, 'k', 'linewidth', 2)
hold on
plot(t, phase_sest2, 'r--', 'linewidth', 1.5)
title('分量2相位比较')
xlabel('时间/s')
ylabel('相位/rad')
legend('原始相位', 'ACMD重构相位')
grid on

% 相位误差
subplot(2,2,3)
phase_error1 = unwrap(phase_sest1) - unwrap(phase_Sig1);
plot(t, phase_error1, 'b', 'linewidth', 1.5)
title('分量1相位误差')
xlabel('时间/s')
ylabel('相位误差/rad')
grid on

subplot(2,2,4)
phase_error2 = unwrap(phase_sest2) - unwrap(phase_Sig2);
plot(t, phase_error2, 'b', 'linewidth', 1.5)
title('分量2相位误差')
xlabel('时间/s')
ylabel('相位误差/rad')
grid on

fprintf('分量1相位误差 - RMSE: %.4f rad, 最大误差: %.4f rad\n', rms(phase_error1), max(abs(phase_error1)));
fprintf('分量2相位误差 - RMSE: %.4f rad, 最大误差: %.4f rad\n', rms(phase_error2), max(abs(phase_error2)));
%%%%% In practice, the above procedure can be executed iteratively until the energy of the residual signal is smaller than a threshold
% 相位分析 - 方法一：Hilbert变换提取相位
% 对原始信号分量和重构信号分量进行Hilbert变换提取相位
analytic_Sig1 = hilbert(Sig1);
phase_Sig1 = angle(analytic_Sig1);

analytic_sest1 = hilbert(sest1);
phase_sest1 = angle(analytic_sest1);

analytic_Sig2 = hilbert(Sig2);
phase_Sig2 = angle(analytic_Sig2);

analytic_sest2 = hilbert(sest2);
phase_sest2 = angle(analytic_sest2);

%% 绘制相位比较图
figure
set(gcf,'Position',[100 100 800 600]);	 
subplot(2,2,1)
plot(t, phase_Sig1, 'k', 'linewidth', 2)
hold on
plot(t, phase_sest1, 'r--', 'linewidth', 1.5)
title('分量1相位比较')
xlabel('时间/s')
ylabel('相位/rad')
legend('原始相位', 'ACMD重构相位')
grid on

subplot(2,2,2)
plot(t, phase_Sig2, 'k', 'linewidth', 2)
hold on
plot(t, phase_sest2, 'r--', 'linewidth', 1.5)
title('分量2相位比较')
xlabel('时间/s')
ylabel('相位/rad')
legend('原始相位', 'ACMD重构相位')
grid on

% 相位误差
subplot(2,2,3)
phase_error1 = unwrap(phase_sest1) - unwrap(phase_Sig1);
plot(t, phase_error1, 'b', 'linewidth', 1.5)
title('分量1相位误差')
xlabel('时间/s')
ylabel('相位误差/rad')
grid on

subplot(2,2,4)
phase_error2 = unwrap(phase_sest2) - unwrap(phase_Sig2);
plot(t, phase_error2, 'b', 'linewidth', 1.5)
title('分量2相位误差')
xlabel('时间/s')
ylabel('相位误差/rad')
grid on

fprintf('分量1相位误差 - RMSE: %.4f rad, 最大误差: %.4f rad\n', rms(phase_error1), max(abs(phase_error1)));
fprintf('分量2相位误差 - RMSE: %.4f rad, 最大误差: %.4f rad\n', rms(phase_error2), max(abs(phase_error2)));

%% ============ 新增部分：IF和相位对比输出 ============

%% IF对比输出
fprintf('\n=== 瞬时频率对比 (Hz) ===\n');
fprintf('时间(s)   真实IF1   估计IF1   真实IF2   估计IF2\n');

% 选择关键时间点
time_points = [0, 0.25, 0.5, 0.75, 1.0];
time_indices = round(time_points * SampFreq) + 1;

for t_idx = 1:length(time_points)
    idx = time_indices(t_idx);
    fprintf('%.2f      %6.1f     %6.1f     %6.1f     %6.1f\n', ...
            time_points(t_idx), IF1(idx), IFest1(idx), IF2(idx), IFest2(idx));
end

% IF误差统计
IF_error1 = IFest1 - IF1;
IF_error2 = IFest2 - IF2;

fprintf('\nIF估计误差统计:\n');
fprintf('分量   RMSE(Hz)   最大误差(Hz)\n');
fprintf('1        %6.2f        %6.2f\n', rms(IF_error1), max(abs(IF_error1)));
fprintf('2        %6.2f        %6.2f\n', rms(IF_error2), max(abs(IF_error2)));

%% 相位对比输出
fprintf('\n=== 相位对比 (rad) ===\n');
fprintf('时间(s)   真实相位1   估计相位1   真实相位2   估计相位2\n');

for t_idx = 1:length(time_points)
    idx = time_indices(t_idx);
    fprintf('%.2f      %8.2f    %8.2f    %8.2f    %8.2f\n', ...
            time_points(t_idx), Phase1_true(idx), Phase1_est(idx), ...
            Phase2_true(idx), Phase2_est(idx));
end

% 基于IF积分的相位误差统计
phase_error1_if = Phase1_est - Phase1_true;
phase_error2_if = Phase2_est - Phase2_true;

% 处理相位跳变
phase_error1_if_wrapped = mod(phase_error1_if + pi, 2*pi) - pi;
phase_error2_if_wrapped = mod(phase_error2_if + pi, 2*pi) - pi;

fprintf('\n相位估计误差统计 (基于IF积分):\n');
fprintf('分量   RMSE(rad)   最大误差(rad)\n');
fprintf('1        %6.4f        %6.4f\n', rms(phase_error1_if_wrapped), max(abs(phase_error1_if_wrapped)));
fprintf('2        %6.4f        %6.4f\n', rms(phase_error2_if_wrapped), max(abs(phase_error2_if_wrapped)));

fprintf('\n相位估计误差统计 (基于Hilbert变换):\n');
fprintf('分量   RMSE(rad)   最大误差(rad)\n');
fprintf('1        %6.4f        %6.4f\n', rms(phase_error1), max(abs(phase_error1)));
fprintf('2        %6.4f        %6.4f\n', rms(phase_error2), max(abs(phase_error2)));







