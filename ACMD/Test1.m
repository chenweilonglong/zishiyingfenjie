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


