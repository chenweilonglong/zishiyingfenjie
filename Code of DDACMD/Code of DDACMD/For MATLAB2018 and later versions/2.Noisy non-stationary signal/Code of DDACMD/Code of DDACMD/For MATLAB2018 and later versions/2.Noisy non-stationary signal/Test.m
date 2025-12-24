%%%%%%%%% Noisy non-stationary signal %%%%%%%%%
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
noise = addnoise(length(Sig),0,0.5);
Sign = Sig+noise; 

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
%% DDACMD
tic
[iniIF,eIF,eIA,IMF] = DDACMD(Sign,SampFreq);
toc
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