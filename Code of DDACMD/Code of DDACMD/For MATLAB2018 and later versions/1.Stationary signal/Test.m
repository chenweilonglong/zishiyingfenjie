%%%%%%%%% Stationary signal %%%%%%%%%
clc;
clear;
close all;
SampFreq = 300;
t = 0:1/SampFreq:1-1/SampFreq;
Sig1 = 4*t.^2; % mode 1
Sig2 = 0.5*cos(40*pi*t); % mode 2
IF2 = linspace(20,20,length(t)); % instantaneous frequency (IF) 2
Sig3 = 0.5*cos(50*pi*t); % mode 3
IF3 = linspace(25,25,length(t)); % IF 3
Sig4 = 0.5*cos(60*pi*t); % mode 4
IF4 = linspace(30,30,length(t)); % IF 4

Sig = Sig1 + Sig2 + Sig3 + Sig4;
noise = addnoise(length(Sig),0,0.3);
Sign = Sig+noise; 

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
%% DDACMD
tic
[iniIF,eIF,eIA,IMF] = DDACMD(Sign,SampFreq);
toc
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
