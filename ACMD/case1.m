%停止条件:
%ac=min(min(corrcoef(Sig11, datre))): 计算重构信号 (datre，即所有已提取模态之和) 与原始信号 (Sig11) 之间的相关系数。
%if ac>=0.7 break: 如果相关系数超过0.7，意味着已提取的模态已经可以解释原始信号的大部分能量了，就提前停止分解。
clc
clear
close all


[data, fs]= audioread('D:\Desktop\DATA\DeepShip-main\Tug\49.wav');
data=data(:,1);
L=length(data);
t=(1:L)/fs;
figure
plot(t,data);
disp('****************************************************')
data_st=fs*input('请输入预分析数据起始点(单位为秒)   ');%分析数据起始点
disp('****************************************************')
data_len= fs*input('请输入预分析数据长度(单位为秒)   ') ;%分析数据长度,以采频为单位
disp('****************************************************')
dat=data(data_st+1:data_st+data_len);%截取预分析的数据段
dat=dat-mean(dat);
dat1=resample(dat,5000,fs);
L=length(dat1);
t=(1:L)/5000;
fs=5000;

% 
dat1 = awgn(dat1,-5,'measured');

figure
plot(t,dat1);
xlabel('Time/s','FontSize',12,'FontName','Times New Roman');
ylabel('Amplitude','FontSize',12,'FontName','Times New Roman');
set(gca,'FontSize',12)
set(gca,'linewidth',1);
% 
f=linspace(0,1,L/2)*fs/2;
fft_data=abs(fft(dat1))/L*2;
figure
plot(f,fft_data(1:L/2));
xlabel('Freq/Hz','FontSize',12,'FontName','Times New Roman');
ylabel('Amplitude','FontSize',12,'FontName','Times New Roman');
set(gca,'FontSize',12)
set(gca,'linewidth',1);xlim([0,1000]);

daten=abs(hilbert(dat1));
daten=daten-mean(daten);
daten=abs(fft(daten))/L*2;
figure
plot(f,daten(1:L/2));
ylabel('Amplitude','FontSize',12,'FontName','Times New Roman');xlabel('Freq/Hz','FontSize',12,'FontName','Times New Roman');xlim([0,100]);


PatchHW=100;  % patch half-width; ~ size of smallest feature, in samples
P = 1000;    % neighborhood search width; wider=more computation but more
             % channces to find a similar patch

% set bandwidth for NLM - here set by an "eyeball estimate" 
lambda = 0.008;

% now denoise 
[Sig,debugEcg]= NLM_1dDarbon(dat1,lambda,P,PatchHW);

Sig=Sig(102:24900);
L=length(Sig);
t=(1:L)/5000;
f=linspace(0,1,L/2)*fs/2;

figure
plot(t,Sig);
xlabel('Time/s','FontSize',12,'FontName','Times New Roman');
ylabel('Amplitude','FontSize',12,'FontName','Times New Roman');
set(gca,'FontSize',12)
set(gca,'linewidth',1);

fft_data=abs(fft(Sig))/L*2;
figure
plot(f,fft_data(1:L/2));
xlabel('Freq/Hz','FontSize',12,'FontName','Times New Roman');
ylabel('Amplitude','FontSize',12,'FontName','Times New Roman');
set(gca,'FontSize',12)
set(gca,'linewidth',1);xlim([0,1000]);

k=15;
subbands=zeros(24799,k);
datre=zeros(24799,1);

alpha0 = 1e-6; % or 1e-3  %or alpha = 2e-4; % if this parameter is larger, it will help the algorithm to find correct modes even the initial IFs are too rough. But it will introduce more noise and also may increase the interference between the signal modes
beta = 1e-9; % 0.5e-4  this parameter can be smaller which will be helpful for the convergence, but it may cannot properly track fast varying IFs
delta = 20; % control parameter for ridge detection
tol = 1e-8;%

Sig11=Sig;
for i=1:k
    Ratio = 0;
    [TFSpec,f] = STFT(Sig,fs,3120,256);%128
    index1 = findridges(TFSpec,delta); % Time-frequency ridge detection
    iniIF1 = curvesmooth(f(index1),beta); % the initial guess for the IFs by ridge detection; the initial IFs should be smooth and thus we smooth the detected ridges
    [IFest1 IAest1 sest1] = ACMD(Sig,fs,iniIF1,alpha0,beta,tol);
    sest1=sest1';
    subbands(:,i)=sest1;
    Sig=Sig-sest1;
    datre=datre+sest1;
    ac=min(min(corrcoef(Sig11, datre)));
    if ac>=0.7
        break
    else
    end
end


% 
figure
for i=1:8
f=linspace(0,1,L/2)*fs/2;
fft_data=abs(fft(subbands(:,i)))/L*2;
plot(f,fft_data(1:L/2));
hold on;
end
hold off;
xlabel('Freq/Hz','FontSize',12,'FontName','Times New Roman');
ylabel('Amplitude','FontSize',12,'FontName','Times New Roman');
set(gca,'FontSize',12)
xlim([0,600]);

figure
for i=1:9
    fft_data=abs(fft(subbands(:,i)))/L*2;
    subplot(9,1,i);
    plot(f,fft_data(1:L/2));
    set(gca,'FontSize',10)
end
xlabel('Freq/Hz','FontSize',12,'FontName','Times New Roman');
ylabel('Amplitude','FontSize',12,'FontName','Times New Roman');

figure
for i=1:10
    uh(i,:)=hilbert(subbands(:,i));
    uh(i,:)=abs(uh(i,:));
    uh(i,:)=uh(i,:)-mean(uh(i,:));
    uu(i,:)=uh(i,:);
    uh(i,:)=abs(fft(uh(i,:)))/L*2;
    a=uh(i,:);
    a=a(1:L/2);
        subplot(10,1,i)
           plot(f,a);
          xlabel('Freq/Hz','FontSize',12,'FontName','Times New Roman');
ylabel('Amplitude','FontSize',12,'FontName','Times New Roman');
xlim([0,200]);
end

Nstd=0.2;NE=100;
allmode=eemd(Sig,Nstd,NE);
allmode=allmode';
f=linspace(0,1,L/2)*fs/2;
uh=zeros(6,L);
figure

for i=1:6
a=abs(fft(allmode(i,:)))/L*2;
    a=a(1:L/2);
        subplot(6,1,i)
           plot(f,a);
          xlabel('Freq/Hz','FontSize',12,'FontName','Times New Roman');
ylabel('Amplitude','FontSize',12,'FontName','Times New Roman');
end

figure
for i=1:6
    uh(i,:)=hilbert(allmode(i,:));
    uh(i,:)=abs(uh(i,:));
    uh(i,:)=uh(i,:)-mean(uh(i,:));
    uu(i,:)=uh(i,:);
    uh(i,:)=abs(fft(uh(i,:)))/L*2;
    a=uh(i,:);
    a=a(1:L/2);
        subplot(6,1,i)
           plot(f,a);
          xlabel('Freq/Hz','FontSize',12,'FontName','Times New Roman');
ylabel('Amplitude','FontSize',12,'FontName','Times New Roman');
xlim([0,200]);
end

c = Fast_Kurtogram2(dat1,4,5000,1,1);
xlim([0,100]);
