close all
clear all
clc

fs=4000;%%采样频率
N=4000;%%数据点数
t=0:1/fs:(N-1)/fs;%从 t = 0 开始，以 1/fs 的时间间隔，直到 (N-1)/fs
f=(0:N/2-1)*fs/N;
M=100;%M为设置的周期宽带
for i=1:N 
    jj=fix(i/M);
    if i<M
        t1(i)=t(i-jj*M);%对应时间周期变化
    else
        t1(i)=t(i-jj*M+1);%对应时间周期变化     
    end
end
    
Wn1=800;%设置固有频率

j1=0.035;%设置阻尼系数
sig=exp(-j1*2*pi*Wn1*t1).*sin(sqrt(1-j1^2)*2*pi*Wn1*t1);%模拟震荡衰减信号


fs=4000;%%采样频率
N=4000;%%数据点数
t=0:1/fs:(N-1)/fs;
f=(0:N/2-1)*fs/N;
M=160;%M为设置的周期宽带
for i=1:N 
    jj=fix(i/M);
    if i<M
        t1(i)=t(i-jj*M);%对应时间周期变化
    else
        t1(i)=t(i-jj*M+1);%对应时间周期变化     
    end
end
    
Wn1=1500;%设置固有频率

j1=0.035;%设置阻尼系数
sig1=exp(-j1*2*pi*Wn1*t1).*sin(sqrt(1-j1^2)*2*pi*Wn1*t1);%模拟震荡衰减信号

sig=sig+sig1;

figure
plot((1:length(sig))/fs,sig);
ylabel('Amplitude');xlim([0,length(sig)]/fs);xlabel('Time/s');

sig=awgn(sig,1);

figure
plot((1:length(sig))/fs,sig);
ylabel('Amplitude');xlim([0,length(sig)]/fs);xlabel('Time/s');

fft_data=abs(fft(sig))/N*2;
figure
plot(f,fft_data(1:N/2));
xlabel('Freq/Hz');ylabel('Amplitude/m/s^2');

L=N;
datt=hilbert(sig);
datt=abs(datt);
datt=datt-mean(datt);
datt=abs(fft(datt))/L*2;
figure
plot(f,datt(1:L/2))
 xlabel('Freq/Hz');ylabel('Amplitude');xlim([0,200]);


% alpha = 12800;      % moderate bandwidth constraint % 中等带宽约束
% tau = 0;            % noise-tolerance (no strict fidelity enforcement) % 噪声容忍度（不严格强制保真度）
% DC = 0;             % no DC part imposed % 不施加直流分量
% init = 1;           % initialize omegas uniformly % 均匀初始化中心频率
% tol = 1e-7;
% K=8;
% 
% [u, u_hat, omega] = VMD(sig, alpha, tau, K, DC, init, tol);
% 
% u=u';
% L=N;
% uh=zeros(L,K);
% for i=1:K
%     uh(:,i)=hilbert(u(:,i));
%     uh(:,i)=abs(uh(:,i));
%     uh(:,i)=uh(:,i)-mean(uh(:,i));
%     uh(:,i)=abs(fft(uh(:,i)))/L*2;
% end
% % 
% for i=1:K
%    figure
%    plot(f,uh(1:L/2,i));
%            xlim([0,200]);
%        xlabel('Freq/Hz');ylabel('Amplitude/m/s^2');
% end