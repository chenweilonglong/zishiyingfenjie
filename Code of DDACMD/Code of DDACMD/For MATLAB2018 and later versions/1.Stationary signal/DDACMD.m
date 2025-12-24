function [iniIF,eIF,eIA,IMF] = DDACMD(Sig,SampFreq)
% Data-driven Adaptive Chirp Mode Decomposition (DDACMD)
% Authors: Wang Hongbing and Chen shiqian
% mailto: hbwang@my.swjtu.edu.cn; chenshiqian@swjtu.edu.cn;
% https://www.researchgate.net/profile/Hongbing_Wang_7   https://www.researchgate.net/profile/Shiqian_Chen2   
%
%%%%%%%%%%%%%%%%%%%%%%%  input %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Sig: measured signal,a row vector
% SampFreq: sampling frequency
%%%%%%%%%%%%%%%%%%%%%%% output %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% iniIF:the initial instantaneous frequency (IF) 
% eIF: the finally estimated IF
% eIA: the finally estimated instantaneous amplitude (IA) 
% IMF: the finally estimated signal mode
% When using this code, please cite our papers:
% -----------------------------------------------
% Wang H, Chen S, Zhai W, Data-driven adaptive chirp mode decomposition with application to machine fault diagnosis under non-stationary conditions, Mechanical Systems and Signal Processing, 2022.
% Chen S, Yang Y, Peng Z, et al, Adaptive chirp mode pursuit: Algorithm and applications, Mechanical Systems and Signal Processing, 2018.
% Chen S, Dong X, Peng Z, et al, Nonlinear Chirp Mode Decomposition: A Variational Method, IEEE Transactions on Signal Processing, 2017.
% Chen S, Yang Y, Peng Z, et al, Detection of Rub-Impact Fault for Rotor-Stator Systems: A Novel Method Based on Adaptive Chirp Mode Decomposition, Journal of Sound and Vibration, 2018.
% Chen S, Peng Z, Yang Y, et al, Intrinsic chirp component decomposition by using Fourier Series representation, Signal Processing, 2017.
% Chen S, Dong X, Xing G, et al, Separation of Overlapped Non-Stationary Signals by Ridge Path Regrouping and Intrinsic Chirp Component Decomposition, IEEE Sensors Journal, 2017.
%%
s = Sig;
Kmax = 20;% Maximum number of modes
iniIF = zeros(Kmax,length(Sig));
EIF = zeros(Kmax,length(Sig));
EIA = zeros(Kmax,length(Sig));
EIMF = zeros(Kmax,length(Sig));
for i = 1:Kmax
    alpha =  1e-7;
    beta = 1e-10;
    tol = 1e-30;
    if i == 1 % Extract trend mode
        iniIF(i,:)=zeros(1,length(Sig));%创建一个与输入信号 Sig 等长的、所有元素都为0的行向量
        [IFset, IAest, sset] = ACMD1(Sig,SampFreq,iniIF(i,:),alpha,beta,tol); 
        EIF(i,:) = IFset(end,:);EIA(i,:) = IAest(end,:);EIMF(i,:) = sset(end,:);%最终的瞬时频率估计、瞬时幅度、信号模态估计
        Sig = Sig - EIMF(i,:);%从原始信号 Sig 中，减去这个趋势模态
    else
        IIF = DDIFI(Sig,SampFreq); % Data-driven IF initialization
        iniIF(i,:) = IIF(end,:);
        [IFset, IAest, sset] = ACMD1(Sig,SampFreq,iniIF(i,:),alpha,beta,tol); % Adaptive Chirp Mode Decomposition
        EIF(i,:) = IFset(end,:);EIA(i,:) = IAest(end,:);EIMF(i,:) = sset(end,:);
        Sig = Sig - EIMF(i,:);
        epsilon = sum(Sig.^2)/sum(s.^2);
        if epsilon < 0.01
            break
        end
        Sig = TVLP(Sig,SampFreq,EIF(i,:),max(EIF(i,:))); % Time-varying low pass filter
    end
end
iniIF = iniIF(1:i,:);
eIF = EIF(1:i,:);
eIA = EIA(1:i,:);
IMF = EIMF(1:i,:);
end
function IIF = DDIFI(Sig,SampFreq)
%%%%%%%%%% Data-driven IF initialization %%%%%%%%%% 
beta = 1e-11;
IIF = linspace(SampFreq,SampFreq,length(Sig));
iternum = 10; % the maximum allowable iterations
IF = zeros(iternum,length(Sig));
for k=1:iternum
    IF(k,:) = IF_DN(Sig,SampFreq,beta); % IF estimation based on derivative normalization
    Sig = TVLP(Sig,SampFreq,IF(k,:),max(IF(k,:)));% Time-varying low pass filter
    delta = abs(norm(IF(k,:))-norm(IIF))/norm(IIF);   
    if delta < 0.01
        break
    else
        IIF = IF(k,:);
    end
end
IIF=IF(k,:);
end
function IF= IF_DN(Sig,SampFreq,beta)
%%%%%%%%% IF estimation based on derivative normalization %%%%%%%%%
Sig = Differ(Sig,1/SampFreq);% Compute the derivative
[~,maxVec,~] = findev(Sig); % Extract extreme position
[~,minVec,~] = findev(-Sig); % Extract extreme position
mv = [maxVec,minVec];MV = sort(mv);
ms = length(MV);
LAV = zeros(1,ms-1);
LM = zeros(1,ms-1);
for i=1:ms-1
    LAV(i) = abs(Sig(MV(i))-Sig(MV(i+1)))/2; % Local amplitude
    LM(i) = (Sig(MV(i))+Sig(MV(i+1)))/2;% Local average
    g(MV(i):MV(i+1)) = (Sig(MV(i):MV(i+1))-LM(i))./LAV(i); % Normalization operation
end
%%%% Calculation of IF by inverse cosine 
theta = arccos(g); % Inverse cosine operation
IF = Differ(theta,1/SampFreq);
IF = curvesmooth(IF,beta);%%% Smooth IF by An optimized low-pass filter
IF=real(IF);
end
function s = TVLP(Sig,SampFreq,EIF,Cpass)
%%%%%%%%% Time-varying low-pass %%%%%%%%%
t = 0:1/SampFreq:length(Sig)/SampFreq-1/SampFreq;
phase = 2*pi*cumtrapz(t,EIF-Cpass);
Sig = hilbert(Sig);
Sig1 = Sig.* exp( -j * phase); 
s1 = lowpass(Sig1,Cpass,SampFreq); 
s2 = s1.*exp( j * phase);
s = real(s2);
end