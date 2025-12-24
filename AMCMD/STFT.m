function [Spec,f] = STFT(Sig,SampFreq,N,WinLen);

% Calculating the Short Time Fourier Transform
%
%	   Sig       : the signal to be analyzed
%    SampFreq    : sampling frequency 
%        N       : the number of frequency bins 假设采样频率=1000Hz N=256 → FFT频率间隔=1000/256≈3.9Hz
%	WinLen       : the length of window used to locate the signal in time.   
% 时间窗口长度 = WinLen / 采样频率 = 1024 / 5000 = 0.2048 秒 每个时间窗口覆盖约205毫秒的信号
% 实际频率分辨率 = 采样频率 / 窗长度（即WinLen）
if (isreal(Sig))
Sig = hilbert(Sig);
end

SigLen = length(Sig);


WinLen = ceil(WinLen / 2) * 2;%¶Ô´°º¯Êý³¤¶ÈÔ²Õû±äÎªÅ¼Êý
t = linspace(-1,1,WinLen)';%´°º¯ÊýÊ±¼äÊÇÔÚÕý¸º1sÖ®¼ä£¬
sigma = 0.28;
WinFun = (pi*sigma^2)^(-1/4)*exp((-t.^2)/2/(sigma^2));

Lh = (WinLen - 1)/2; %È¡´°¿íµÄÒ»°ë

Spec = zeros(N,SigLen) ;  

for iLoop = 1:SigLen,
    
    tau = -min([round(N/2)-1,Lh,iLoop-1]):min([round(N/2)-1,Lh,SigLen-iLoop]);
    temp = floor(iLoop + tau);
    temp1 = floor(Lh+1+tau);
    rSig = Sig(temp);

    rSig = rSig .* conj(WinFun(temp1));
    Spec(1:length(rSig),iLoop) = rSig;
end;

Spec = fftshift(fft(Spec),1); %¼ÆËã¾ØÕóµÄ¸µÀïÒ¶±ä»»£¬²¢ÓÃfftshift

[nLevel, SigLen] = size(Spec);

f = linspace(-SampFreq/2,SampFreq/2,nLevel);
t = (0: SigLen-1)/SampFreq;


%=====================================================%
% Plot the result                                     %
%=====================================================%


%title(['Nonlinear Chirplet[',Info,']']);
