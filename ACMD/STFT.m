function [Spec,f] = STFT(Sig,SampFreq,N,WinLen);

% Calculating the Short Time Fourier Transform
%
%	   Sig       : the signal to be analyzed
%    SampFreq    : sampling frequency 
%        N       : the number of frequency bins 
%	WinLen       : the length of window used to locate the signal in time.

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
