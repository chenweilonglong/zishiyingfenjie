function [denoisedSig,debug] = NLM_1dDarbon_Modified(signal,lambda,P,PatchHW)
% function [denoisedSig,debug] = NLM_1dDarbon_Modified(signal,lambda,P,PatchHW)
% Implements modified NLM method with improved weighting function from paper
% "A Novel Underwater Acoustic Target Identification Method Based on 
% Spectral Characteristic Extraction via Modified Adaptive Chirp Mode Decomposition"
% 
% Modified weighting function (Equation 16):
%       ω(τ) = 1                                    if ||r|| ≤ h
%       ω(τ) = (1 - ((||r||-h)/h)^2)^8             if h < ||r|| ≤ 2h
%       ω(τ) = 0                                    if ||r|| > 2h
%
% INPUTS:
% signal: input signal (vector)
% lambda: Gaussian scale factor
% P: max search distance
% PatchHW: patch half-width
% OUTPUTS:
% denoisedSig: the NLM-denoised signal
% debug: structure containing various quantities that can help debug
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if length(P)==1  % scalar has been entered; expand into patch sample index vector
    Pvec = -P:P;
else
   Pvec = P;  % use the vector that has been input  
end
debug=[];
N = length(signal);

denoisedSig = NaN*ones(size(signal));

% to simplify, don't bother denoising edges
iStart = 1 + PatchHW + 1;
iEnd = N - PatchHW;
denoisedSig(iStart:iEnd) = 0;

debug.iStart = iStart;
debug.iEnd = iEnd;

% initialize weight normalization
Z = zeros(size(signal));
cnt = zeros(size(signal));    

% h parameter - corresponds to the denominator in original formula (15)
% In original code: h = 2*Npatch*lambda^2
% This h is used as the threshold in the modified weighting function
Npatch = 2*PatchHW + 1;
h = 2*Npatch*lambda^2;

for idx = Pvec  % loop over all possible differences: s-t
    % do summation over p
    k = 1:N;
    kplus = k + idx;
    igood = find(kplus>0 & kplus<=N);  % ignore OOB data
    SSD = zeros(size(k));
    SSD(igood) = (signal(k(igood)) - signal(kplus(igood))).^2;
    Sdx = cumsum(SSD);
   
    for ii = iStart:iEnd  % loop over all points 's'
        % distance here is the sum of squared differences (SSD)
        % This corresponds to ||r||^2 in the paper's notation
        distance = Sdx(ii+PatchHW) - Sdx(ii-PatchHW-1);
        
        % Calculate ||r|| = sqrt(distance)
        % ||r|| corresponds to the Euclidean norm in formula (16)
        r_norm = sqrt(distance);
        
        % Apply modified weighting function (Equation 16)
        if r_norm <= h
            w = 1;
        elseif r_norm <= 2*h  % h < r_norm <= 2*h
            % w = (1 - ((r_norm - h)/h)^2)^8
            ratio = (r_norm - h) / h;
            w = (1 - ratio^2)^8;
        else  % r_norm > 2*h
            w = 0;
        end
        
        t = ii + idx;
        
        if t>1 && t<=N && w > eps  % only process if weight is non-zero
            denoisedSig(ii) = denoisedSig(ii) + w*signal(t);
            Z(ii) = Z(ii) + w;
            cnt(ii) = cnt(ii) + 1;
        end

    end
end % loop over shifts

% now apply normalization
denoisedSig = denoisedSig ./ (Z + eps);
denoisedSig(1:PatchHW+1) = signal(1:PatchHW+1);
denoisedSig(end-PatchHW+1:end) = signal(end-PatchHW+1:end);
debug.Z = Z;
debug.cnt = cnt;

return