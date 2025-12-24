function [iniIF, eIF, eIA, IMF] = DDAMCMD3(Sig, SampFreq)
% DDAMCMD3: Data-Driven Adaptive Multivariate Chirp Mode Decomposition
% 多通道数据驱动初始化 + AMCMD 提取多通道模态（逐次剥离）
%
% Inputs:
%   Sig      : M×N or N×M multichannel signal (each row is a channel)
%   SampFreq : sampling frequency (Hz)
%
% Outputs:
%   iniIF : K×N initial joint IF for each extracted mode
%   eIF   : K×N final estimated joint IF for each mode
%   eIA   : K×M×N final estimated IA for each mode (per channel)
%   IMF   : K×M×N final estimated mode (per channel)
%
% Notes:
%   - Requires AMCMD(s, fs, eIF0, alpha0, beta, tol)
%   - Robust DD initialization adapted from DDACMD idea (derivative normalization + TVLP)
%   - Uses acos with g clamping to ensure numerical stability.

%% Normalize input to [M×N]
[mm, nn] = size(Sig);
if mm > nn
    Sig = Sig.';
end
[M, N] = size(Sig);

Kmax = 20;

iniIF = zeros(Kmax, N);
EIF   = zeros(Kmax, N);
EIA   = zeros(Kmax, M, N);
EIMF  = zeros(Kmax, M, N);

s = Sig; % residual
original_energy = sum(Sig(:).^2) + eps;

fprintf('DDAMCMD3 start: M=%d channels, N=%d samples, fs=%.3f Hz\n', M, N, SampFreq);

for k = 1:Kmax
    fprintf('\n[DDAMCMD3] Extracting mode %d/%d...\n', k, Kmax);

    % --- Parameter schedule (tunable) ---
    % alpha0 in AMCMD: bandwidth/smoothness of (p,q) (your AMCMD uses 1/alpha * Γ^TΓ)
    % beta  in AMCMD: smoothness of deltaIF (your AMCMD uses (I + 1/beta * Θ^TΘ)^(-1))
    if k == 1
        alpha0 = 1e-7;
        beta   = 1e-9;
        tol    = 1e-8;
    elseif k == 2
        alpha0 = 5e-7;
        beta   = 5e-9;
        tol    = 1e-8;
    else
        alpha0 = 1e-6;
        beta   = 1e-8;
        tol    = 1e-8;
    end

    % --- Data-driven joint IF initialization ---
    initOpt.dd_beta_smooth     = 5e-10;    % smoothing inside IF_DN
    initOpt.dd_iter            = 6;        % TVLP refinement iterations
    initOpt.dd_stop_delta      = 0.015;    % convergence threshold
    initOpt.weight_type        = "envelope_power"; % "envelope_power" | "signal_power"
    initOpt.post_smooth_beta   = 1e-9;     % smooth final eIF0
    initOpt.outlier_thr_hz     = 0.3 * SampFreq;
    initOpt.clamp_max_hz       = 0.49 * SampFreq;

    [eIF0, IF0c] = DDIFI_Multivariate_Compact(s, SampFreq, initOpt); %#ok<ASGLU>
    iniIF(k,:) = eIF0;

    % --- Extract mode via AMCMD ---
    [IFest, IAest, sest, iter] = AMCMD(s, SampFreq, eIF0, alpha0, beta, tol);

    EIF(k,:) = IFest;
    EIA(k,:,:) = IAest;
    EIMF(k,:,:) = sest;

    % --- Update residual ---
    mode_energy = sum(sest(:).^2);
    mode_ratio  = mode_energy / original_energy;

    s = s - sest;
    residual_energy = sum(s(:).^2);
    epsilon = residual_energy / original_energy;

    fprintf('  AMCMD iter: %d\n', iter);
    fprintf('  Mode energy ratio: %.4f\n', mode_ratio);
    fprintf('  Residual energy ratio: %.6f\n', epsilon);

    % --- Stop criteria ---
    if epsilon < 0.05
        fprintf('  Stop: residual energy < 5%%.\n');
        break;
    end
    if mode_ratio < 0.01 && k > 2
        fprintf('  Stop: mode energy < 1%% (and k>2).\n');
        break;
    end

    % --- Optional residual pre-filter (TVLP) ---
    % Helps next mode extraction when residual is still energetic/noisy.
    if epsilon > 0.10
        Cpass = 0.8 * max(EIF(k,:));
        s = TVLP_Multivariate(s, SampFreq, EIF(k,:), Cpass);
    end
end

% trim outputs
iniIF = iniIF(1:k, :);
eIF   = EIF(1:k, :);
eIA   = EIA(1:k, :, :);
IMF   = EIMF(1:k, :, :);

fprintf('\nDDAMCMD3 done: extracted %d modes.\n', k);
end

%% ===================== DD Initialization (Multivariate, Compact) =====================
function [eIF0, IF0c] = DDIFI_Multivariate_Compact(Sig, fs, opt)
% Produce a joint initial IF eIF0 (1×N) for AMCMD, using per-channel DD IF + fusion.
%
% Steps:
%   1) per-channel constant init from PSD peak (robust & fast)
%   2) iterative: per-channel IF_DN -> fuse -> TVLP each channel -> stop
%   3) post-smooth + clamp + outlier fix

[M, N] = size(Sig);

% (0) fast constant init for joint IF: median of channel PSD peaks
fpk = zeros(M,1);
for m = 1:M
    fpk(m) = estimate_peakfreq_psd(Sig(m,:), fs);
end
f0 = median(fpk);
if ~isfinite(f0) || f0 <= 0
    f0 = fs/4;
end
eIF0 = f0 * ones(1, N);

IF_hist = zeros(opt.dd_iter, N);

for it = 1:opt.dd_iter
    IF0c = zeros(M, N);
    W    = zeros(M, N);

    for m = 1:M
        IFm = IF_DN_safe(Sig(m,:), fs, opt.dd_beta_smooth);
        IF0c(m,:) = IFm;

        switch opt.weight_type
            case "envelope_power"
                a = abs(hilbert(Sig(m,:)));
                W(m,:) = a.^2 + eps;
            otherwise % "signal_power"
                W(m,:) = Sig(m,:).^2 + eps;
        end
    end

    % fuse (power-weighted)
    denom = sum(W, 1);
    denom(denom < eps) = eps;
    eIF = sum(W .* IF0c, 1) ./ denom;

    % post smooth + clamp
    eIF = curvesmooth_safe(eIF, opt.post_smooth_beta);
    eIF = clamp_IF(eIF, fs, opt.clamp_max_hz);

    % save & convergence check
    IF_hist(it,:) = eIF;

    if it >= 3
        delta = norm(IF_hist(it,:) - IF_hist(it-1,:)) / (norm(IF_hist(it-1,:)) + eps);
        if delta < opt.dd_stop_delta
            break;
        end
    end

    % refine signal by TVLP using current joint IF
    Cpass = max(eIF);
    for m = 1:M
        Sig(m,:) = TVLP(Sig(m,:), fs, eIF, Cpass);
    end

    eIF0 = eIF;
end

eIF0 = IF_hist(it,:);
eIF0 = remove_outliers_1d(eIF0, opt.outlier_thr_hz);
eIF0 = clamp_IF(eIF0, fs, opt.clamp_max_hz);
end

function IF = IF_DN_safe(Sig, fs, beta)
% Safe derivative-normalization IF estimator:
% - uses acos (not arccos)
% - clamps g to [-1,1]
% - fills head/tail
% - smooths and clamps nonnegative

x = detrend(Sig);
dx = Differ(x, 1/fs);

[~, maxVec, ~] = findev(dx);
[~, minVec, ~] = findev(-dx);
MV = sort([maxVec, minVec]);

N = length(x);

if numel(MV) < 2
    IF = (fs/4) * ones(1, N);
    return;
end

g = zeros(1, N);

for i = 1:numel(MV)-1
    i1 = MV(i);
    i2 = MV(i+1);
    if i2 <= i1
        continue;
    end

    LAV = abs(dx(i1) - dx(i2)) / 2;
    if LAV < 1e-12, LAV = 1e-12; end
    LM  = (dx(i1) + dx(i2)) / 2;

    idx = i1:i2;
    g(idx) = (dx(idx) - LM) / LAV;
end

% fill head/tail if needed
g(1:MV(1)) = g(MV(1));
g(MV(end):end) = g(MV(end));

% clamp then acos
g = min(max(g, -1), 1);
theta = acos(g);

IF = Differ(theta, 1/fs);
IF = curvesmooth_safe(IF, beta);
IF = real(IF);
IF = max(IF, 0);
IF = min(IF, fs/2 - 1e-6);
end

function fpk = estimate_peakfreq_psd(x, fs)
% fast & robust peak frequency estimate (one-shot) using Welch PSD
try
    x = detrend(x);
    nfft = min(2048, max(256, 2^nextpow2(length(x))));
    [Pxx, f] = pwelch(x, [], [], nfft, fs);
    Pxx(1) = 0; % ignore DC
    [~, idx] = max(Pxx);
    fpk = f(idx);
    if isempty(fpk) || ~isfinite(fpk)
        fpk = fs/4;
    end
catch
    fpk = fs/4;
end
end

function IF = curvesmooth_safe(IF, beta)
% wrapper to accept 1×N and return 1×N, using Θ^TΘ smoothing
IF = IF(:).'; % force row
N = length(IF);
if N < 3
    return;
end
e = ones(N,1);
e2 = -2*e;
oper = spdiags([e e2 e], 0:2, N-2, N);
opedoub = oper' * oper;
IF = ((2/beta)*opedoub + speye(N)) \ IF(:);
IF = IF.'; % back to row
end

function IF = clamp_IF(IF, fs, maxHz)
IF = real(IF);
IF = max(IF, 0);
upper = min(maxHz, fs/2 - 1e-6);
IF = min(IF, upper);
end

function IF = remove_outliers_1d(IF, thrHz)
N = length(IF);
w = min(21, N);
med = medfilt1(IF, w);
mask = abs(IF - med) > thrHz;
IF(mask) = med(mask);
end

%% ===================== TVLP =====================
function s = TVLP(Sig, fs, EIF, Cpass)
% Time-varying low-pass (single channel)

N = length(Sig);
t = (0:N-1) / fs;

% keep Cpass sane
Cpass = min(Cpass, fs/2.5);
Cpass = max(Cpass, 1);

phase = 2*pi*cumtrapz(t, EIF - Cpass);
Sig_analytic = hilbert(Sig);
Sig_demod = Sig_analytic .* exp(-1j * phase);

% low-pass
if exist('lowpass', 'file') == 2
    s1 = lowpass(Sig_demod, Cpass, fs);
else
    % If you don't have lowpass, you must provide low_filter().
    s1_real = low_filter(real(Sig_demod), Cpass, fs);
    s1_imag = low_filter(imag(Sig_demod), Cpass, fs);
    s1 = s1_real + 1j * s1_imag;
end

s2 = s1 .* exp(1j * phase);
s = real(s2);
end

function s = TVLP_Multivariate(Sig, fs, EIF, Cpass)
[M, N] = size(Sig);
s = zeros(M, N);
for m = 1:M
    s(m,:) = TVLP(Sig(m,:), fs, EIF, Cpass);
end
end

%% ===================== Utilities you already have =====================
function ybar = Differ(y,delta)
L = length(y);
ybar = zeros(1,L-2);
for i = 2 : L-1
    ybar(i-1)=(y(i+1)-y(i-1))/(2*delta);
end
ybar = [(y(2)-y(1))/delta,ybar,(y(end)-y(end-1))/delta];
end

function [Max,MaxVec,UP] = findev(Sig)
MaxVec = find(diff(diff(Sig) > 0) < 0);
MaxVec = MaxVec+1;
Max = Sig(MaxVec);
L = length(Sig);

if Sig(1) > Sig(2)
    MaxVec = [1 MaxVec];
    Max = [Sig(1) Max];
end

[~,sMV] = size(MaxVec);
[~,sM] = size(Max);

if Sig(end) > Sig(end-1)
    MaxVec(sMV+1) = L;
    Max(sM+1) = Sig(end);
end

us = length(MaxVec);
UP = zeros(1, L);
for i = 1:us-1
    UP(MaxVec(i):MaxVec(i+1)) = Max(i);
end
UP(1:MaxVec(1)) = Max(1);
UP(MaxVec(end):L) = Max(end);
end