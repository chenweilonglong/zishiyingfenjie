% %% AMCMD 阵列相位保持性验证（完整脚本：guided / blind）
% clc; clear; close all;
% 
% %% =================== 生成多通道阵列信号 ===================
% num_channels = 10;            % 阵元数
% SampFreq = 2000;              % fs
% N = 2000;                     % 快拍数
% t = (0:N-1)/SampFreq;
% SNR_dB = 5;
% 
% c = 1500;
% f_max = 800;
% lambda = c / f_max;
% d = lambda / 2;
% 
% doa = [1, 25, 36, 49];
% 
% MultiSig = zeros(num_channels, N);
% for ch = 1:num_channels
%     tau1 = (ch-1) * d * sind(doa(1)) / c;
%     tau2 = (ch-1) * d * sind(doa(2)) / c;
%     tau3 = (ch-1) * d * sind(doa(3)) / c;
%     tau4 = (ch-1) * d * sind(doa(4)) / c;
% 
%     Sig1 = exp(-0.3*t)  .* cos(2*pi*(200*(t-tau1) - 1/(2*pi)*cos(50*pi*(t-tau1))));
%     Sig2 = exp(-0.6*t)  .* cos(2*pi*(350*(t-tau2) - 1/(2*pi)*cos(40*pi*(t-tau2))));
%     Sig3 = exp(-0.35*t) .* cos(2*pi*(550*(t-tau3) - 1/(2*pi)*cos(80*pi*(t-tau3))));
%     Sig4 = exp(-0.5*t)  .* cos(2*pi*(800*(t-tau4) - 1/(2*pi)*cos(30*pi*(t-tau4))));
% 
%     MultiSig(ch,:) = Sig1 + Sig2 + Sig3 + Sig4;
% end
% MultiSig = awgn(MultiSig, SNR_dB, 'measured');
% 
% % 真实分量
% true_components = zeros(4, num_channels, N);
% for ch = 1:num_channels
%     tau1 = (ch-1) * d * sind(doa(1)) / c;
%     tau2 = (ch-1) * d * sind(doa(2)) / c;
%     tau3 = (ch-1) * d * sind(doa(3)) / c;
%     tau4 = (ch-1) * d * sind(doa(4)) / c;
% 
%     true_components(1,ch,:) = exp(-0.3*t)  .* cos(2*pi*(200*(t-tau1) - 1/(2*pi)*cos(50*pi*(t-tau1))));
%     true_components(2,ch,:) = exp(-0.6*t)  .* cos(2*pi*(350*(t-tau2) - 1/(2*pi)*cos(40*pi*(t-tau2))));
%     true_components(3,ch,:) = exp(-0.35*t) .* cos(2*pi*(550*(t-tau3) - 1/(2*pi)*cos(80*pi*(t-tau3))));
%     true_components(4,ch,:) = exp(-0.5*t)  .* cos(2*pi*(800*(t-tau4) - 1/(2*pi)*cos(30*pi*(t-tau4))));
% end
% 
% IF1 = 200 + 25*sin(50*pi*t);
% IF2 = 350 + 20*sin(40*pi*t);
% IF3 = 550 + 40*sin(80*pi*t);
% IF4 = 800 + 15*sin(30*pi*t);
% true_IFs = {IF1, IF2, IF3, IF4};
% 
% %% =================== 可选：画一下原信号 ===================
% figure('Color','w','Position',[40 100 1200 520]);
% for ch = 1:num_channels
%     subplot(5,2,ch);
%     plot(t, MultiSig(ch,:), 'LineWidth', 1.0);
%     title(sprintf('Ch %d', ch));
%     grid on;
% end
% sgtitle('多通道含噪信号');
% 
% %% =================== AMCMD 参数 ===================
% % 经验：alpha0 太小会更“宽带”，更容易混叠；可尝试 1e-4 ~ 1e-2
% alpha0 = 1e-4;
% beta   = 1e-7;
% tol    = 1e-8;
% 
% delta  = 20;
% 
% useMultiChRidge = true;
% ridgeChList = 1:min(4,num_channels);
% 
% refCh = 1;
% 
% %% =================== 选择模式 ===================
% % 'guided'：用于“相位是否改变”的稳定验证（推荐）
% % 'blind' ：用于展示“自动分解”，但会受脊线跳变/混叠影响
% extract_mode = 'guided';
% 
% % guided 模式参数（已知目标中心频率：仿真验证就该这么做）
% target_f0 = [200 350 550 800];
% seedBW    = 120;     % 每个目标的搜脊线频带半宽（Hz），可 80~150
% 
% % blind 模式参数（可用，但更不稳）
% k_max          = 10;
% corr_threshold = 0.9;
% f_low  = 120;   % 有效频带
% f_high = 900;
% exclBW = 70;
% dupTol = 35;
% maxRetry = 5;
% 
% %% =================== AMCMD 分解 ===================
% residue = MultiSig;
% recon   = zeros(size(MultiSig));
% 
% sest_all  = {};
% IFest_all = {};
% IAest_all = {};
% used_f0   = [];
% 
% fprintf('\n开始AMCMD分解模式: %s\n', extract_mode);
% 
% if strcmpi(extract_mode, 'guided')
%     % ====== guided：按目标频带逐个提取（强烈推荐用于相位验证）======
%     for i = 1:numel(target_f0)
%         f0 = target_f0(i);
%         low = max(0, f0 - seedBW);
%         high = f0 + seedBW;
% 
%         iniIF = estimate_iniIF_band(residue, SampFreq, ridgeChList, useMultiChRidge, delta, beta, low, high, f0, N);
%         fprintf('目标%d: f0=%.1fHz | iniIF均值=%.2fHz\n', i, f0, mean(iniIF));
% 
%         [IFest, IAest, sest, ~] = AMCMD(residue, SampFreq, iniIF, alpha0, beta, tol);
% 
%         sest_all{end+1}  = sest;
%         IFest_all{end+1} = IFest;
%         IAest_all{end+1} = IAest;
% 
%         residue = residue - sest;
%         recon   = recon + sest;
% 
%         used_f0(end+1) = mean(IFest); %#ok<SAGROW>
%         corr_coef = corr(MultiSig(:), recon(:));
%         fprintf('  -> 提取后总体相关系数: %.4f | f0_new=%.2fHz\n', corr_coef, used_f0(end));
%     end
% 
% else
%     % ====== blind：全局找脊线 + 避让 + 重试（更容易混叠，适合展示）======
%     last_corr = 0; minGain = 1e-3;
% 
%     for i = 1:k_max
%         avoid_f0 = used_f0;
%         success = false;
% 
%         for retry = 1:maxRetry
%             iniIF = estimate_iniIF_blind(residue, SampFreq, ridgeChList, useMultiChRidge, delta, beta, ...
%                                          avoid_f0, exclBW, f_low, f_high, N);
% 
%             f0_ini = mean(iniIF);
%             if isnan(f0_ini) || f0_ini < f_low || f0_ini > f_high
%                 fprintf('第%d次(retry %d): iniIF=%.2fHz 无效，重试\n', i, retry, f0_ini);
%                 avoid_f0 = [avoid_f0, f0_ini]; %#ok<AGROW>
%                 continue;
%             end
%             fprintf('第%d次(retry %d): iniIF均值=%.2fHz\n', i, retry, f0_ini);
% 
%             [IFest, IAest, sest, ~] = AMCMD(residue, SampFreq, iniIF, alpha0, beta, tol);
%             f0_new = mean(IFest);
% 
%             if isnan(f0_new) || f0_new < f_low || f0_new > f_high
%                 fprintf('  -> f0_new=%.2fHz 越界，重试\n', f0_new);
%                 avoid_f0 = [avoid_f0, f0_new]; %#ok<AGROW>
%                 continue;
%             end
% 
%             if ~isempty(used_f0) && any(abs(f0_new - used_f0) < dupTol)
%                 fprintf('  -> 重复 f0_new=%.2fHz，重试\n', f0_new);
%                 avoid_f0 = [avoid_f0, f0_new]; %#ok<AGROW>
%                 continue;
%             end
% 
%             success = true;
%             break;
%         end
% 
%         if ~success
%             fprintf('第%d次：连续重试失败，停止分解。\n', i);
%             break;
%         end
% 
%         sest_all{end+1}  = sest;
%         IFest_all{end+1} = IFest;
%         IAest_all{end+1} = IAest;
% 
%         residue = residue - sest;
%         recon   = recon + sest;
%         used_f0(end+1) = f0_new; %#ok<SAGROW>
% 
%         corr_coef = corr(MultiSig(:), recon(:));
%         fprintf('  -> 总体相关系数: %.4f | f0_new=%.2fHz\n', corr_coef, f0_new);
% 
%         if (corr_coef - last_corr) < minGain
%             fprintf('相关提升太小，停止。\n');
%             break;
%         end
%         last_corr = corr_coef;
% 
%         if corr_coef >= corr_threshold
%             fprintf('达到 corr_threshold，停止。\n');
%             break;
%         end
%     end
% end
% 
% k = numel(sest_all);
% final_residue = residue;
% fprintf('最终残差能量比: %.4f%%\n', 100*sum(final_residue(:).^2)/sum(MultiSig(:).^2));
% fprintf('used_f0: '); fprintf('%.1f ', used_f0); fprintf('\n');
% 
% %% =================== 全阵列复相关匹配 ===================
% num_modes = k;
% num_true_sources = numel(doa);
% 
% score_matrix = zeros(num_modes, num_true_sources);
% phi0_matrix  = zeros(num_modes, num_true_sources);
% 
% for ii = 1:num_modes
%     Zest = hilbert(sest_all{ii}.').';  % [M x N]
%     for jj = 1:num_true_sources
%         tru  = squeeze(true_components(jj,:,:));
%         Ztru = hilbert(tru.').';
% 
%         inner = sum(Ztru(:) .* conj(Zest(:)));
%         denom = sqrt(sum(abs(Ztru(:)).^2) * sum(abs(Zest(:)).^2)) + eps;
% 
%         score_matrix(ii,jj) = abs(inner)/denom;
%         phi0_matrix(ii,jj)  = angle(inner);
%     end
% end
% 
% % 全局贪心一一匹配
% pairs = [];
% for ii = 1:num_modes
%     for jj = 1:num_true_sources
%         pairs = [pairs; ii jj score_matrix(ii,jj)]; %#ok<AGROW>
%     end
% end
% pairs = sortrows(pairs, -3);
% 
% matched_mode_for_true = zeros(1, num_true_sources);
% matched_true_for_mode = zeros(1, num_modes);
% mode_used = false(1, num_modes);
% true_used = false(1, num_true_sources);
% 
% for p = 1:size(pairs,1)
%     ii = pairs(p,1); jj = pairs(p,2);
%     if ~mode_used(ii) && ~true_used(jj)
%         matched_mode_for_true(jj) = ii;
%         matched_true_for_mode(ii) = jj;
%         mode_used(ii) = true; true_used(jj) = true;
%         if all(true_used), break; end
%     end
% end
% 
% % 保险：若仍有未分配真实源
% for jj = 1:num_true_sources
%     if matched_mode_for_true(jj) == 0
%         avail = find(~mode_used);
%         [~, idx] = max(score_matrix(avail, jj));
%         ii = avail(idx);
%         matched_mode_for_true(jj) = ii;
%         matched_true_for_mode(ii) = jj;
%         mode_used(ii) = true;
%     end
% end
% 
% score_th = 0.70;
% best_score_for_true = zeros(1, num_true_sources);
% phi0_for_true = zeros(1, num_true_sources);
% is_reliable = false(1, num_true_sources);
% 
% fprintf('\n匹配结果（score>=%.2f 视为可靠）:\n', score_th);
% for jj = 1:num_true_sources
%     ii = matched_mode_for_true(jj);
%     best_score_for_true(jj) = score_matrix(ii,jj);
%     phi0_for_true(jj) = phi0_matrix(ii,jj);
%     is_reliable(jj) = best_score_for_true(jj) >= score_th;
% 
%     if is_reliable(jj), tag='[可靠]'; else, tag='[不可靠]'; end
%     fprintf('真实%d <---> 模态%d |score=%.4f| phi0=%.3f %s\n', ...
%         jj, ii, best_score_for_true(jj), phi0_for_true(jj), tag);
% end
% 
% %% =================== IF 对比图 ===================
% figure('Color','w','Position',[200 200 1200 800]);
% sgtitle('真实IF与估计IF对比（按真实分量匹配到的模态）','FontSize',18,'FontWeight','bold');
% 
% for jj = 1:num_true_sources
%     subplot(num_true_sources,1,jj);
%     plot(t, true_IFs{jj}, 'r--', 'LineWidth', 2.0, 'DisplayName', sprintf('真实IF %d', jj)); hold on;
% 
%     ii = matched_mode_for_true(jj);
%     plot(t, IFest_all{ii}, 'b-', 'LineWidth', 1.2, 'DisplayName', sprintf('匹配模态IF (mode %d)', ii));
% 
%     if is_reliable(jj)
%         title(sprintf('真实分量 %d <-> 模态 %d [可靠]', jj, ii));
%     else
%         title(sprintf('真实分量 %d <-> 模态 %d [不可靠，仅定位]', jj, ii));
%     end
%     ylabel('频率(Hz)'); grid on; legend('show','Location','best');
%     hold off;
% end
% xlabel('时间(s)');
% 
% %% =================== 相位保持性评估 ===================
% wrapPi   = @(x) angle(exp(1j*x));
% circMean = @(x) angle(mean(exp(1j*x)));
% 
% ampRatio = 0.20;
% minPts   = 30;
% time_mask = (t > 0.05) & (t < 0.95);   % 避免末端衰减污染
% 
% phase_bias = nan(num_true_sources, num_channels);
% phase_mae  = nan(num_true_sources, num_channels);
% phase_rmse = nan(num_true_sources, num_channels);
% phase_std  = nan(num_true_sources, num_channels);
% 
% for jj = 1:num_true_sources
%     ii = matched_mode_for_true(jj);
% 
%     est = sest_all{ii};
%     tru = squeeze(true_components(jj,:,:));
%     IA  = IAest_all{ii};
% 
%     Zest = hilbert(est.').';
%     Ztru = hilbert(tru.').';
% 
%     Zest_ref = Zest(refCh,:);
%     Ztru_ref = Ztru(refCh,:);
% 
%     for ch = 1:num_channels
%         dphi_est = unwrap(angle(Zest(ch,:) .* conj(Zest_ref)));
%         dphi_tru = unwrap(angle(Ztru(ch,:) .* conj(Ztru_ref)));
% 
%         thr_ch  = ampRatio * prctile(IA(ch,:), 75);
%         thr_ref = ampRatio * prctile(IA(refCh,:), 75);
%         mask = (IA(ch,:) > thr_ch) & (IA(refCh,:) > thr_ref);
%         mask = mask & time_mask;
% 
%         if nnz(mask) < minPts, continue; end
% 
%         err = wrapPi(dphi_est(mask) - dphi_tru(mask));
%         bias = circMean(err);
%         err_tv = wrapPi(err - bias);
% 
%         phase_bias(jj,ch) = bias;
%         phase_mae(jj,ch)  = mean(abs(err_tv));
%         phase_rmse(jj,ch) = sqrt(mean(err_tv.^2));
%         phase_std(jj,ch)  = std(err_tv);
%     end
% end
% 
% fprintf('\n相位保持性汇总（相对 refCh=%d）:\n', refCh);
% for jj = 1:num_true_sources
%     ii = matched_mode_for_true(jj);
%     b  = phase_bias(jj,:); b=b(~isnan(b));
%     r  = phase_rmse(jj,:); r=r(~isnan(r));
%     if isempty(b) || isempty(r)
%         fprintf('真实%02d<->模态%02d | 有效点不足\n', jj, ii);
%         continue;
%     end
%     if is_reliable(jj), tag='[可靠]'; else, tag='[不可靠，仅参考]'; end
%     fprintf('真实%02d<->模态%02d | bias_med=%.3f | RMSE_med=%.3f %s\n', ...
%         jj, ii, median(b), median(r), tag);
% end
% 
% figure('Color','w','Position',[200 200 1200 450]);
% subplot(1,2,1); imagesc(phase_bias); colorbar; grid on;
% xlabel('Channel'); ylabel('True Source'); title('Phase bias (rad), relative-to-ref');
% 
% subplot(1,2,2); imagesc(phase_rmse); colorbar; grid on;
% xlabel('Channel'); ylabel('True Source'); title('Phase RMSE (rad), de-biased');
% 
% %% =================== 保存 ===================
% save('AMCMD_results.mat', ...
%     'MultiSig','true_components','true_IFs','t','SampFreq','num_channels','d','c','doa','SNR_dB', ...
%     'alpha0','beta','tol','delta','extract_mode', ...
%     'target_f0','seedBW','k','used_f0','final_residue', ...
%     'sest_all','IFest_all','IAest_all', ...
%     'score_matrix','phi0_matrix','matched_mode_for_true','matched_true_for_mode', ...
%     'best_score_for_true','phi0_for_true','is_reliable', ...
%     'phase_bias','phase_mae','phase_rmse','phase_std','ampRatio','minPts','time_mask');
% 
% fprintf('\n结果已保存到 AMCMD_results.mat\n');
% 
% %% =================== 局部函数（必须放在文件末尾） ===================
% function iniIF = estimate_iniIF_band(residue, fs, ridgeChList, useMultiChRidge, delta, beta, f_low, f_high, f_fallback, N)
% % 在指定频带 [f_low, f_high] 内找脊线；若失败则回退为常数 IF=f_fallback
% if useMultiChRidge
%     iniIF_stack = zeros(numel(ridgeChList), N);
%     for r = 1:numel(ridgeChList)
%         ch = ridgeChList(r);
%         [TFSpec, f] = STFT(residue(ch,:)', fs, 1024, 512);
%         TFSpec2 = TFSpec;
%         TFSpec2(f < f_low | f > f_high, :) = 0;
%         idx = findridges(TFSpec2, delta);
%         tmp = f(idx);
%         if any(isnan(tmp)) || isempty(tmp)
%             iniIF_stack(r,:) = f_fallback;
%         else
%             iniIF_stack(r,:) = curvesmooth(tmp, beta);
%         end
%     end
%     iniIF = median(iniIF_stack, 1);
% else
%     [TFSpec, f] = STFT(residue(1,:)', fs, 1024, 512);
%     TFSpec2 = TFSpec;
%     TFSpec2(f < f_low | f > f_high, :) = 0;
%     idx = findridges(TFSpec2, delta);
%     tmp = f(idx);
%     if any(isnan(tmp)) || isempty(tmp)
%         iniIF = f_fallback*ones(1,N);
%     else
%         iniIF = curvesmooth(tmp, beta);
%     end
% end
% iniIF = max(iniIF, 0);
% end
% 
% function iniIF = estimate_iniIF_blind(residue, fs, ridgeChList, useMultiChRidge, delta, beta, avoid_f0, exclBW, f_low, f_high, N)
% % 全局找脊线，但裁剪到 [f_low, f_high]，并避让 avoid_f0±exclBW
% if useMultiChRidge
%     iniIF_stack = zeros(numel(ridgeChList), N);
%     for r = 1:numel(ridgeChList)
%         ch = ridgeChList(r);
%         [TFSpec, f] = STFT(residue(ch,:)', fs, 1024, 512);
%         TFSpec2 = TFSpec;
% 
%         TFSpec2(f < f_low | f > f_high, :) = 0;
%         for kk = 1:numel(avoid_f0)
%             fk = avoid_f0(kk);
%             if isnan(fk) || fk < f_low || fk > f_high, continue; end
%             TFSpec2(abs(f - fk) < exclBW, :) = 0;
%         end
% 
%         idx = findridges(TFSpec2, delta);
%         tmp = f(idx);
%         if any(isnan(tmp)) || isempty(tmp)
%             iniIF_stack(r,:) = 0;
%         else
%             iniIF_stack(r,:) = curvesmooth(tmp, beta);
%         end
%     end
%     iniIF = median(iniIF_stack, 1);
% else
%     [TFSpec, f] = STFT(residue(1,:)', fs, 1024, 512);
%     TFSpec2 = TFSpec;
% 
%     TFSpec2(f < f_low | f > f_high, :) = 0;
%     for kk = 1:numel(avoid_f0)
%         fk = avoid_f0(kk);
%         if isnan(fk) || fk < f_low || fk > f_high, continue; end
%         TFSpec2(abs(f - fk) < exclBW, :) = 0;
%     end
% 
%     idx = findridges(TFSpec2, delta);
%     tmp = f(idx);
%     if any(isnan(tmp)) || isempty(tmp)
%         iniIF = zeros(1,N);
%     else
%         iniIF = curvesmooth(tmp, beta);
%     end
% end
% iniIF = max(iniIF, 0);
% end

%% ========================================================================
% 验证 AMCMD 在 10 阵元、含噪多通道信号上的分解前后相位保持性
% 依赖函数：AMCMD, STFT, findridges, curvesmooth, Differ, angdiff
% 注意：请确保上述函数在 MATLAB 路径中

clc; clear; close all;

%% 1) 阵列与信号参数
num_channels = 10;        % 阵元数
SampFreq     = 2000;      % 采样率
N            = 2000;      % 快拍数
t            = (0:N-1)/SampFreq;
SNR_dB       = 5;         % 信噪比（dB）

c      = 1500;            % 声速 (m/s)
f_max  = 800;             % 最高频率
lambda = c / f_max;
d      = lambda / 2;      % 阵元间距

doa = [1, 25, 36, 49];    % 入射角 (deg)

%% 2) 生成多通道阵列信号（4 模态，共享 IF，含阵元时延）
MultiSig = zeros(num_channels, N);
true_components = zeros(4, num_channels, N);

for ch = 1:num_channels
    tau1 = (ch-1) * d * sind(doa(1)) / c;
    tau2 = (ch-1) * d * sind(doa(2)) / c;
    tau3 = (ch-1) * d * sind(doa(3)) / c;
    tau4 = (ch-1) * d * sind(doa(4)) / c;

    Sig1 = exp(-0.3*t)  .* cos(2*pi*(200*(t-tau1) - 1/(2*pi)*cos(50*pi*(t-tau1))));
    Sig2 = exp(-0.6*t)  .* cos(2*pi*(350*(t-tau2) - 1/(2*pi)*cos(40*pi*(t-tau2))));
    Sig3 = exp(-0.35*t) .* cos(2*pi*(550*(t-tau3) - 1/(2*pi)*cos(80*pi*(t-tau3))));
    Sig4 = exp(-0.5*t)  .* cos(2*pi*(800*(t-tau4) - 1/(2*pi)*cos(30*pi*(t-tau4))));

    MultiSig(ch,:) = Sig1 + Sig2 + Sig3 + Sig4;

    true_components(1,ch,:) = Sig1;
    true_components(2,ch,:) = Sig2;
    true_components(3,ch,:) = Sig3;
    true_components(4,ch,:) = Sig4;
end

% 加噪
% MultiSig = awgn(MultiSig, SNR_dB, 'measured');

%% 3) AMCMD 参数
alpha0 = 1e-3;   % 带宽控制
beta   = 1e-9;   % IF平滑
tol    = 1e-8;
k_max  = 8;      % 期望提取 ≤ 4 模态，留余量
corr_threshold = 0.9; % 停止条件：整体相关系数
delta = 20;      % findridges 参数

%% 4) 分解流程（脊线初值 + AMCMD 迭代）
residue = MultiSig;
recon   = zeros(size(MultiSig));
sest_all = {}; IFest_all = {}; IAest_all = {};

fprintf('\n开始 AMCMD 分解...\n');
for k = 1:k_max
    % 初始 IF：参考通道（1）的残差信号做 STFT 找脊线
    [TFSpec, f_axis] = STFT(residue(1,:)', SampFreq, 1024, 256);
    ridge_idx = findridges(TFSpec, delta);
    iniIF = curvesmooth(f_axis(ridge_idx), beta);

    fprintf('  模态 %d 初始 IF 均值 ≈ %.2f Hz\n', k, mean(iniIF));

    [IFest, IAest, sest, ~] = AMCMD(residue, SampFreq, iniIF, alpha0, beta, tol);

    sest_all{k}  = sest;
    IFest_all{k} = IFest;
    IAest_all{k} = IAest;

    residue = residue - sest;
    recon   = recon + sest;

    corr_coef = corr(MultiSig(:), recon(:));
    fprintf('    总体相关系数 = %.4f\n', corr_coef);
    if corr_coef >= corr_threshold
        fprintf('    达到相关系数阈值，提前停止。\n');
        break;
    end
end
num_components_est = numel(sest_all);

%% 5) 动态分量匹配（估计模态 ↔ 真实模态）
num_components_true = size(true_components, 1);
est_stack = zeros(num_components_est, num_channels, N);
for i = 1:num_components_est
    est_stack(i,:,:) = sest_all{i};
end

corr_mat = zeros(num_components_est, num_components_true);
for i = 1:num_components_est
    for j = 1:num_components_true
        csum = 0;
        for ch = 1:num_channels
            csum = csum + corr(squeeze(est_stack(i,ch,:)), squeeze(true_components(j,ch,:)));
        end
        corr_mat(i,j) = csum / num_channels;
    end
end

matched_pairs = zeros(1, num_components_est);
used_true = zeros(1, num_components_true);
for i = 1:num_components_est
    [~, best] = max(corr_mat(i,:) .* (1 - used_true));
    matched_pairs(i) = best;
    used_true(best) = 1;
end

sest_sorted = cell(1, num_components_true);
IFest_sorted = cell(1, num_components_true);
IAest_sorted = cell(1, num_components_true);
for i = 1:num_components_est
    tidx = matched_pairs(i);
    sest_sorted{tidx}  = sest_all{i};
    IFest_sorted{tidx} = IFest_all{i};
    IAest_sorted{tidx} = IAest_all{i};
end

fprintf('\n匹配结果（估计 -> 真实）:\n');
for i = 1:num_components_est
    fprintf('  est %d -> true %d (mean corr = %.4f)\n', i, matched_pairs(i), corr_mat(i, matched_pairs(i)));
end

%% 6) 瞬时相位保持性（Hilbert + 能量掩膜）
num_modes_true = num_components_true;
inst_phase_true = cell(1, num_modes_true);
inst_phase_est  = cell(1, num_modes_true);
phase_err       = cell(1, num_modes_true);
rmse_phase      = nan(num_modes_true, num_channels);

amp_mask_thr = 0.05; % 相对能量门限（相对 true 分量最大值的比例）

for mode = 1:num_modes_true
    if mode <= numel(sest_sorted) && ~isempty(sest_sorted{mode})
        est_sig = sest_sorted{mode};              % [num_channels x N]
    else
        est_sig = nan(num_channels, numel(t));
    end
    true_sig = squeeze(true_components(mode, :, :)); % [num_channels x N]

    inst_phase_true{mode} = zeros(num_channels, numel(t));
    inst_phase_est{mode}  = zeros(num_channels, numel(t));
    phase_err{mode}       = nan(num_channels, numel(t));

    for ch = 1:num_channels
        ht_true = hilbert(true_sig(ch, :));
        ht_est  = hilbert(est_sig(ch, :));

        phi_true = unwrap(angle(ht_true));
        phi_est  = unwrap(angle(ht_est));

        inst_phase_true{mode}(ch, :) = phi_true;
        inst_phase_est{mode}(ch, :)  = phi_est;

        % 能量掩膜：仅在真实分量幅值足够时计算误差
        mag_true = abs(ht_true);
        mask = mag_true > (amp_mask_thr * max(mag_true));
        dphi = angle(exp(1j*(phi_est - phi_true))); % wrap 到 [-pi, pi]
        dphi(~mask) = nan;

        phase_err{mode}(ch, :) = dphi;
        rmse_phase(mode, ch)   = sqrt(mean(dphi(~isnan(dphi)).^2));
    end
end

fprintf('\n相位 RMSE（弧度，掩膜后）：\n');
for mode = 1:num_modes_true
    for ch = 1:num_channels
        if ~isnan(rmse_phase(mode, ch))
            fprintf('  Mode %d, Ch %2d: %.4f rad\n', mode, ch, rmse_phase(mode, ch));
        else
            fprintf('  Mode %d, Ch %2d: N/A\n', mode, ch);
        end
    end
end

%% 7) 可视化：瞬时相位轨迹与误差（可选：只画部分通道以免过密）
plot_ch = 1:3; % 要展示的通道子集
figure('Position',[100 100 1600 900], 'Color','w');
tiledlayout(num_modes_true, 2*numel(plot_ch), 'Padding','compact', 'TileSpacing','compact');

for mode = 1:num_modes_true
    if isempty(inst_phase_est{mode}), continue; end
    for idx = 1:numel(plot_ch)
        ch = plot_ch(idx);

        % 相位轨迹
        nexttile((mode-1)*2*numel(plot_ch) + 2*(idx-1) + 1);
        plot(t, inst_phase_true{mode}(ch, :), 'k', 'LineWidth', 1); hold on;
        plot(t, inst_phase_est{mode}(ch, :), 'r--', 'LineWidth', 1);
        grid on; xlabel('Time (s)'); ylabel('Phase (rad)');
        title(sprintf('Mode %d, Ch %d Phase', mode, ch));
        if mode == 1 && idx == 1, legend('True','AMCMD'); end

        % 相位误差
        nexttile((mode-1)*2*numel(plot_ch) + 2*(idx-1) + 2);
        plot(t, phase_err{mode}(ch, :), 'b', 'LineWidth', 1);
        grid on; xlabel('Time (s)'); ylabel('Phase err (rad)');
        title('Phase Error');
    end
end

%% 8) 可选：FFT 主频相位对比（噪声下仅作参考）
% 目标中心频率
target_freqs = [200, 350, 550, 800];
f_single = (0:floor(N/2)) * SampFreq / N;

fprintf('\nFFT 主频相位对比（仅参考，含噪）：\n');
for mode = 1:num_modes_true
    if isempty(sest_sorted{mode}), continue; end
    target_freq = target_freqs(mode);
    [~, freq_idx] = min(abs(f_single - target_freq));
    fprintf('Mode %d (≈%d Hz):\n', mode, target_freq);
    for ch = 1:num_channels
        % True
        Xt = fft(squeeze(true_components(mode, ch, :)));
        Xt_single = Xt(1:floor(N/2)+1);
        phase_true = angle(Xt_single(freq_idx));
        % Est
        Xe = fft(sest_sorted{mode}(ch,:));
        Xe_single = Xe(1:floor(N/2)+1);
        phase_est = angle(Xe_single(freq_idx));
        pdiff = angdiff(phase_est, phase_true);
        fprintf('  Ch%2d: true=%.2f°, est=%.2f°, diff=%.2f°\n', ch, ...
            rad2deg(phase_true), rad2deg(phase_est), rad2deg(pdiff));
    end
end

fprintf('\n完成。\n');