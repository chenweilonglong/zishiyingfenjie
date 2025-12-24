
clc; clear; close all;

%% 加载 AMCMD 分解结果
% 需包含：sest_all, IFest_all, k, t, SampFreq, num_channels, d, c, doa (如有)
load('AMCMD_results.mat');
fprintf('已加载 AMCMD 分解结果: %d 个模态\n', k);

%% 参数设置
theta_scan = -90:0.2:90;          % 扫描角度
num_scan   = numel(theta_scan);
snap_len   = 256;                 % 快拍长度（静态/时变统一使用）
snap_step  = 128;                 % 快拍步长
diag_load  = 0.01;                % 对角加载系数 (占 trace(R)/M)

%% 助手函数：构造导向矩阵 (ULA)
steer_mat = @(fc) exp(-1j*2*pi*fc/c * d * (0:num_channels-1)' * sind(theta_scan)); % [M x num_scan]

%% 预分配
DOA_est_CBF   = zeros(k,1);
DOA_est_MVDR  = zeros(k,1);
DOA_est_MUSIC = zeros(k,1);
fc_mode       = zeros(k,1);
P_cbf_all   = zeros(k, num_scan);
P_mvdr_all  = zeros(k, num_scan);
P_music_all = zeros(k, num_scan);

%% 步骤 1：静态（时间平均）DOA 估计
for m = 1:k
    Xreal = sest_all{m};            % [M x N] 时域实信号
    Xcplx = hilbert(Xreal.').';     % 解析信号，保持行=通道
    [Mch, N] = size(Xcplx);

    % 代表频率：参考通道 FFT 主峰
    Nfft  = 2048;
    spec  = abs(fft(Xreal(1,:), Nfft)); spec = spec(1:Nfft/2);
    fax   = (0:numel(spec)-1) * (SampFreq/Nfft);
    [~, pk] = max(spec);
    fc    = fax(pk);
    fc_mode(m) = fc;

    % 逐窗协方差并时间平均
    idx = 1; Rsum = zeros(Mch);
    nwin = 0;
    while idx + snap_len - 1 <= N
        seg = Xcplx(:, idx:idx+snap_len-1);
        R   = (seg * seg') / snap_len;
        Rsum = Rsum + R;
        nwin = nwin + 1;
        idx = idx + snap_step;
    end
    Rhat = Rsum / nwin;
    % 对角加载
    Rhat = Rhat + diag_load * trace(Rhat)/Mch * eye(Mch);

    % 导向矩阵
    scan_a = steer_mat(fc);

    % CBF
    P_cbf = DOA_CBF(scan_a, Rhat);
    [~, id] = max(P_cbf); DOA_est_CBF(m) = theta_scan(id);
    P_cbf_all(m,:) = P_cbf;

    % MVDR
    P_mvdr = DOA_MVDR(scan_a, Rhat);
    [~, id] = max(P_mvdr); DOA_est_MVDR(m) = theta_scan(id);
    P_mvdr_all(m,:) = P_mvdr;

    % MUSIC
    [V,D] = eig(Rhat); [~, ord] = sort(diag(D), 'descend'); U = V(:,ord);
    nsig = 1; % 单模态
    P_mu = DOA_MUSIC(U, nsig, scan_a);
    [~, id] = max(P_mu); DOA_est_MUSIC(m) = theta_scan(id);
    P_music_all(m,:) = P_mu;

    fprintf('模态 %d, fc≈%.1f Hz: CBF=%.1f°, MVDR=%.1f°, MUSIC=%.1f°\n', ...
        m, fc, DOA_est_CBF(m), DOA_est_MVDR(m), DOA_est_MUSIC(m));
end

%% 步骤 2：静态谱绘制
figure('Position',[100 100 1400 800], 'Color','w');
algs = {'CBF','MVDR','MUSIC'};
Ps   = {P_cbf_all, P_mvdr_all, P_music_all};
for a = 1:3
    subplot(2,3,a); hold on;
    for m = 1:k
        plot(theta_scan, 10*log10(Ps{a}(m,:)+eps), 'LineWidth',1.5, ...
             'DisplayName', sprintf('模态%d (%.0f Hz)', m, fc_mode(m)));
    end
    if exist('doa','var')
        arrayfun(@(x) xline(x,'--r','LineWidth',1.2,'HandleVisibility','off'), doa);
    end
    grid on; xlim([min(theta_scan) max(theta_scan)]);
    xlabel('方位角 (°)'); ylabel('谱 (dB)');
    title([algs{a} ' 空间谱']);
    legend('Location','best');
end

subplot(2,3,[4 5 6]);
bw = 0.25; x = 1:k;
bar(x-bw, DOA_est_CBF,  bw, 'FaceColor',[0.2 0.6 0.9]); hold on;
bar(x,     DOA_est_MVDR, bw, 'FaceColor',[0.9 0.6 0.2]);
bar(x+bw, DOA_est_MUSIC, bw, 'FaceColor',[0.3 0.8 0.3]);
if exist('doa','var')
    % 若需要，将模态与真值匹配请替换为你的匹配逻辑
    freq_centers = [200 350 550 800];
    doa_map = [1 25 36 49];
    for m = 1:k
        [~, mi] = min(abs(fc_mode(m)-freq_centers));
        td = doa_map(mi);
        plot([m-0.4 m+0.4],[td td],'r-','LineWidth',2);
        text(m, td+2, sprintf('真 %.0f°', td), 'Color','r', 'HorizontalAlignment','center');
    end
end
grid on; xlim([0.5 k+0.5]);
xlabel('模态'); ylabel('方位角 (°)');
title('DOA 估计对比'); legend('CBF','MVDR','MUSIC','Location','best');

%% 步骤 3：时变 DOA 轨迹（快拍滑窗）
win_len  = snap_len;
win_step = snap_step;
num_win  = floor((size(sest_all{1},2) - win_len)/win_step) + 1;
theta_traj_cbf  = zeros(k, num_win);
theta_traj_mvdr = zeros(k, num_win);
theta_traj_music= zeros(k, num_win);

for m = 1:k
    Xreal = sest_all{m}; %#ok<*NASGU>
end
for m = 1:k
    Xreal = sest_all{m};
    Xcplx = hilbert(Xreal.').';
    % 可选：窗口内更新 fc，也可用全局 fc_mode(m)
    for w = 1:num_win
        st = (w-1)*win_step + 1;
        ed = st + win_len - 1;
        seg = Xcplx(:, st:ed);
        R   = (seg*seg')/win_len;
        R   = R + diag_load * trace(R)/num_channels * eye(num_channels);

        % 局部频率估计（提高时变精度）
        Nfft = 1024;
        spec = abs(fft(Xreal(1, st:ed), Nfft)); spec = spec(1:Nfft/2);
        fax  = (0:numel(spec)-1) * (SampFreq/Nfft);
        [~, pk] = max(spec); fc_loc = fax(pk);

        scan_a = steer_mat(fc_loc);

        P = DOA_CBF(scan_a, R);      [~,id]=max(P); theta_traj_cbf(m,w)=theta_scan(id);
        P = DOA_MVDR(scan_a, R);     [~,id]=max(P); theta_traj_mvdr(m,w)=theta_scan(id);
        [V,D]=eig(R); [~,ord]=sort(diag(D),'descend'); U=V(:,ord);
        P = DOA_MUSIC(U,1,scan_a);   [~,id]=max(P); theta_traj_music(m,w)=theta_scan(id);
    end
end

t_win = linspace(0, t(end), num_win);
colors = lines(k);

% MUSIC 轨迹图
figure('Position',[100 100 1200 600],'Color','w'); hold on;
for m = 1:k
    plot(t_win, theta_traj_music(m,:), 'o-', 'Color', colors(m,:), ...
        'LineWidth', 1.5, 'MarkerSize', 4, 'DisplayName', sprintf('模态%d (%.0f Hz)', m, fc_mode(m)));
end
if exist('doa','var')
    arrayfun(@(x) yline(x,'--','LineWidth',1.2,'Color',[0.5 0.5 0.5]), doa);
end
grid on; xlabel('时间 (s)'); ylabel('方位角 (°)');
title('时变 DOA 轨迹 - MUSIC'); legend('Location','bestoutside'); ylim([min(theta_scan) max(theta_scan)]);

% 三算法对比（分模态）
figure('Position',[80 80 1600 800],'Color','w');
for m = 1:k
    subplot(ceil(k/2),2,m); hold on;
    plot(t_win, theta_traj_cbf(m,:),  'o-','LineWidth',1.2,'DisplayName','CBF');
    plot(t_win, theta_traj_mvdr(m,:), 's-','LineWidth',1.2,'DisplayName','MVDR');
    plot(t_win, theta_traj_music(m,:),'^-','LineWidth',1.2,'DisplayName','MUSIC');
    if exist('doa','var')
        arrayfun(@(x) yline(x,'--r','HandleVisibility','off'), doa);
    end
    grid on; ylim([min(theta_scan) max(theta_scan)]);
    xlabel('时间 (s)'); ylabel('方位角 (°)');
    title(sprintf('模态%d (%.0f Hz)', m, fc_mode(m)));
    legend('Location','best');
end