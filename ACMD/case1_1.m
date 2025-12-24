clc
clear
close all

% 1. 数据加载与预处理
[data, fs_orig_raw]= audioread('D:\Desktop\DATA\DeepShip-main\Tug\49.wav');
data=data(:,1);
L=length(data);
t=(1:L)/fs_orig_raw;
figure%原始音频
plot(t,data);
title('输入信号波形图')

data_st=fs_orig_raw*input('请输入预分析数据起始点(单位为秒)   ');%分析数据起始点
data_len= fs_orig_raw*input('请输入预分析数据长度(单位为秒)   ') ;%分析数据长度,以采频为单位
dat=data(data_st+1:data_st+data_len);%截取预分析的数据段
dat=dat-mean(dat);

% --- START: 原始信号全频带侦察代码 ---
disp('*** 正在进行原始信号全频带侦察... ***');
L_orig = length(dat); fs_orig = fs_orig_raw;
f_orig = linspace(0, 1, floor(L_orig/2)) * (fs_orig / 2);
fft_orig = abs(fft(dat)) / L_orig * 2;
fft_orig_plot = fft_orig(1:floor(L_orig/2));
figure; plot(f_orig, fft_orig_plot);
title(sprintf('输入信号的全频带频谱 (fs = %d Hz)', fs_orig), 'FontSize', 14);
xlabel('Frequency (Hz)', 'FontSize', 12); ylabel('Amplitude', 'FontSize', 12);
grid on; xlim([0, fs_orig/2]);
[~, max_idx] = max(fft_orig_plot); max_freq = f_orig(max_idx);
fprintf('原始采样率: %d Hz\n', fs_orig);
fprintf('分析带宽 (奈奎斯特频率): %.1f Hz\n', fs_orig/2);
fprintf('信号能量最强的频率点位于: %.2f Hz\n', max_freq);
disp('请观察此图，判断信号能量集中处。');
disp('如果不是，您可能需要调整后续的降采样率。');
disp('*** 侦察结束。按任意键继续运行主程序... ***');
pause;
% --- END: 原始信号全频带侦察代码 ---

% 2. 降采样并添加噪声
fs = 5000; % 设定目标采样率
dat1=resample(dat,fs,fs_orig);
L=length(dat1);
t=(1:L)/fs;

dat1 = awgn(dat1,-5,'measured'); % 添加噪声

figure%截取并预处理后的分析片段
plot(t,dat1);
xlabel('Time/s','FontSize',12,'FontName','Times New Roman');
ylabel('Amplitude','FontSize',12,'FontName','Times New Roman');
title('截取、降采样并加噪后的信号时域波形')
set(gca,'FontSize',12); set(gca,'linewidth',1);

f_full=linspace(0,1,floor(L/2))*fs/2;
fft_data=abs(fft(dat1))/L*2;
figure%分析片段的频谱图
plot(f_full,fft_data(1:floor(L/2)));
xlabel('Freq/Hz','FontSize',12,'FontName','Times New Roman');
ylabel('Amplitude','FontSize',12,'FontName','Times New Roman');
title('加噪信号的频谱图')
set(gca,'FontSize',12); set(gca,'linewidth',1); xlim([0,1000]);

daten=abs(hilbert(dat1));
daten=daten-mean(daten);
daten=abs(fft(daten))/L*2;
figure%	绘制分析片段的调制频率（包络谱）
plot(f_full(f_full<=200),daten(1:length(f_full(f_full<=200)))); % 优化绘图以匹配xlim
xlabel('Freq/Hz','FontSize',12,'FontName','Times New Roman');
ylabel('Amplitude','FontSize',12,'FontName','Times New Roman');
xlim([0,200]);
title('加噪信号的包络谱')


% 3. NLM 降噪
PatchHW=100; P = 1000; lambda = 0.001; % 确认使用更合理的lambda值
[Sig,~]= NLM_1dDarbon(dat1,lambda,P,PatchHW);
Sig=Sig(PatchHW+2 : end-PatchHW); % 采用更健壮的方式去除边界
L_sig=length(Sig);
t_sig = (1:L_sig)/fs;
f_sig = linspace(0, 1, floor(L_sig/2)) * fs/2;

figure % NLM去噪后的时域波形
plot(t_sig, Sig);
xlabel('Time/s','FontSize',12,'FontName','Times New Roman'); 
ylabel('Amplitude','FontSize',12,'FontName','Times New Roman');
title('NLM降噪后的信号时域波形')
set(gca,'FontSize',12); set(gca,'linewidth',1);

fft_data_sig=abs(fft(Sig))/L_sig*2;
figure%NLM去噪后的频谱图
plot(f_sig,fft_data_sig(1:floor(L_sig/2)));
title('NLM降噪后的信号频谱')
xlabel('Freq/Hz','FontSize',12,'FontName','Times New Roman');
ylabel('Amplitude','FontSize',12,'FontName','Times New Roman');
set(gca,'FontSize',12); set(gca,'linewidth',1); xlim([0,1000]);


% 4. ACMD 分解
k=15;
subbands=zeros(L_sig,k); 
datre=zeros(L_sig,1);

alpha0 = 1e-6; beta = 1e-9; delta = 20; tol = 1e-8;

Sig11 = Sig; % 将降噪后的信号备份，用于对比和EEMD
Sig_residual = Sig; 
num_decomposed = 0; 
for i=1:k
    [TFSpec,f_stft] = STFT(Sig_residual,fs,1024,100);
    index1 = findridges(TFSpec,delta);
    if isempty(index1)
        disp(['在第 ' num2str(i) ' 次迭代中未找到脊线，分解停止。']);
        break;
    end
    iniIF1 = curvesmooth(f_stft(index1),beta);
    [~, ~, sest1] = ACMD(Sig_residual,fs,iniIF1,alpha0,beta,tol);
    sest1=sest1';

    if length(sest1) ~= L_sig
       sest1 = interp1(linspace(0,1,length(sest1)), sest1, linspace(0,1,L_sig), 'linear', 'extrap');
    end

    subbands(:,i)=sest1;
    Sig_residual=Sig_residual-sest1;
    datre=datre+sest1;
    num_decomposed = i;
    
    ac_matrix=corrcoef(Sig11, datre);
    ac = ac_matrix(1,2);
    if ac>=0.6
        disp(['分解在第 ' num2str(i) ' 个模态后停止，相关系数达到 ' num2str(ac)]);
        break
    end
end
if num_decomposed > 0
    subbands = subbands(:, 1:num_decomposed);
else
    error('ACMD未能分解出任何模态。请检查信号或ACMD参数。');
end


% 5. SK 自动筛选与结果可视化
disp('====================================================');
disp('*** 开始计算ACMD各模态的峭度值... ***');
sk_values = zeros(num_decomposed, 1);
for i = 1:num_decomposed
    sk_values(i) = kurt(subbands(:,i), 'kurt2');
end
[max_sk, best_mode_index] = max(sk_values);
target_mode = subbands(:, best_mode_index);
disp('*** 峭度计算完成！***');
fprintf('\n>>> 结论：峭度值最大的模态是 【模态 %d】，其峭度值为 %.4f <<<\n\n', best_mode_index, max_sk);

figure; % 峭度值条形图
bar(1:num_decomposed, sk_values, 0.6); hold on;
plot(best_mode_index, max_sk, 'r*', 'MarkerSize', 12, 'LineWidth', 2); hold off;
title('ACMD各模态的峭度值 (SK筛选过程)', 'FontSize', 14);
xlabel('模态序号', 'FontSize', 12,'FontName','Times New Roman');
ylabel('峭度值', 'FontSize', 12,'FontName','Times New Roman');
legend('各模态峭度值', '峭度最大模态', 'Location', 'best');
set(gca,'FontSize',12, 'linewidth', 1); grid on; xticks(1:num_decomposed);

figure; % 最终诊断结果图
uh_target = abs(hilbert(target_mode));
uh_target = uh_target - mean(uh_target);
env_spec_target = abs(fft(uh_target))/L_sig*2;
plot(f_sig, env_spec_target(1:floor(L_sig/2)));
title(['【最终诊断结果】峭度最大模态 ' num2str(best_mode_index) ' 的包络谱'], 'FontSize', 16, 'FontWeight', 'bold');
xlabel('Freq/Hz','FontSize',12,'FontName','Times New Roman');
ylabel('Amplitude','FontSize',12,'FontName','Times New Roman');
xlim([0,200]); set(gca,'FontSize',12); grid on;
disp('*** 自动筛选与分析结束。***');
disp('====================================================');


% 6. EEMD 对比分析 (符合论文逻辑)
disp('*** 正在进行EEMD对比分析... ***');
Nstd=0.2;NE=100;
allmode=eemd(Sig11,Nstd,NE); % 使用备份的降噪信号Sig11进行平行对比
allmode=allmode';
figure%EEMD 模态 Hilbert 包络谱
for i=1:min(6, size(allmode,1))
    uh_temp=abs(hilbert(allmode(i,:)));
    uh_temp=uh_temp-mean(uh_temp);
    uh_spec=abs(fft(uh_temp))/L_sig*2;
    subplot(6,1,i)
    plot(f_sig,uh_spec(1:floor(L_sig/2)));
    xlabel('Freq/Hz','FontSize',12,'FontName','Times New Roman');
    ylabel('Amplitude','FontSize',12,'FontName','Times New Roman');
    xlim([0,200]);
end
sgtitle('EEMD分解后各模态的包络谱 (平行对比)')


% 7. Fast Kurtogram 对比分析
disp('*** 正在进行快速谱峭度图对比分析... ***');
figure;
Fast_Kurtogram2(dat1,4,fs); 
title('原始加噪信号的快速谱峭度图');
xlabel('Freq (Hz)', 'FontSize', 12,'FontName','Times New Roman');
ylabel('分解层级', 'FontSize', 12,'FontName','Times New Roman');
xlim([0,1000]);