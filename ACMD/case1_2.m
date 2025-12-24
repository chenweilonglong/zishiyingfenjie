clc
clear
close all

[data, fs]= audioread('D:\Desktop\DATA\DeepShip-main\Tug\49.wav');
data=data(:,1);
L=length(data);
t=(1:L)/fs;
figure%原始音频
title('输入信号波形图')
plot(t,data);
data_st=fs*input('请输入预分析数据起始点(单位为秒)   ');%分析数据起始点
data_len= fs*input('请输入预分析数据长度(单位为秒)   ') ;%分析数据长度,以采频为单位
dat=data(data_st+1:data_st+data_len);%截取预分析的数据段
dat=dat-mean(dat);

% --- START: 原始信号全频带侦察代码 ---
disp('*** 正在进行原始信号全频带侦察... ***');
L_orig = length(dat); fs_orig = fs;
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

dat1=resample(dat,5000,fs);
L=length(dat1);
t=(1:L)/5000;
fs=5000;
dat1 = awgn(dat1,-5,'measured');

figure%截取并预处理后的分析片段
plot(t,dat1);
xlabel('Time/s','FontSize',12,'FontName','Times New Roman');
ylabel('Amplitude','FontSize',12,'FontName','Times New Roman');
title('截取、降采样并加噪后的信号时域波形')
set(gca,'FontSize',12)
set(gca,'linewidth',1);

f=linspace(0,1,L/2)*fs/2;
fft_data=abs(fft(dat1))/L*2;
figure%分析片段的频谱图
plot(f,fft_data(1:L/2));
xlabel('Freq/Hz','FontSize',12,'FontName','Times New Roman');
ylabel('Amplitude','FontSize',12,'FontName','Times New Roman');
title('加噪信号的频谱图')
set(gca,'FontSize',12)
set(gca,'linewidth',1);xlim([0,1000]);

daten=abs(hilbert(dat1));
daten=daten-mean(daten);
daten=abs(fft(daten))/L*2;
figure%	绘制分析片段的调制频率（包络谱）
plot(f,daten(1:L/2));
xlabel('Freq/Hz','FontSize',12,'FontName','Times New Roman');
ylabel('Amplitude','FontSize',12,'FontName','Times New Roman');
xlim([0,100]);
title('加噪信号的包络谱')

PatchHW=100; 
P = 1000; 
lambda = 0.001;
[Sig,~]= NLM_1dDarbon(dat1,lambda,P,PatchHW);
% Sig = dat1; % 之前的代码中有这一行，它会覆盖掉NLM的降噪结果。
             % 想跳过降噪，请取消注释。
Sig=Sig(102:9900);
L=length(Sig);
t=(1:L)/fs; %  t=(1:L)/2000; 采样率应为fs=5000。已修正。
f=linspace(0,1,L/2)*fs/2;

figure % NLM去噪后的时域波形
plot(t, Sig); % 使用正确的时间轴变量
% 修正 X 轴标签
xlabel('Time/s','FontSize',12,'FontName','Times New Roman'); 
ylabel('Amplitude','FontSize',12,'FontName','Times New Roman');
set(gca,'FontSize',12)
set(gca,'linewidth',1);

fft_data=abs(fft(Sig))/L*2;
figure%NLM去噪后的频谱图
plot(f,fft_data(1:L/2));
title('NLM降噪后的信号频谱')
xlabel('Freq/Hz','FontSize',12,'FontName','Times New Roman');
ylabel('Amplitude','FontSize',12,'FontName','Times New Roman');
set(gca,'FontSize',12)
set(gca,'linewidth',1);
xlim([0,1000]);

k=15;
% 长度硬编码与上面的L=length(Sig)不一致，可能导致错误。
% 将它修正为基于变量L，以确保代码的健壮性。
subbands=zeros(L,k); 
datre=zeros(L,1);

alpha0 = 1e-6; beta = 1e-9; delta = 20; tol = 1e-8;

Sig11=Sig;
Sig_residual = Sig; % 使用一个新变量进行迭代
num_decomposed = 0; % 用于记录实际分解出的模态数
for i=1:k
    % f在STFT函数中有输出，会覆盖外面的f变量。
    % 将其改为f_stft，避免变量覆盖。
    [TFSpec,f_stft] = STFT(Sig_residual,fs,1024,100);
    index1 = findridges(TFSpec,delta);
    if isempty(index1)
        disp(['在第 ' num2str(i) ' 次迭代中未找到脊线，分解停止。']);
        break;
    end
    iniIF1 = curvesmooth(f_stft(index1),beta);
    [~, ~, sest1] = ACMD(Sig_residual,fs,iniIF1,alpha0,beta,tol);
    sest1=sest1';

    % 确保长度一致，避免矩阵维度错误
    if length(sest1) ~= L
       sest1 = interp1(linspace(0,1,length(sest1)), sest1, linspace(0,1,L), 'linear', 'extrap');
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
% 裁剪subbands矩阵以匹配实际分解的数量
if num_decomposed > 0
    subbands = subbands(:, 1:num_decomposed);
else
    error('ACMD未能分解出任何模态。请检查信号或ACMD参数。');
end


% --- START: 按照你的要求，原封不动地添加新代码块 ---
% --- 该代码块计算并报告峭度最大的模态，并绘制其独立的结果图 ---

disp('====================================================');
disp('*** 开始计算ACMD各模态的峭度值... ***');

sk_values = zeros(num_decomposed, 1);
for i = 1:num_decomposed
    % 调用 kurt.m 函数计算峭度
    sk_values(i) = kurt(subbands(:,i), 'kurt2');
end

% 找到峭度值最大的模态及其索引
[max_sk, best_mode_index] = max(sk_values);
target_mode = subbands(:, best_mode_index);

disp('*** 峭度计算完成！***');
fprintf('\n>>> 结论：峭度值最大的模态是 【模态 %d】，其峭度值为 %.4f <<<\n\n', best_mode_index, max_sk);

% 1. 绘制所有模态的峭度值条形图 (用于展示筛选过程)
figure;
bar(1:num_decomposed, sk_values, 0.6);
hold on;
plot(best_mode_index, max_sk, 'r*', 'MarkerSize', 12, 'LineWidth', 2);
hold off;
title('ACMD各模态的峭度值 (SK筛选过程)', 'FontSize', 14);
xlabel('模态序号', 'FontSize', 12,'FontName','Times New Roman');
ylabel('峭度值', 'FontSize', 12,'FontName','Times New Roman');
legend('各模态峭度值', '峭度最大模态', 'Location', 'best');
set(gca,'FontSize',12, 'linewidth', 1);
grid on;
xticks(1:num_decomposed);

% 2. 绘制峭度最大模态的包络谱 (独立的最终结果图)
figure
f_plot=linspace(0,1,floor(L/2))*fs/2;
uh_target = hilbert(target_mode);
uh_target = abs(uh_target);
uh_target = uh_target - mean(uh_target);
env_spec_target = abs(fft(uh_target))/L*2;
plot(f_plot, env_spec_target(1:floor(L/2)));
title(['【最终诊断结果】峭度最大模态 ' num2str(best_mode_index) ' 的包络谱'], 'FontSize', 16, 'FontWeight', 'bold');
xlabel('Freq/Hz','FontSize',12,'FontName','Times New Roman');
ylabel('Amplitude','FontSize',12,'FontName','Times New Roman');
xlim([0,200]);
set(gca,'FontSize',12)
grid on;

disp('*** 自动筛选与分析结束。请查看新生成的峭度条形图和最终诊断结果图。***');
disp('====================================================');

% --- END: 新增代码块结束 ---

figure%ACMD分解出的各模态的频谱 （叠加绘制10个模态的频谱）
for i=1:min(10, num_decomposed) % 使用min确保不会因模态数少于10而出错
    f=linspace(0,1,L/2)*fs/2;
    fft_data=abs(fft(subbands(:,i)))/L*2;
    plot(f,fft_data(1:L/2));
    hold on;
end
hold off;
title('ACMD分解后各模态的频谱图')
xlabel('Freq/Hz','FontSize',12,'FontName','Times New Roman');
ylabel('Amplitude','FontSize',12,'FontName','Times New Roman');
set(gca,'FontSize',12)
xlim([0,600]);

figure%ACMD分解出的各模态的频谱图 (分图)
for i=1:min(9, num_decomposed)
    fft_data=abs(fft(subbands(:,i)))/L*2;
    subplot(9,1,i);
    plot(f,fft_data(1:L/2));
    set(gca,'FontSize',10)
end
xlabel('Freq/Hz','FontSize',12,'FontName','Times New Roman');
ylabel('Amplitude','FontSize',12,'FontName','Times New Roman');
sgtitle('ACMD分解后各模态的频谱图 (分图)')

figure%ACMD 子带 Hilbert 包络谱
for i=1:min(6, num_decomposed)
    uh_temp=hilbert(subbands(:,i));
    uh_temp=abs(uh_temp);
    uh_temp=uh_temp-mean(uh_temp);
    uh_spec=abs(fft(uh_temp))/L*2;
    a=uh_spec(1:L/2);
    subplot(6,1,i)
    plot(f,a);
    xlabel('Freq/Hz','FontSize',12,'FontName','Times New Roman');
    ylabel('Amplitude','FontSize',12,'FontName','Times New Roman');
    xlim([0,200]);
end
sgtitle('ACMD分解后各模态的包络谱')


Nstd=0.2;NE=100;
allmode=eemd(Sig11,Nstd,NE); 
allmode=allmode';
f=linspace(0,1,L/2)*fs/2;
figure%EEMD分解出的各模态的频谱图
for i=1:min(6, size(allmode,1))
    a=abs(fft(allmode(i,:)))/L*2;
    a=a(1:L/2);
    subplot(6,1,i)
    plot(f,a);
    xlabel('Freq/Hz','FontSize',12,'FontName','Times New Roman');
    ylabel('Amplitude','FontSize',12,'FontName','Times New Roman');
end
sgtitle('EEMD分解后各模态的频谱图')

figure%EEMD 模态 Hilbert 包络谱
for i=1:min(6, size(allmode,1))
    uh_temp=hilbert(allmode(i,:));
    uh_temp=abs(uh_temp);
    uh_temp=uh_temp-mean(uh_temp);
    uh_spec=abs(fft(uh_temp))/L*2;
    a=uh_spec(1:L/2);
    subplot(6,1,i)
    plot(f,a);
    xlabel('Freq/Hz','FontSize',12,'FontName','Times New Roman');
    ylabel('Amplitude','FontSize',12,'FontName','Times New Roman');
    xlim([0,200]);
end
sgtitle('EEMD分解后各模态的包络谱')

% 采样率前面设置为5000，已修正
c = Fast_Kurtogram2(dat1,4,fs,1,1); 
title('原始加噪信号的快速谱峭度图');
xlabel('Freq (Hz)', 'FontSize', 12,'FontName','Times New Roman');
ylabel('Amplitude', 'FontSize', 12,'FontName','Times New Roman');
xlim([0,1000]);%分析片段的谱峭度诊断图