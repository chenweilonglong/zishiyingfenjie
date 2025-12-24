function [ASpec fbin] = TFspec(IFmulti,IAmulti,band)
% Construct an adaptive time-frequency spectrum (ATFS) using the estimated IAs and IFs 
% 使用估计的瞬时幅值(IA)和瞬时频率(IF)构建自适应时频谱(ATFS)
% band = [min max] denotes the frequency range (from min to max) shown in the ATFS  
% band = [min max] 表示ATFS中显示的频率范围（从min到max）
% IFmulti: estimated instantaneous frequency (IF) time series for all the signal modes; each row of IFmulti corresponds to the IF of each mode 
% IFmulti: 所有信号模态的估计瞬时频率(IF)时间序列；IFmulti的每一行对应每个模态的IF
% IAmulti: estimated instantaneous amplitude (IA) time series for all the signal modes; each row of IAmulti corresponds to the IA of each mode 
% IAmulti: 所有信号模态的估计瞬时幅值(IA)时间序列；IAmulti的每一行对应每个模态的IA
frnum = 1024; %the number of the frequency bins  % 频率仓的数量
fbin = linspace(band(1),band(2),frnum);
num = size(IFmulti,1); % the number of the signal modes % 信号模态的数量
N = size(IFmulti,2); %length of the signal % 信号的长度
ASpec = zeros(frnum,N);
delta = floor(frnum*0.1e-2);%
for kk = 1:num
    temp = zeros(frnum,N);
    for ii = 1:N
        [~,index] = min(abs(fbin - IFmulti(kk,ii)));
        lindex = max(index-delta,1);
        rindex = min(index+delta,frnum);
        temp(lindex:rindex,ii) = IAmulti(kk,ii);
    end
    ASpec = ASpec + temp;
end
        
    