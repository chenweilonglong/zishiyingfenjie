function [Max,MaxVec,UP] = findev(Sig)
%%%%%%%%% Extract local maximum points and positions %%%%%%%%%
MaxVec = find(diff(diff(Sig) > 0) < 0); % Points where the second derivative is negative.
MaxVec = MaxVec+1;  
Max = Sig(MaxVec); 
L = length(Sig);
%%%% Determine the end points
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
for i = 1:us-1
    UP(MaxVec(i):MaxVec(i+1)) = Max(i);
end
UP(1:MaxVec(1)) = Max(1);
UP(MaxVec(end):L) = Max(end);
end