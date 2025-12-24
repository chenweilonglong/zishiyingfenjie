function theta = arccos(g)
%%%%%%%%% Inverse cosine operation %%%%%%%%%
[~,s] = size(g);
f1 = g;
temp = 0;
theta=0.5/pi*acos(f1);
for i = 3:s
    if sign(g(i)-g(i-1)) ~= sign(g(i-1)-g(i-2))
        temp = theta(i-1);
    end
    if g(i)-g(i-1) > 0
        f1(i) = -g(i);
    else
        f1(i) = g(i);
    end
    theta(i) = 0.5/pi*acos(f1(i)) + temp;
end