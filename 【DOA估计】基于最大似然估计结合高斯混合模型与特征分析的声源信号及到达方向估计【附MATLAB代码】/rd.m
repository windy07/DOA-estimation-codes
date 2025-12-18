function y_out = rd(M,c2,sigma_w2,sigma_e2)
%本函数产生n个指定概率分布的随机数，本例中的
%概率密度函数为f(x)=0.9/sqrt(2*pi)*exp(-abs(x)^2/2+0.1/sqrt(2*pi*100)*exp(-abs(x)^2/2/100)
min=-5000;% 概率密度区间的左边界
max=5000; %概率密度区间的右边界
uper=1/(pi-2);%概率密度函数的上确界
%rand('state',0);sum(100*clock)
for k=1:M
    x1= min + (max-min).*rand(1);
    x2=uper*rand(1);
    x3=(1-c2)/sqrt(2*pi*sigma_w2)*exp(-abs(x1)^2/2/sigma_w2)+c2/sqrt(2*pi*sigma_e2)*exp(-abs(x1)^2/2/sigma_e2); %此处为指定的概率密度函数f(x)的位置
    a(M)=x3;
    while x2>x3
        x1= min + (max-min).*rand(1);
        x2=uper*rand(1);
        %     x3=(1-x1*x1)/(1+x1*x1)/(pi-2);
        x3=(1-c2)/sqrt(2*pi*sigma_w2)*exp(-abs(x1)^2/2/sigma_w2)+c2/sqrt(2*pi*sigma_e2)*exp(-abs(x1)^2/2/sigma_e2);
    end
    y_out(k)=x1;
end
end

