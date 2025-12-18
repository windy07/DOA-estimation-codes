clear all;
clc;
p=2;  %入射信号数目
M=8;  %阵元个数
fc=1e9;  %入射信号中频为1G
DOA=[-20,40]/180*pi;  %信号入射DOA
fs=3*fc;  %采样频率
N=512;  %采样个数
snr=10;  %信噪比
T=1/fs;  %采样时间间隔
c=3e8;  %波速
d=c/fc*0.5;  %阵元间距
t=0:T:(N-1)*T;  %采样时间区间
s1=sqrt(2)*cos(2*pi*fc*t);
s2=2*s1;
s3=sqrt(2)*cos(2*pi*(fc+5e8)*t);
ss=[s1;s2;s3];
s=ss(1:p,:);
%%%%%%%%计算阵列流形矩阵A
A=zeros(M,p);
for k=1:p
    for kk=1:M
        A(kk,k)=exp(-j*2*pi*fc*(kk-1)*d*sin(DOA(k))/c);
        B(M-kk+1,p-k+1)=A(kk,k);
    end
end
%%%%%%%%阵列接收数据,计算总的协方差矩阵
y=A*s;
y=awgn(y,snr);
R1=y*y'/N;
x=conj(B*s);
x=awgn(x,snr);
R2=x*x'/N;
R=(R1+R2)/2;
%%%%%%%%计算噪声子空间
[v,dd]=eig(R1);
if(dd(1,1)>dd(2,2))
    Un=v(:,p+1:M);
else
    Un=v(:,1:(M-p));
end
do=-90:90;
pu=zeros(1,length(do));
kg=1;
for k=-90:90
    a=zeros(M,1);
    for kk=1:M     %计算M根天线上的增益
        a(kk,1)=exp(-j*2*pi*fc*(kk-1)*d*sin(k/180*pi)/c);
    end
    pu(1,kg)=1/(a'*Un*Un'*a);
    kg=kg+1;
end
plot(do,10*log10(abs(pu)),':b','linewidth',1);
hold on;
%%%%%%%%%%计算噪声子空间
[v,dd]=eig(R);
if(dd(1,1)>dd(2,2))
    Un=v(:,p+1:M);
else
    Un=v(:,1:(M-p));
end
do=-90:90;
pu=zeros(1,length(do));
kg=1;
for k=-90:90
    a=zeros(M,1);
    for kk=1:M     %计算M根天线上的增益
        a(kk,1)=exp(-j*2*pi*fc*(kk-1)*d*sin(k/180*pi)/c);
    end
    pu(1,kg)=1/(a'*Un*Un'*a);
    kg=kg+1;
end
plot(do,pu,'-*r','linewidth',1);
grid on;
title('MUSIC测向');
xlabel('波达方向');
ylabel('MUSIC谱');
disp('MUSIC测向结果:');
legend('music算法','mmusic算法')
for k=1:p
    [k1,k2]=max(pu);
    DOA_guji(k)=(k2-1)-90;
    pu(k2)=0;
end
DOA_guji
