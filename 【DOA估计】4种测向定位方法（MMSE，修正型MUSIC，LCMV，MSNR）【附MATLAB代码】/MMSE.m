clc;
close all;
clear all;
imag=sqrt(-1);
M=8;%辅助天线数目
d_lambda=0.5;%阵元间距
dd = 0:(M-1) ;
theta0=0;%来波方向
theta1=25;%干扰方向
L=512;%采样单元数
s=zeros(M,512); %预划分一个区域
for ii=1:L
    amp0=1*randn(1);%信号的幅度随机产生，保证信号之间是不相关的
    amp1=200*randn(1);
ampn=1;   
 
%jam(:,ii)=amp1*exp(imag*2*pi*d_lambda*sin(theta1*pi/180)*[0:M-1]')+ampn*(randn(M,1)+imag*randn(M,1)); %干扰+噪声 

s(:,ii)=amp0*exp(imag*2*pi*d_lambda*dd'*sin(theta0*pi/180))+amp1*exp(imag*2*pi*d_lambda*dd'*sin(theta1*pi/180))+ampn*(randn(M,1)+imag*randn(M,1));%接收信号（信号+干扰+噪声）

s0(:,ii)=amp0*exp(imag*2*pi*d_lambda*dd'*sin(theta0*pi/180));
end
% Rx=1/L*jam*jam';
Rx=1/L*s*s';
r_xd=1/L*s*s0';
Wopt=pinv(Rx)*r_xd;
% delta=s0-(s-Wopt'*jam);
% delta1=abs(mean(delta.^2)-(mean(delta)).^2);
theta=linspace(-pi/2,pi/2,181);
for jj=1:length(theta)
    a=exp(imag*2*pi*d_lambda*sin(theta(jj))*[0:M-1]');
    f(:,jj)=Wopt'*a;
end
F=20*log10(abs(f)/max(max(abs(f))));
figure(1)
plot(theta*180/pi,F);
grid on;
hold on;
plot(theta0,-80:0,'.');
plot(theta1,-80:0,'.');
xlabel('DOA(degree)');
ylabel('Beam pattern/dB');
title('MMSE准则下的方向图');
axis([-90 90 -80 0]);