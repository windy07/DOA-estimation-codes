%本程序用于画估计均方误差曲线和CRB
%运行本程序需调用函数DOAEstErr
%XiDian University,MHS,2008.11.20

close all;clear all;clc;
Nt=4;%发射阵元数
Nr=6;%接收阵元数
DOA=0*pi/180;%
rho=[0 0.3 0.6 1-1e-8];
Snr=0:4:20;
SNR=10.^(Snr/20);
sigma2=1./SNR/2;%噪声功率
snap=80;%快拍数
montcalo=20;

MSE1=DOAEstErr(Nt,Nr,DOA,rho(1),Snr,snap,montcalo);
MSE2=DOAEstErr(Nt,Nr,DOA,rho(2),Snr,snap,montcalo);
MSE3=DOAEstErr(Nt,Nr,DOA,rho(3),Snr,snap,montcalo);
MSE4=DOAEstErr(Nt,Nr,DOA,rho(4),Snr,snap,montcalo);
%------------------ACRB------------------%
var1=6/(snap*pi^2*(cos(DOA))^2*(Nr^2-1));
var2=sigma2*Nt/(Nr*(Nt-1));
var3=(sigma2).^2*Nt^2/(Nr^2*(Nt-1)*(Nt-2));
ACRB=var1*(var2+var3);

figure
semilogy(Snr,abs(MSE1),'k-*',...
         Snr,abs(MSE2),'^-',...
         Snr,abs(MSE3),'o-',...
         Snr,abs(MSE4),'p-',...
         Snr,abs(ACRB),'d-')
xlabel('SNR/dB')
ylabel('估计均方误差MSE')
legend('\rho=0','\rho=0.2','\rho=0.8','\rho=1','CRB')
grid on
axis([min(Snr) max(Snr) 0.000001 0.001])
title('单目标DOA估计')