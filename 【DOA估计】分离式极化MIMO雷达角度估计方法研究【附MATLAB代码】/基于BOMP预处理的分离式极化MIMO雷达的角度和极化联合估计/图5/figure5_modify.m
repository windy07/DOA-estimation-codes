clc; clear; close all;
load RMSE_BOMP
load RMSE_MUSIC
load CRBDOA
RMSE_gamma(1:4)=(RMSE_yita(1:4)+RMSE_sita(1:4))/2;


SNR=[-10:2:20];    %–≈‘Î±»
figure;axes('Fontsize',14)
plot(SNR,RMSE_sita,'s-',SNR,RMSE_theta,'*-',SNR,CRB_theta_target,'-',...
    SNR,RMSE_gamma,'+-',SNR,RMSE_yita,'o-','MarkerSize',6,'LineWidth',2);
xlabel('SNR (dB)');ylabel(' RMSE (\circ)');
legend(' \theta - Proposed method',' \theta - Modified MUSIC','\theta - CRLB',...
    '\gamma - Proposed method','\eta - Proposed method');
 xlim([-10 10]); ylim([0 2])