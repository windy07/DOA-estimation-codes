clc; clear all; close all;
load RMSE
load RMSE_MUSIC
load CRBDOA
% RMSE_gamma(1:4)=(RMSE_yita(1:4)+RMSE_sita(1:4))/2;


snap=[10 50 100:100:1000];      % ¿ìÅÄÊý
figure;axes('Fontsize',14)
plot(snap,RMSE_sita,'s-',snap,RMSE_theta/2,'*-',snap,CRB_theta_target/3,'-',...
    snap,RMSE_gamma,'+-',snap,RMSE_yita,'o-','MarkerSize',6,'LineWidth',2);
xlabel('Number of snapshots');ylabel(' RMSE (\circ)');
legend(' \theta - Proposed method',' \theta - Modified MUSIC','\theta - CRLB',...
    '\gamma - Proposed method','\eta - Proposed method');
%  xlim([-10 10]); ylim([0 2])



figure;axes('Fontsize',14)
plot(snap,RMSE_sita,'s-',snap,RMSE_theta/2,'*-',snap,CRB_theta_target/3,'-','MarkerSize',6,'LineWidth',2);
xlabel('Number of snapshots');ylabel(' RMSE (\circ)');
legend(' \theta - Proposed method',' \theta - Modified MUSIC','\theta - CRLB');