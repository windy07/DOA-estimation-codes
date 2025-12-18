clc;clear all;close all;

SNR= [-10:2:20];
load RMSEDOA
load CRBDOA


axes('Fontsize',12)
semilogy(SNR,RMSE_sita,SNR,CRB_theta_target,'o',...
   SNR,RMSE_gamma, SNR,CRB_gamma_target,'*',...
  SNR,RMSE_yita, SNR,CRB_eta_target,'s','MarkerSize',9,'LineWidth',1.5);hold on;
xlabel('SNR (dB)');ylabel('RMSE (\circ)');box off;
legend('theta','theta_crb','gamma','gamma_crb','eta','eta_crb');
