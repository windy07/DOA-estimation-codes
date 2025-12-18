% 2012-04-20, 西安电子科技大学雷达信号处理国家重点实验室 郑桂妹博士 Email: gmzheng@stu.xidian.edu.cn
%%%%  Estimating the DOA and the Polarization of a Polynomial-Phase Signal Using a Single Polarized Vector-Sensor
clc;close all;clear all;

format short;
k=1;   %信号
theta1=53*pi/180;phi1=42*pi/180;gamma1=45*pi/180;eta1=90*pi/180;   %信号1参数
snap=100;%  快拍
t=1:snap ;%采样时间
monte=200;% 实验次数
SNR=[-10:5:50];   %信号比
c=3e8;    % 波长
% ====== 以下是产生多项式相位信号 ====== %
p=1;                 % 信源数
fs=20.0e+3;       % 采样率
t=[0:snap-1]/fs; % 采样时间
s=exp(j*(0.05+0.1*t+0.13*t.^2+0.23*t.^3+0.29*t.^4));    %%%随机幅度4阶多项式信号   该算法只要知道信号的阶数就可以做
%  s=exp(j*(0.05+0.1*t));    %%%随机幅度4阶多项式信号   该算法只要知道信号的阶数就可以做

a=[sin(gamma1)*cos(theta1)*cos(phi1)*exp(j*eta1)-cos(gamma1)*sin(phi1);...
    sin(gamma1)*cos(theta1)*sin(phi1)*exp(j*eta1)+cos(gamma1)*cos(phi1);...
    -sin(gamma1)*sin(theta1)*exp(j*eta1);...
    -cos(gamma1)*cos(theta1)*cos(phi1)-sin(gamma1)*sin(phi1)*exp(j*eta1);...
    -cos(gamma1)*cos(theta1)*sin(phi1)+sin(gamma1)*cos(phi1)*exp(j*eta1);...
    cos(gamma1)*sin(theta1)];
p=[sin(theta1)*cos(phi1) sin(theta1)*sin(phi1)  cos(theta1)]; %传播矢量
g=[ sin(gamma1)*exp(j*eta1); cos(gamma1)];
%%%% 接收信号模型对应文章中的公式（4）
for ii=1:monte
    noise=(randn(6,snap)+j*randn(6,snap))/sqrt(2);
    for kk=1:length(SNR)
        x_4=a*s+(10^(-SNR(kk)/20))*noise;
        %%3阶差分方程
        for i=1:6
        x_3_1(i,:)=x_4(i,:).*conj(x_4(1,:));
        x_3_2(i,:)=x_4(i,:).*conj(x_4(2,:));
        x_3_3(i,:)=x_4(i,:).*conj(x_4(3,:));
        x_3_4(i,:)=x_4(i,:).*conj(x_4(4,:));
        x_3_5(i,:)=x_4(i,:).*conj(x_4(5,:));
        x_3_6(i,:)=x_4(i,:).*conj(x_4(6,:));
        end
        x_3=x_3_1-x_3_2+x_3_3-x_3_4+x_3_5-x_3_6;
        
        for i=1:6
            x_2_1(i,:)=x_3(i,:).*conj(x_3(1,:));
            x_2_2(i,:)=x_3(i,:).*conj(x_3(2,:));
            x_2_3(i,:)=x_3(i,:).*conj(x_3(3,:));
            x_2_4(i,:)=x_3(i,:).*conj(x_3(4,:));
            x_2_5(i,:)=x_3(i,:).*conj(x_3(5,:));
            x_2_6(i,:)=x_3(i,:).*conj(x_3(6,:));
        end
        x_2=x_2_1-x_2_2+x_2_3-x_2_4+x_2_5-x_2_6;

        for i=1:6
            x_1_1(i,:)=x_2(i,:).*conj(x_2(1,:));
            x_1_2(i,:)=x_2(i,:).*conj(x_2(2,:));
            x_1_3(i,:)=x_2(i,:).*conj(x_2(3,:));
            x_1_4(i,:)=x_2(i,:).*conj(x_2(4,:));
            x_1_5(i,:)=x_2(i,:).*conj(x_2(5,:));
            x_1_6(i,:)=x_2(i,:).*conj(x_2(6,:));
        end
        x_1=x_1_1-x_1_2+x_1_3-x_1_4+x_1_5-x_1_6;
        
        
        %%% 协方差矩阵
        R_x=[x_1(:,1:end-1);x_1(:,2:end)]*[x_1(:,1:end-1);x_1(:,2:end)]';
        [V,D]=eig(R_x);       %eigenvalue decomposition
        [D,index]=sort(diag(D).');
        es=V(:,index(end)); % signal subspace
        rou=pinv(es(1:6))*es(7:12);  %%% 相移因子
        est_a=es(1:6)+es(7:12)/rou;  %%%%% 估计导向矢量

        %%%% 叉乘算法
        p(1) = est_a(2)*conj(est_a(6))- est_a(3)*conj(est_a(5));
        p(2) = est_a(3)*conj(est_a(4))- est_a(1)*conj(est_a(6));
        p(3) = est_a(1)*conj(est_a(5))- est_a(2)*conj(est_a(4));
        u =real(p/norm(p));
        est_theta=atan2(sqrt(u(1)^2+u(2)^2),u(3));
        est_phi=atan(u(2)/u(1));
%         est_PHI=[cos(est_theta)*cos(est_phi) -sin(est_phi);...
%             cos(est_theta)*sin(est_phi) cos(est_phi);...
%             -sin(est_theta) 0;...
%              -sin(est_phi) -cos(est_theta)*cos(est_phi);...
%             cos(est_phi) -cos(est_theta)*sin(est_phi);...
%             0 sin(est_theta)];
%         est_g=pinv(est_PHI)*est_a;
%          est_gamma=atan(abs(est_g(1)/est_g(2)))*180/pi;
%         est_eta=angle(est_g(1)/est_g(2))*180/pi;
est_gamma=atan(abs(est_a(3)/est_a(6)))*180/pi;
est_eta=angle(-est_a(3)/est_a(6))*180/pi;

        mean_err_theta(ii,kk)=abs((est_theta*180/pi)-(theta1*180/pi)).^2;
        mean_err_phi(ii,kk)=abs((est_phi*180/pi)-(phi1*180/pi)).^2;
        mean_err_gamma(ii,kk)=abs((est_gamma)-(gamma1*180/pi)).^2;
        mean_err_eta(ii,kk)=abs((est_eta)-(eta1*180/pi)).^2;
    end
end

RMSE_theta=sqrt(sum(mean_err_theta)/monte);
RMSE_phi=sqrt(sum(mean_err_phi)/monte);
RMSE_gamma=sqrt(sum(mean_err_gamma)/monte);
RMSE_eta=sqrt(sum(mean_err_eta)/monte);



theta=theta1;phi=phi1;gamma=gamma1;eta=eta1;
%%%%克拉美罗界CRB

CRB_theta=sqrt((10.^(-SNR/10))/(snap)*((sin(gamma)*cos(gamma))^2)/...
    (2*((cos(phi))^2+2*(sin(eta)*sin(phi))^2)*(sin(gamma)*cos(gamma))^2+(4*(cos(gamma))^2-1)*(sin(phi)*sin(eta))^2))*180/pi;
CRB_phi=sqrt((10.^(-SNR/10))/(2*snap))*180/pi;
CRB_gamma=sqrt((10.^(-SNR/10))/(4*snap))*((2*((sin(phi))^2+1)*(sin(gamma))^2*(cos(gamma))^2+(4*(cos(gamma))^2-1)*(sin(phi))^2*(sin(eta))^2)/...
    (2*((cos(phi))^2+2*(sin(eta)*sin(phi))^2)*(sin(gamma)*cos(gamma))^2+(4*(cos(gamma))^2-1)*(sin(phi)*sin(eta))^2))*180/pi;
CRB_eta=sqrt((10.^(-SNR/10))/(2*snap))*(((cos(phi))^2+8*(sin(phi))^2*(cos(gamma))^2*(sin(eta))^2)/...
    (2*((cos(phi))^2+2*(sin(eta)*sin(phi))^2)*(sin(gamma)*cos(gamma))^2+(4*(cos(gamma))^2-1)*(sin(phi)*sin(eta))^2))*180/pi;



figure;axes('Fontsize',14)
semilogy(SNR,RMSE_theta,'*-',SNR,CRB_theta,'MarkerSize',9,'LineWidth',1.5);hold on;
xlabel('SNR (dB)');ylabel('RMSE (\circ)');grid on;box off;
legend('方位角','方位角CRB');

figure;axes('Fontsize',14)
semilogy(SNR,RMSE_phi,'s-',SNR,CRB_phi,'MarkerSize',9,'LineWidth',1.5);hold on;
xlabel('SNR (dB)');ylabel('RMSE (\circ)');grid on;box off;
legend('俯仰角','俯仰角CRB');

figure;axes('Fontsize',14)
semilogy(SNR,RMSE_gamma,'o-',SNR,CRB_gamma,'MarkerSize',9,'LineWidth',1.5);hold on;
xlabel('SNR (dB)');ylabel('RMSE (\circ)');grid on;box off;
legend('极化辅角','极化辅角CRB');

figure;axes('Fontsize',14)
semilogy(SNR,RMSE_eta,'+-',SNR,CRB_eta,'MarkerSize',9,'LineWidth',1.5);hold on;
xlabel('SNR (dB)');ylabel('RMSE (\circ)');grid on;box off;
legend('极化相位差','极化相位差CRB');

save xin_yuan RMSE_theta RMSE_phi RMSE_gamma RMSE_eta







