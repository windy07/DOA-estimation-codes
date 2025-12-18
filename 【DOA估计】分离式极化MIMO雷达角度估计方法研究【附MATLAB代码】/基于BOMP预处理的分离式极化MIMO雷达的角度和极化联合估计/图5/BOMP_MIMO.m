%%====清华大学 郑桂妹 zheng-gm@163.com 2016.11.08
%%%分离式极化MIMO雷达的角度和极化联合估计

clc;clear;close all;
j=sqrt(-1);
M=4;           %发射天线的个数
N=4;            %接收天线的个数
snap=100;      % 快拍数
monte=100;     %蒙特卡洛实验次数
a=[0:M-1]';     %发射阵列向量
b=[0:N-1]' ;    %接收阵列向量
c=3e8;
f=300e6;
lamda=c/f;        %波长
dr=lamda ;        %接收的阵元间距
dt=lamda ;        %发射的阵元间距
d1=lamda/2;       %分离交叉偶极子的空间间距

P=2;          %信号源数目
sita=[10 30]*pi/180;gamma=[45 45]*pi/180;yita=[-90 90]*pi/180;%目标参数
a_t=exp(-j*2*pi/lamda*dt*a*sin(sita));  %发射导向矢量
a_r=exp(-j*2*pi/lamda*dr*b*sin(sita));   %接收导向矢量
a_s=exp(-j*2*pi/lamda*d1*sin(sita));  %%空间相移因子
v=[-cos(gamma);a_s.*sin(gamma).*cos(sita).*exp(j*yita)];  %极化导向矢量
A_mimo=[kron(a_r(:,1),a_t(:,1)) kron(a_r(:,2),a_t(:,2)) ];   %MIMO雷达的导向矢量
A=[kron(A_mimo(:,1),v(:,1)) kron(A_mimo(:,2),v(:,2)) ];  %极化MIMO雷达的导向矢量

s=exp(j*rand(P,snap)*2*pi);  %接收信号
tic

%% 构造字典矩阵
grid_angle=0.01;  %% 搜索的角度间隔，单位为度
angle_grid=[(min(sita)*180/pi-5):grid_angle:(max(sita)*180/pi+5)]/180*pi;  %% 俯仰稀疏角度的格子
% angle_grid=[0:grid_angle:180]/180*pi;  %% 俯仰稀疏角度的格子
theta_len = length(angle_grid);                 %角度参量搜索长度

Ae=zeros(4*M^2*N^2,4*theta_len);
for ii=1:theta_len
    a_t_AA=exp(-j*2*pi/lamda*dt*a*sin(angle_grid(ii)));  %发射导向矢量
    a_r_AA=exp(-j*2*pi/lamda*dr*b*sin(angle_grid(ii)));   %接收导向矢量
    a_s_AA=exp(-j*2*pi/lamda*d1*sin(angle_grid(ii)));  %%空间相移因子
    v_AA=[0,-1;a_s_AA*cos(angle_grid(ii)), 0];  %极化导向矢量
    A_mimo_AA=kron(a_r_AA,a_t_AA);   %MIMO雷达的导向矢量
    A_AA=kron(A_mimo_AA,v_AA) ;  %极化MIMO雷达的导向矢量
    Ae(:,4*(ii-1)+1:4*(ii-1)+4)=kron(conj(A_AA),A_AA);
end


%% 字典构造完毕

SNR=[-10:2:20];    %信噪比
for ii=1:monte
    ii
    noise=(randn(2*M*N,snap)+j*randn(2*M*N,snap))/sqrt(2);
    for kk=1:length(SNR)
        %% 极化mimo雷达BOMP估计
        x=10^(SNR(kk)/10)*A*s+noise;   %接收信号
        R_x=x*x'/snap;     %协方差矩阵
        zz=R_x(:);  %矢量化
        NN=4*length(angle_grid);
        
        sa=BOMP(zz,Ae,P,4);
        
        %%======寻找角度估计值和计算极化参数估计值
        
%         figure;axes('Fontsize',14)
%         plot(abs(sa),'b.')
        
        index_mm=find(sa~=0);
        
        index_mm1=index_mm(find(mod(index_mm,4)==0))/4;
        
        est_sita1=angle_grid(1)*180/pi+(index_mm1-1)*grid_angle;%接收角
        
        for llk=1:P
            ss=sa(index_mm(4*(llk-1)+1:4*llk));
            est_gamma1(llk,ii)=(atan(abs(ss(1)/ss(2)))*180/pi+atan(abs(ss(3)/ss(4)))*180/pi)/2; %接收极化角1
            est_yita1(llk,ii)=(angle(ss(3))*180/pi-angle(ss(2))*180/pi)/2;  %接收极化角2
        end
        
        est_sita(:,ii,kk)=sort(est_sita1);
        mean_err_sita(:,ii,kk)=abs(sort(est_sita1)-sort(sita*180/pi).').^2;
        
  
        mean_err_gamma(:,ii,kk)=abs(sort(est_gamma1(:,ii))-sort(gamma*180/pi).').^2;
        
   
        mean_err_yita(:,ii,kk)=abs(sort(est_yita1(:,ii))-sort(yita*180/pi).').^2;
        
        
    end
end
%% 极化mimo
RMSE_sita=sqrt(sum(mean_err_sita,2)/monte); 
RMSE_sita=mean(squeeze(RMSE_sita));
RMSE_gamma=sqrt(sum(mean_err_gamma,2))/monte;
RMSE_gamma=mean(squeeze(RMSE_gamma));
RMSE_yita=sqrt(sum(mean_err_yita,2))/monte;
RMSE_yita=mean(squeeze(RMSE_yita));


%%
figure;axes('Fontsize',14)
semilogy(SNR,RMSE_sita,'bs-',SNR,RMSE_gamma,'r+-',...
SNR,RMSE_yita,'mo-','MarkerSize',6,'LineWidth',2);
xlabel('SNR (dB)');ylabel(' RMSE (\circ)');
legend(' \theta','\gamma','\eta');
RMSE_sita
% figure;axes('Fontsize',14)
% semilogy(SNR,RMSE_gamma_yita1(1,:),'r+-','MarkerSize',6,'LineWidth',2);
% xlabel('SNR (dB)');ylabel('\gamma RMSE (\circ)');legend('极化MIMO');

toc

save RMSE_BOMP RMSE_sita RMSE_gamma RMSE_yita

