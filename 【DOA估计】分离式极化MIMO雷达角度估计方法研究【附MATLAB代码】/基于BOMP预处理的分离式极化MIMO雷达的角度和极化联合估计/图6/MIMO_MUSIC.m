%%====清华大学 郑桂妹 zheng-gm@163.com 2017.06.16
%%%分离式极化MIMO雷达的角度和极化联合估计  第一次修回

clc;clear all;close all;
M=4;           %发射天线的个数
N=4;            %接收天线的个数
snap=[10 50 100:100:1000];      % 快拍数
monte=200;     %蒙特卡洛实验次数
a=[0:M-1]';     %发射阵列向量
b=[0:N-1]' ;    %接收阵列向量
c=3e8;
f=300e6;
lamda=c/f;        %波长
dr=lamda ;        %接收的阵元间距
dt=lamda ;        %发射的阵元间距
d1=lamda/2;   %分离交叉偶极子的空间间距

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


% grid_angle=.01;  %% 搜索的角度间隔，单位为度
% angle_grid=[(min(sita)*180/pi-5):grid_angle:(max(sita)*180/pi+5)]/180*pi;  %% 俯仰稀疏角度的格子
% % angle_grid=[0:grid_angle:180]/180*pi;  %% 俯仰稀疏角度的格子
% theta_len = length(angle_grid);                 %角度参量搜索长度
%

SNR=[0];    %信噪比
for ii=1:monte
    ii
    noise=(randn(2*M*N,max(snap))+j*randn(2*M*N,max(snap)))/sqrt(2);
    s=exp(j*rand(P,max(snap))*2*pi);  %接收信号
    for kk=1:length(snap)
        %% 极化mimo雷达BOMP估计
        x=10^(SNR/10)*A*s(:,1:snap(kk))+noise(:,1:snap(kk));   %接收信号
        R_x=x*x'/snap(kk);     %协方差矩阵
  
        [EVec, EVal] = eig(R_x);
        [EVal, Indx] = sort(diag(EVal).');
        Es = EVec(:,Indx(2*M*N-P+1:2*M*N));
        En = EVec(:,Indx(1:2*M*N-P));
        inter=0.01;%%%%%搜索间隔 单位 度
        theta0=(0:inter:40)*pi/180;
        f_2d_muxic=zeros(length(theta0),1);
        for ii1=1:length(theta0)
            
            
            a_t0=exp(-j*2*pi/lamda*dt*a*sin(theta0(ii1)));  %发射导向矢量
            a_r0=exp(-j*2*pi/lamda*dr*b*sin(theta0(ii1)));   %接收导向矢量
            a_s0=exp(-j*2*pi/lamda*d1*sin(theta0(ii1)));  %%空间相移因子
            v0=[0 -1;a_s0 0];  %极化导向矢量
            A_mimo0=[kron(a_r0,a_t0)];   %MIMO雷达的导向矢量
            B=[kron(A_mimo0,v0)];  %极化MIMO雷达的导向矢量
            phi_n=B'*En*En'*B;
            [v_t D_t]=eig(phi_n);
            D_t=diag(D_t);
            min_eigvalue=min(abs(D_t));
            f_2d_muxic(ii1)=1/min_eigvalue;
        end
        % figure
        % plot(theta0*180/pi, f_2d_muxic)
        
        PS_index=f_2d_muxic(2:end)-f_2d_muxic(1:end-1);
        PS_index1=zeros(size(f_2d_muxic));
        PS_index1(find( PS_index>0))=1;
        PS_index2= PS_index1(2:end)- PS_index1(1:end-1);
        PS_Index=find(PS_index2==-1);
        
        
        
        aaa=find(max(f_2d_muxic(PS_Index)));
        PS_Index111(1)= PS_Index(aaa);%%%第一个幅值最大的目标
        PS_Index(aaa)=[];
        bbb=find(max(f_2d_muxic(PS_Index))); %%%第二个幅值最大的目标
        PS_Index111(2)= PS_Index(bbb);
        
        
        fine_est_theta=PS_Index111*inter+min(theta0*180/pi);
        
        fine_mean_err_theta(ii,kk,:)=abs(fine_est_theta-(sita*180/pi)).^2;
        
        
        
        
    end
  
end
  RMSE_theta=mean(squeeze(sqrt(mean(fine_mean_err_theta))),2);
  
  
  figure
  
  semilogy(snap,RMSE_theta)
  
  save RMSE_MUSIC RMSE_theta
 