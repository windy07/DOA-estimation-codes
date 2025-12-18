%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%MIMO模型：子空间方法(相干/非相干源皆可）
%不需要已知信源数，且不需要特征分解
%2008.8.28 am 11:23  MHS
clc;close all;clear all
Nt=2;  %发射阵元数
Nr=10; %接收阵元数
lambda=0.03;%波长
c=3e8;      %光速
dr=0.5*lambda; %接收阵元间距=半波长
monte_carlo=100;
L=100; %快拍数
K=4;   %目标数
Snr=5; %信噪比：dB
SNR=10.^(Snr/20);
doa=[-20,-10,10,20]*pi/180;%,目标DOA
Ar=exp(j*2*pi*dr*(0:Nr-1)'*sin(doa)/lambda);%接收导向矢量
%waveform: hardmard codes(发射正交波形)
temp=1;
for kk=1:ceil(log2(L))
    temp=[temp temp; temp -1*temp]; %#ok<AGROW>
end
waveformSet=temp;
waveform=(waveformSet(1:Nt, 1:L)+j*waveformSet(Nt+1:2*Nt, 1:L))/sqrt(2);
%%%发射阵元到目标的时延%%%
tao=2*randn(Nt,K);%[-0.8734 1.4352 -2.6773 2.236;-3.1548 -1.9839 2.4355 -1.8854];
At=exp(j*2*pi*c/lambda*tao);

theta=linspace(-pi/2,pi/2,181);%扫描区域
p=zeros(1,length(theta));

for mc=1:monte_carlo
    %非相干情况
    alpha=abs(randn(Nt,K));%目标散射幅度
    phi=randn(Nt,K);%随机相位
    alpha=alpha.*exp(j*phi);
    %相干情况(目标对各阵元的散射系数相同)
%     alpha1=abs(randn(1,K));
%     NN=ones(Nt,1);
%     alpha=kron(NN,alpha1).*exp(j*randn(Nt,K));%
    
    resignal=zeros(Nr,L);
    for ii=1:K
        resignal=resignal+Ar(:,ii)*(diag(alpha(:,ii))*At(:,ii)).'*waveform;
    end
%     %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%     %%% 色噪声相关矩阵
%     Q_struct=zeros(Nr,Nr);
%     for row_no=1:Nr
%         for col_no=1:Nr
%             Q_struct(row_no,col_no)=0.9^abs(col_no-row_no)*exp(j*pi/2*(col_no-row_no));
%         end
%     end
%     %%% 加色噪声
%     Noise=Q_struct.^0.5* (randn(Nr, L) +j *randn(Nr, L))/SNR/sqrt(2) ;
    %%% 加白噪声
    Noise=1/sqrt(2)*(randn(Nr,L)+j*randn(Nr,L));
    %接收信号数据
    X=SNR*resignal+Noise;
    %%%匹配滤波
    Xp=X*waveform';
    Rx=zeros(Nr,Nr);
    for ii=1:Nt
        Rx=Rx+Xp(:,ii)*Xp(:,ii)';
    end
    Rx=Rx/Nt;

    %%%==========平滑处理==========%%%
    J=eye(Nr);
    J=fliplr(J);
    Rb=J*conj(Rx)*J;
    Rx=(Rx+Rb)/2;

    Ps=zeros(Nr);
    %%%============过估计============%%%
    for m=1:2
        R=Rx(:,m:Nr+m-2);%+R1;
        Ps=Ps+R*pinv(R'*R)*R';
    end
    Ps=Ps/2;
    %%%===============================%%%
    Pn=eye(Nr)-Ps;
    temp_00=zeros(1,length(theta));
    for ii=1:length(theta)
        aseek=exp(j*2*pi*dr*sin(theta(ii))*(0:Nr-1)'/lambda);
        temp_00(ii)=abs(1/(aseek'*Pn*aseek)); %改进方法
    end
%     temp_00=10*log10(temp_00/max(temp_00));%
    p=p+temp_00;
end
P=p/monte_carlo;
P=10*log10(P/max(P));
figure
plot(theta*180/pi,P),grid on
% plot(doa(1)*180/pi,-35:0.2:0,'r-')
% plot(doa(2)*180/pi,-35:0.2:0,'r-')  
% plot(doa(3)*180/pi,-35:0.2:0,'r-')
% plot(doa(4)*180/pi,-35:0.2:0,'r-')
xlabel('扫描区域(\circ)')
ylabel('spectrum/dB')
title('非相干源DOA估计')
% title('相干源DOA估计')
