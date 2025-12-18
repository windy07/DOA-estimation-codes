%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%MIMO模型：子空间方法
%不需要估计信源数，且不需要特征分解及信源数相干性的判断
%2008.8.28 am 11:23  MHS
clc;close all;clear all
Nt=2;  %发射阵元数
Nr=10; %接收阵元数
lambda=0.03;%波长
c=3e8;      %光速
dr=0.5*lambda; %接收阵元间距=半波长
monte_carlo=100;
L=100; %快拍数
K=3;   %目标数
Snr=5;%噪声
SNR=10.^(Snr/20);
doa=[-20,0,20]*pi/180;%,目标DOA
Ar=exp(j*2*pi*dr*(0:Nr-1)'*sin(doa)/lambda);%接收导向矢量
%%%发射阵元到目标的时延%%%
tao=2*randn(Nt,K);%[-0.8734 1.4352 -2.6773;-3.1548 -1.9839 2.4355];
At=exp(j*2*pi*c/lambda*tao);
theta=linspace(-pi/2,pi/2,181);

p0_music=zeros(1,length(theta));
p_capon=zeros(1,length(theta));
p1_music=zeros(1,length(theta));
p2_music=zeros(1,length(theta));
for mc=1:monte_carlo

    alpha=abs(randn(Nt,K));%目标散射幅度
    phi=randn(Nt,K);
    alpha=alpha.*exp(j*phi);
    %waveform: hardmard codes(正交波形)
    temp=1;
    for kk=1:ceil(log2(L))
        temp=[temp temp; temp -1*temp]; %#ok<AGROW>
    end
    waveformSet=temp;
    waveform=(waveformSet(1:Nt, 1:L)+j*waveformSet(Nt+1:2*Nt, 1:L))/sqrt(2);

    resignal=zeros(Nr,L);
    for ii=1:K
        resignal=resignal+Ar(:,ii)*(diag(alpha(:,ii))*At(:,ii)).'*waveform;
    end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %%% 色噪声相关矩阵
% Q_struct=zeros(Nr,Nr);
% for row_no=1:Nr
%     for col_no=1:Nr
%         Q_struct(row_no,col_no)=0.9^abs(col_no-row_no)*exp(j*pi/2*(col_no-row_no));
%     end
% end
% %%% 加色噪声
% Noise=Q_struct.^0.5* (randn(Nr, L) +j *randn(Nr, L))/SNR/sqrt(2) ;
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

    Rx_inv=inv(Rx);%capon法
    %%%======music(信源数已知)========%%%
    [Uu,Dd,Vv]=svd(Rx);
    Unn=Uu(:,K+1:end);
    Pn_music=Unn*Unn';
    %%%===============================%%%
    %%%===============================%%%
    [U,D]=eig(Rx);
    d=diag(D);
    %%%%%%%%%%%%%文献[1]方法%%%%%%%%%%%%%
    m=1;
    lam=1./(d.^m);
    Un=U*diag(lam);
    Pn1=Un*Un';
    %%%%%%%%%%%%文献[2]方法%%%%%%%%%%%%%%
    U_1=U(:,1);
    Pn2=U_1*U_1';

    Ps=zeros(Nr);
    %%%============过估计============%%%
    for m=1:2
        R=Rx(:,m:Nr+m-2);%+R1;
        Ps=Ps+R*pinv(R'*R)*R';
    end
    Ps=Ps/2;
    %%%===============================%%%
    Pn=eye(Nr)-Ps;
    
    for ii=1:length(theta)
        aseek=exp(j*2*pi*dr*sin(theta(ii))*(0:Nr-1)'/lambda);
        temp_00(ii)=abs(1/(aseek'*Pn*aseek)); %改进music方法
        temp1_music(ii)=abs(1/(aseek'*Pn1*aseek));%文献[1]方法
        temp2_music(ii)=abs(1/(aseek'*Pn2*aseek));%文献[2]方法
        temp_capon(ii)=1/abs(aseek'*Rx_inv*aseek);%Capon法
%         temp_music(ii)=abs(1/(aseek'*Pn_music*aseek)); %传统music方法
    end
    temp_00=10*log10(temp_00);%/max(temp_00)
    temp_capon=10*log10(temp_capon);%/max(temp_capon)
    temp1_music=10*log10(temp1_music);%/max(temp1_music)
    temp2_music=10*log10(temp2_music);%/max(temp2_music)
    p0_music=p0_music+temp_00;
    p_capon=p_capon+temp_capon;
    p1_music=p1_music+temp1_music;
    p2_music=p2_music+temp2_music;
end
P0_music=p0_music/monte_carlo;
P_capon=p_capon/monte_carlo;
P1_music=p1_music/monte_carlo;
P2_music=p2_music/monte_carlo;

figure
plot(theta*180/pi,P0_music,'r'),hold on
plot(theta*180/pi,P1_music,'b:'),hold on
plot(theta*180/pi,P2_music,'k-.'),hold on
plot(theta*180/pi,P_capon,'k--'),hold on
plot(doa(1)*180/pi,-240:1:30,'k-')
plot(doa(2)*180/pi,-240:1:30,'k-')  
plot(doa(3)*180/pi,-240:1:30,'k-')

xlabel('DOA(\circ)')
ylabel('spectrum/dB')
legend('改进music','文献[1]方法','文献[2]方法','capon法')%'传统music'
title('DOA谱估计')

