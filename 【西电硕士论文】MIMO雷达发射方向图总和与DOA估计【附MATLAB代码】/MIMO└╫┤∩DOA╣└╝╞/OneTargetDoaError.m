%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%提出一种新的子空间方法
%不需要估计信源数，且不需要特征分解及信源数相干性的判断
%本程序用于画随SNR变化的角度估计误差曲线
%2008.09.05 pm 17:00  
close all;clear all;clc;
Nt=2;  %发射阵元数
Nr=10; %接收阵元数
lambda=0.03;%波长
c=3e8;      %光速
dr=0.5*lambda; %接收阵元间距=半波长

monte_carlo=1000;
Snr=-5:5:20;
error0Sum=zeros(1,length(Snr));
error1Sum=zeros(1,length(Snr));
error2Sum=zeros(1,length(Snr));
error3Sum=zeros(1,length(Snr));
L=80;%快拍数
K=1;  %目标数

doa=0*pi/180;%目标doa
Ar=exp(j*2*pi*dr*(0:Nr-1)'*sin(doa)/lambda);%接收导向矢量
%%%发射阵元到目标的时延%%%
% tao=[-2.644;2.7368];%2*randn(Nt,K);
% At=exp(j*2*pi*c/lambda*tao);
delta=3*pi/180;
theta=doa-delta:0.0001:doa+delta;

for mc=1:monte_carlo
    error0=zeros(1,length(Snr));
    error1=zeros(1,length(Snr));
    error2=zeros(1,length(Snr));
    error3=zeros(1,length(Snr));
    
    alpha=abs(randn(Nt,K));%目标散射幅度
    phi=randn(Nt,K);
    alpha=alpha.*exp(j*phi);
    for n=1:length(Snr)
        SNR=10.^(Snr(n)/20);

        %waveform: hardmard codes
        temp=1;
        for kk=1:ceil(log2(L))
            temp=[temp temp; temp -1*temp]; %#ok<AGROW>
        end;
        waveformSet=temp;
        waveform=(waveformSet(1:Nt, 1:L)+j*waveformSet(Nt+1:2*Nt, 1:L))/sqrt(2);
        resignal=zeros(Nr,L);
        for ii=1:K
            resignal=resignal+Ar(:,ii)*(alpha(:,ii)).'*waveform;
        end
        %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
        % 白色噪声
        Noise=1/SNR*(randn(Nr,L)+j*randn(Nr,L));
        X=resignal+Noise;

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

        Rx_inv=pinv(Rx);%capon法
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
            R=Rx(:,m:Nr+m-2);
            Ps=Ps+R*pinv(R'*R)*R';
        end
        Ps=Ps/2;
        %%%===============================%%%
        Pn=eye(Nr)-Ps;
        
        p0_music=zeros(1,length(theta));
        p1_music=zeros(1,length(theta));
        p2_music=zeros(1,length(theta));
        p_capon=zeros(1,length(theta));
        for ii=1:length(theta)
            aseek=exp(j*2*pi*dr*sin(theta(ii))*(0:Nr-1)'/lambda);
            p0_music(ii)=abs(1/(aseek'*Pn*aseek)); %改进music方法
            p1_music(ii)=abs(1/(aseek'*Pn1*aseek));%文献[1]方法
            p2_music(ii)=abs(1/(aseek'*Pn2*aseek));%文献[2]方法
            p_capon(ii)=abs(1/(aseek'*Rx_inv*aseek));%Capon法
%             p0_music(ii)=abs(1/(aseek'*Pn_music*aseek)); %传统music方法
        end
        [peak0,peak_ind0]=max(p0_music);
        [peak1,peak_ind1]=max(p1_music);
        [peak2,peak_ind2]=max(p2_music);
        [peak3,peak_ind3]=max(p_capon);
        error0(n)=(theta(peak_ind0)-doa).^2;
        error1(n)=(theta(peak_ind1)-doa).^2;
        error2(n)=(theta(peak_ind2)-doa).^2;
        error3(n)=(theta(peak_ind3)-doa).^2;
    end
    error0Sum=error0Sum+error0;
    error1Sum=error1Sum+error1;
    error2Sum=error2Sum+error2;
    error3Sum=error3Sum+error3;
end
error0Sum=error0Sum/monte_carlo;
error1Sum=error1Sum/monte_carlo;
error2Sum=error2Sum/monte_carlo;
error3Sum=error3Sum/monte_carlo;

figure
semilogy(Snr,abs(error0Sum),'r-*',...
         Snr,abs(error1Sum),'^-',...
         Snr,abs(error2Sum),'p-',...
         Snr,abs(error3Sum),'d:')
xlabel('SNR/dB')
ylabel('估计均方误差MSE')
legend('本文方法','文献[1]方法','文献[2]方法','capon法')
grid on
axis([min(Snr) max(Snr) 0.0000 0.01])
title('单目标DOA估计')
