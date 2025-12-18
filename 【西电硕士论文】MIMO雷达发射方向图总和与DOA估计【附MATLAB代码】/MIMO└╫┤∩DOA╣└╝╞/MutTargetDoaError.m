%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%多目标情况下的估计误差
%本程序用于画随SNR变化的角度估计误差曲线
%2008.10.20 pm 21:00  MHS
clc;close all;clear all
Nt=2;  %发射阵元数
Nr=10; %接收阵元数
lambda=0.03;%波长
c=3e8;      %光速
dr=0.5*lambda; %接收阵元间距=半波长
L=80;%快拍数
K=3;  %目标数
monte_carlo=200;
Snr=-5:5:20;

error0Sum=zeros(K,length(Snr));
error1Sum=zeros(K,length(Snr));
error2Sum=zeros(K,length(Snr));
error3Sum=zeros(K,length(Snr));

doa=[-10,5,15]*pi/180;%目标doa
Ar=exp(j*2*pi*dr*(0:Nr-1)'*sin(doa)/lambda);%接收导向矢量
%%%发射阵元到目标的时延%%%
% tao=[1.5091 -2.3899 -2.0407;4.9256 1.1615 1.0412];%2*randn(Nt,K);
% At=exp(j*2*pi*c/lambda*tao);

theta=(-12*pi/180:0.0001:17*pi/180);%扫描区域

for mc=1:monte_carlo
    error0=zeros(K,length(Snr));
    error1=zeros(K,length(Snr));
    error2=zeros(K,length(Snr));
    error3=zeros(K,length(Snr));
    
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
%         [Uu,Dd,Vv]=svd(Rx);
%         Unn=Uu(:,K+1:end);
%         Pn_music=Unn*Unn';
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
        %--------------寻找峰值并排序---------------%
        [peak0,peak_ind0]=FindLocalPeak(p0_music);%
        [peak1,peak_ind1]=FindLocalPeak(p1_music);
        [peak2,peak_ind2]=FindLocalPeak(p2_music);
        [peak3,peak_ind3]=FindLocalPeak(p_capon);
        %-------提取目标doa-------%
        if length(peak0)<K,break,end
        if length(peak1)<K,break,end
        if length(peak2)<K,break,end
        if length(peak3)<K,break,end
        doa_ind0=theta(peak_ind0(1:K));%------------------------------%
        doa_ind1=theta(peak_ind1(1:K));% 程序有可能某次实验找不到四个峰 %
        doa_ind2=theta(peak_ind2(1:K));% 而出错，多跑几次即可          %
        doa_ind3=theta(peak_ind3(1:K));%------------------------------%
        %------doa排序-------%%
        doa0=sort(doa_ind0);
        doa1=sort(doa_ind1);
        doa2=sort(doa_ind2);
        doa3=sort(doa_ind3);
        %------求各角度均方误差------%
        error0(:,n)=((doa0-doa).^2)';
        error1(:,n)=((doa1-doa).^2)';
        error2(:,n)=((doa2-doa).^2)';
        error3(:,n)=((doa3-doa).^2)';
    end
    error0Sum=error0Sum+error0;
    error1Sum=error1Sum+error1;
    error2Sum=error2Sum+error2;
    error3Sum=error3Sum+error3;
end
error0Sum=(error0Sum/monte_carlo);
error1Sum=(error1Sum/monte_carlo);
error2Sum=(error2Sum/monte_carlo);
error3Sum=(error3Sum/monte_carlo);

for ii=1:K
    figure(ii)
    semilogy(Snr,abs(error0Sum(ii,:)),'r-*',...
            Snr,abs(error1Sum(ii,:)),'^-',...
            Snr,abs(error2Sum(ii,:)),'p-',...
            Snr,abs(error3Sum(ii,:)),'d:')
    xlabel('SNR/dB')
    ylabel('角度估计误差(\circ)')
    legend('本文方法','文献[31]方法','文献[32]方法','capon法')
    grid on
    axis([min(Snr) max(Snr) 0.0000 1])
    title('DOA估计')
end
