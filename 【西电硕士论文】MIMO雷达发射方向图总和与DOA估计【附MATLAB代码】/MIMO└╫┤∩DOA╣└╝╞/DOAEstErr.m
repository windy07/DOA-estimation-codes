%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%验证新的子空间方法的性能
%本程序用于计算估计均方误差
%2008.09.05 pm 17:00 
 
function errorSum=DOAEstErr(Nt,Nr,doa,rho,Snr,L,monte_carlo)
%  Nt---------发射阵元数
%  Nr---------接收阵元数
%  doa--------目标doa,单位：弧度
%  rho--------相关系数
%  Snr--------信噪比变化范围，如0:2:20;
%  L----------快拍数
%  monte_carlo-蒙特卡洛实验次数
%  errorSum---估计均方误差

lambda=0.03;%波长
dr=0.5*lambda; %接收阵元间距=半波长
%相关系数rho对应的相关矩阵
Cx=zeros(Nt);
for ii=1:Nt-1
    for jj=ii+1:Nt
        Cx(ii,jj)=rho^(jj-ii);
    end
end
Cx=Cx+eye(Nt)+Cx';
% cholesky factorization
A=chol(Cx);%cholesky因子

Ar=exp(j*2*pi*dr*(0:Nr-1)'*sin(doa)/lambda);%接收导向矢量
delta=3*pi/180;
theta=(doa-delta:0.0001:doa+delta);
errorSum=zeros(1,length(Snr));

for mc=1:monte_carlo
    error=zeros(1,length(Snr));
    alpha=abs(randn(Nt,1));%目标散射幅度
    phi=randn(Nt,1);
    alpha=alpha.*exp(j*phi);
    alpha=A'*alpha;
    for n=1:length(Snr)
        SNR=10.^(Snr(n)/20);
        %waveform: hadamard codes
        temp=1;
        for kk=1:ceil(log2(L))
            temp=[temp temp; temp -1*temp]; %#ok<AGROW>
        end;
        waveformSet=temp;
        waveform=(waveformSet(1:Nt, 1:L)+j*waveformSet(Nt+1:2*Nt, 1:L))/sqrt(2);
        %接收信号
        resignal=Ar*alpha.'*waveform;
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
        for ii=1:length(theta)
            aseek=exp(j*2*pi*dr*sin(theta(ii))*(0:Nr-1)'/lambda);
            p0_music(ii)=abs(1/(aseek'*Pn*aseek)); %改进子空间方法
        end
        [peak0,peak_ind0]=max(p0_music);
        error(n)=(theta(peak_ind0)-doa).^2;
    end
    errorSum=errorSum+error;
end
errorSum=errorSum/monte_carlo;
