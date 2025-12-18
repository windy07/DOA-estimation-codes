clc;
clear all;
close all;
%% Initial Parameters
c2=0.1;
lamuda=1;        %Wavelength
T=20;              %Snapshots
theta=[-20 10]; %Incident Direction
thetatest=[-90:1:90];                %Sampling Grid
M=8;                %Array Number
iterNum=500;      %Iteration Number
Mc=1;               %Monte Carlo
epsilon_min=0.001;     %Threshold
a=0.001;
b=0.001;
rho=0.01;
d=lamuda/2;    %Spacing
SNR_dB=[-10:3:20];
SNR=10.^(SNR_dB/10);
sigma_w2=1;      %Noise Variance
sigma_e2=100*sigma_w2;   %Outlier Variance

thetanum=length(thetatest);%Sampling Number
K = size(theta,2);                   %Source Number
Nsample=length(SNR);
theta_error_sbl=zeros(Nsample,1);

for nNsample=1:Nsample
    estsbl_theta=zeros(Mc,K);
    a_sbl=zeros(Mc,K);
    for trial=1:Mc
        tic
        delta=ones(thetanum,1);
        snr=SNR(nNsample);
        epsilon=1;
        beta=1/sigma_w2;
        gamma=ones(M,T);
        Delta=zeros(thetanum+M,thetanum+M,T);
        sigma=zeros(thetanum+M,thetanum+M,T);
        miu=zeros(thetanum+M,T);
        SIGMA=zeros(thetanum+M,thetanum+M,T);
        yt=zeros(M,T);
        ytn=zeros(1,T);
        sigma_tr=zeros(1,T);
        l=0;
        S_theta=zeros(thetanum,T);
        A = exp(1j*2*pi*d/lamuda*[0:M-1]'*sin(theta*pi/180));
        A_theta = exp(1j*2*pi*d/lamuda*[0:M-1]'*sin(thetatest*pi/180));
        source_amplitude = sqrt(sigma_w2*snr)*ones(K,T);                     %Source Amplitude
        source_wave = sqrt(0.5)*(randn(T,K) + 1j*randn(T,K)); %Source Wave
        SignalVector=source_amplitude.*source_wave.';       %Source Matrix
        NoiseVector=zeros(M,T);
        for k=1:K
            for i=1:thetanum
                if thetatest(i)==theta(k)
                    S_theta(i,:)=SignalVector(k,:);      %Sparse Matrix
                end
            end
        end
        for t=1:T
            NoiseVector(:,t) =sqrt(0.5)*(rd(M,c2,sigma_w2,sigma_e2)+1j*rd(M,c2,sigma_w2,sigma_e2));  %Noise Matrix
        end
        Ytt=A*SignalVector+NoiseVector;
        Yt=A_theta*S_theta+NoiseVector;
        AA =  [A_theta eye(M)];
        
        %% Iteration
        while (l<iterNum) && (epsilon>epsilon_min)
            predelta=delta;
            l=l+1;
            for t=1:T
                Delta(:,:,t) = diag([delta;gamma(:,t)]);
                sigma(:,:,t)=inv(beta*(AA')*AA+inv(Delta(:,:,t)));
                miu(:,t)=beta*sigma(:,:,t)*AA'*Yt(:,t);            %Update mean of W
                SIGMA(:,:,t)=miu(:,t)*miu(:,t)'+sigma(:,:,t);
                yt(:,t)=Yt(:,t)-AA*miu(:,t);
                ytn(t)=norm(yt(:,t),2)^2;
                sigma_tr(t)=trace(AA*sigma(:,:,t)*AA');
            end
            for k=1:thetanum
                SIGMA_k=sum(SIGMA(k,k,:));
                delta(k)=(-T+sqrt(T^2+4*rho*SIGMA_k))/2/rho;
            end
            for m=1:M
                gamma(m,:)=(-1+sqrt(1+4*rho*SIGMA(thetanum+m,thetanum+m,:)))/2/rho;
            end
            beta=(T*M+(a-1))/(b+sum(ytn)+sum(sigma_tr));
            epsilon=norm(delta-predelta,inf)/norm(predelta,inf);
        end
        estsbl_theta(trial,:)=peak_seek(delta,thetatest,K);
        theta_sort=sort(theta);
        for jj=1:K
            a_sbl(trial,jj)=(estsbl_theta(trial,jj)-theta_sort(jj))^2;
        end
        toc
    end
    theta_error_sbl(nNsample)=sqrt(sum(sum(a_sbl))/Mc/K);
end
% for n=1:Trials
%     plot(thetatest,abs(delta(:,n))/max(abs(delta(:,n))))
%     hold on
% end
figure
plot(SNR_dB,theta_error_sbl)