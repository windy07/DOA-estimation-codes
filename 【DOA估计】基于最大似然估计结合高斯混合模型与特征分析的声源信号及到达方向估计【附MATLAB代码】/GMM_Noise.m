tic
clc;
clear all;
close all;
%% Initial Parameters
c2=0.1;
lamuda=1;        %Wavelength
T=500;              %Snapshots
theta=[-6 0 6]; %Incident Direction
thetatest=[-90:2:90];                %Sampling Grid
M=10;                %Array Number
iterNum=1000;      %Iteration Number
epsilon_min=0.001;     %Threshold
a=0.001;
b=0.001;
rho=0.01;
d=lamuda/2;    %Spacing
thetanum=length(thetatest);%Sampling Number
K = size(theta,2);                   %Source Number
Trials=3;
SNR_dB=10;
SNR=10.^(SNR_dB/10);
sigma_w2=1;      %Noise Variance
sigma_e2=100*sigma_w2;   %Outlier Variance
delta=ones(thetanum,Trials);
for n=1:Trials
    epsilon=1;
    beta=1/sigma_w2;
    gamma=ones(M,T);
    
    S_theta=zeros(thetanum,T);
    A_theta = exp(1j*2*pi*d/lamuda*[0:M-1]'*sin(thetatest*pi/180));
    source_amplitude = sqrt(0.5*sigma_w2*SNR)*ones(K,T);                     %Source Amplitude
    source_wave = randn(T,K) + 1j*randn(T,K); %Source Wave
    SignalVector=source_amplitude.*source_wave.';       %Source Matrix
    EVector=zeros(M,T);
    NoiseVector=zeros(M,T);
    for k=1:K
        for i=1:thetanum
            if thetatest(i)==theta(k)
                S_theta(i,:)=SignalVector(k,:);      %Sparse Matrix
            end
        end
    end
    for t=1:T
        NoiseVector(:,t) = rd(M,c2,sigma_w2,sigma_e2)+1j*rd(M,c2,sigma_w2,sigma_e2);  %Noise Matrix
    end
    Yt=A_theta*S_theta+NoiseVector;
    AA =  [A_theta eye(M)];
    
    %% Iteration
    % SIGMA_k=zeros(thetanum,T);
    Delta=zeros(thetanum+M,thetanum+M,T);
    sigma=zeros(thetanum+M,thetanum+M,T);
    miu=zeros(thetanum+M,T);
    SIGMA=zeros(thetanum+M,thetanum+M,T);
    yt=zeros(M,T);
    ytn=zeros(1,T);
    sigma_tr=zeros(1,T);
    l=0;
    
    while epsilon>epsilon_min
        predelta=delta(:,n);
        l=l+1;
        for t=1:T
            Delta(:,:,t) = diag([delta(:,n);gamma(:,t)]);
            sigma(:,:,t)=inv(beta*(AA')*AA+inv(Delta(:,:,t)));
            miu(:,t)=beta*sigma(:,:,t)*AA'*Yt(:,t);            %Update mean of W
            SIGMA(:,:,t)=miu(:,t)*miu(:,t)'+sigma(:,:,t);
            yt(:,t)=Yt(:,t)-AA*miu(:,t);
            ytn(t)=norm(yt(:,t),2)^2;
            sigma_tr(t)=trace(AA*sigma(:,:,t)*AA');
        end
        for k=1:thetanum
            SIGMA_k=0;
            for t=1:T
                SIGMA_k=SIGMA_k+SIGMA(k,k,t);
            end
            delta(k,n)=(-T+sqrt(T^2+4*rho*SIGMA_k))/2/rho;
        end
        for m=1:M
            for t=1:T
                gamma(m,t)=(-1+sqrt(1+4*rho*SIGMA(thetanum+m,thetanum+m,t)))/2/rho;
            end
        end
        beta=(T*M+(a-1))/(b+sum(ytn)+sum(sigma_tr));
        epsilon=norm(delta(:,n)-predelta,2)/norm(predelta,2);
    end
end
for n=1:Trials
    plot(thetatest,abs(delta(:,n))/max(abs(delta(:,n))))
    hold on
end
for k=1:K
    line([theta(k) theta(k)],[0 1],'linestyle','--');
end
xlabel('DOA(degree)')
ylabel('Normalized Power')
legend('c_2=0.1')
title('Bayes-Optimal Algorithm£¨GMM£©')
toc