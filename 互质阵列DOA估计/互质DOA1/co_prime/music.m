clc;
clear all;
close all;

%%% 初始化
c=3e8;
f=3e8;
lamda=f/c;
d=lamda/2;

M=5;
N=200;
DOA=[-40,-20,0,20,40];
K=length(DOA);
fn=[3e3,4e3,5e3,6e3,7e3];
fs=2e4;
SNR=35;
T_vecter=(1:N)/fs;

%%%构造A,S
for k1=1:K
    A(:,k1)=exp(-1j*2*pi*(0:M-1).'*d*sind(DOA(k1))/lamda);
end

for k2=1:K
    S(k2,:)=exp(1j*2*pi*fn(k2)*T_vecter);
end
y1=A*S;
y=awgn(y1,SNR,'measured');


%%%% music
R=y*y'/N
Rs=abs(R)

[U S1 V]=svd(R)
Un=U(:,K+1:end);

phi=-90:1:90;
Pmusic=zeros(length(phi),1);

for t=1:length(phi)
    a=exp(-1j*2*pi*(0:M-1).'*d*sind(phi(t))/lamda);
    Pmusic(t)=1/(a'*Un*Un'*a);
end
Pmusic=10*log10(Pmusic/max(Pmusic));
figure 
plot(phi,Pmusic)




















