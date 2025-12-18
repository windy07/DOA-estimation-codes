close all;clear all;clc;jj = sqrt(-1);
M=20;%阵元半数，共2M个阵元
theta=[2]*pi/180;
gama= [60]*pi/180;
eta=  [10]*pi/180;
snapshot=1;%快拍数
snr=10;
TrialAll=1;
for Trial=1:TrialAll
%     Trial
K=length(theta);%信源数
lamda=1;d=0.5*lamda;L=0.2;
dd=0:2*M-1;
    yuan=[0 -1;-sin(theta) 0];
    g=[sin(gama)*exp(j*eta);cos(gama)];
    l=[lfunction(lamda,L,pi/2);...
       lfunction(lamda,L,theta)/sin(theta)];
    q=exp(-j*2*pi*d/lamda*dd.'*sin(theta));
    A=q*((yuan*g).*l).';
S=randn(K,snapshot);
X=A.*S;y=awgn(X,snr,'measured');
w=ones(1,M);
Px1=w*y(1:M,1);
Px2=w*y(M+1:2*M,1);
detax=Px1-Px2;
sumx=Px1+Px2;
sin_thetax=lamda/(pi*M*d)*atan(abs(detax/sumx));
thetax=asin(sin_thetax)*180/pi
qx=exp(-j*2*pi*d/lamda*dd.'*sin(thetax));
Ax=qx'*y(:,1);

Pz1=w*y(1:M,2);
Pz2=w*y(M+1:2*M,2);
detaz=Pz1-Pz2;
sumz=Pz1+Pz2;
sin_thetaz=lamda/(pi*M*d)*atan(abs(detaz/sumz));
thetaz=asin(sin_thetaz)*180/pi
qz=exp(-j*2*pi*d/lamda*dd.'*sin(thetaz));
Az=qz'*y(:,2);
sin_theta=(Ax*Ax'*sin_thetax+Az*Az'*sin_thetaz)/(Ax*Ax'+Az*Az');
theta=asin(sin_theta)*180/pi
end
