
%********************** initial **********************
clc;
close all;
clear;
lamda=1; %%≤®≥§
d = 0.5*lamda;
N = 7;
M = 5;

t1=-M*N:M*N;

Omega1=1:M:(N-1)*M;
Omega2=1:N:2*(M-1)*N;
Omega=sort([Omega1,Omega2]);
Omega=Omega(2:end);
sample=zeros(2*M*N+1,1);
sample(Omega)=1;

SNR=10;
InrdB =100;
InrdB1=100;
SnrdB=0;
int_db = sqrt(10.^(InrdB/10));
int_db1 = sqrt(10.^(InrdB1/10));
snr_db= sqrt(10.^(SnrdB/10));
snap=800;
% MRx=zeros(N);
f1=N-2;
% %********************** initial **********************
% 
% %*********************tapering*********************
Ax=exp(-j * t1'* 2 * pi *  cos(0*pi/180) * d / lamda);

% A1=kron(Ay,Ax);
% Tapering_parameter = window(@hamming,N*M);
% A_tapering= A * Tapering_parameter;
%*********************tapering*********************
X1=0;
MRx=0;
%********************** Weight **********************
for num_rx = 1:snap
    noise= sqrt(0.5) * (randn(1,N) + j*randn(1,N));
    intx1=exp(-j * t1'* pi * sin(0*pi/180));%sina x cosb+ int_db *randn(1,1)* intx3
%    intx2=exp(-j * t1'* pi *  sin(50*pi/180));
%     intx3=exp(-j * t1'* pi *  sin(-35*pi/180));
    X= int_db *randn(1,1)* intx1;
    X=awgn(X,SNR,'measured');
    X=X.*sample;
    Rx=X*X';
    MRx=Rx+MRx;
end

% X1=X1/snap;
MRx=MRx/snap;
%% music for original
Z1=reshape(MRx,(2*N*M+1)*(2*N*M+1),1);%X_sparse
MRz=Z1*Z1';
[U,S,V]=svd(MRz);
En=U(:,4:end);
k=0;     

for angle=-90:1:90;
    aw=exp(-j * t1'* pi *sin(angle*pi/180));
    k=k+1;
    W=aw'*En*En'*aw;
    p_music(k)=abs(aw'*aw/W);
end

p_music=20*log10(p_music/max(p_music));
angle=-90:1:90;
plot(angle,p_music);


%{
%********************** initial **********************
clc;
close all;
clear;
lamda=1; %%≤®≥§
d = 0.5*lamda;
N = 42;
M = N;

t1=0:N-1;
t2=0:M-1;

Omega1=1:6:N;
Omega2=1:7:N;
Omega=sort([Omega1,Omega2]);
Omega=Omega(2:end);
sample=zeros(42,1);
sample(Omega)=1;

InrdB =100;
InrdB1=100;
SnrdB=0;
int_db = sqrt(10.^(InrdB/10));
int_db1 = sqrt(10.^(InrdB1/10));
snr_db= sqrt(10.^(SnrdB/10));
snap=100;
% MRx=zeros(N);
f1=N-2;
p_music=zeros(181,181);
for Ang=-90:1:90
    %********************** initial **********************
    X1=0;
    MRx=0;
    %********************** Weight **********************
    for num_rx = 1:snap
        noise= sqrt(0.5) * (randn(1,N) + j*randn(1,N));
        intx1=exp(-j * t1'* pi * sin(Ang*pi/180));%sina x cosb
        X=int_db *randn(1,1)* intx1;
        X=X.*sample;
        Rx=X*X';
        MRx=Rx+MRx;
    end

    % X1=X1/snap;
    MRx=MRx/snap;
    %% music for original
    % X1=reshape(recovery_X,N*M,1);%X_sparse
    % MRx=X1*X1';
    [U,S,V]=svd(MRx);
    En=U(:,4:end);
    k=0;     

        for angle=-90:1:90;
            aw=exp(-j * t1'* pi *sin(angle*pi/180));
            k=k+1;
            W=aw'*En*En'*aw;
            p_music(k)=abs(aw'*aw/W);        
        end

    p_music(:,Ang+91)=20*log10(p_music/max(p_music));
end
Ang=-90:1:90;
angle=-90:1:90;
[X,Y]=meshgrid(Ang,angle);
figure(1),
figure('Color',[1 1 1]);
colormap('gray');
surf(X,Y,p_music);
xlabel('…®√Ë∑∂Œß');
ylabel('≥…œÒΩ«∂»');
zlabel('∑˘÷µ(dB)');
title('ª“∂»Õº');
figure(2),
figure('Color',[1 1 1]);
colormap('gray');
imagesc(Ang,angle,p_music);colorbar;
xlabel('…®√Ë∑∂Œß');
ylabel('≥…œÒΩ«∂»');
zlabel('∑˘÷µ(dB)');
title('ª“∂»Õº');
adb_sidelobe=sum(sum(p_music))/(181*181);
%}