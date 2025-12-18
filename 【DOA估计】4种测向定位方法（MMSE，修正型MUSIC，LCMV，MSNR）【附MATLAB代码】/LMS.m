 %    function mse=lms(M,number_array);
  clear all;
 number_array=2000;
 M=8;
 theta=[50,80,140];
% th1=20;
% th2=100;
% th2_change=50;
% th3=140;
% th3_change=80;
 
 
 
sir=15;
sir2=10;
s1=bpsk(number_array,sir);
s2=bpsk(number_array,sir);
s3=bpsk(number_array,sir);
% s4=qpsk(number_array/2,sir);
 
d=s2;
 
% a1=array_manifold(M,th1.*pi/180,0.5,1);
% a2=array_manifold(M,th2.*pi/180,0.5,1);
% a2_change=array_manifold(M,th2_change.*pi/180,0.5,1);
% a3=array_manifold(M,th3.*pi/180,0.5,1);
% a3_change=array_manifold(M,th3_change.*pi/180,0.5,1);
% % X=a1*s1+[a2*s2(1: number_array/2),a2_change*s2(number_array/2+1:number_array)]+a3*s3;
% X=a1*s1+[a2*s2(1: number_array/3),a2_change*s2(number_array/3+1:number_array)]+[a3*s3(1: number_array*2/3),a3_change*s3(number_array*2/3+1:number_array)];
 
  A=array_manifold(M,theta*pi/180,0.5,1);
 
 S=[s1;s2;s3];
 
snr=10;
 signal_in=awgn(A*S,snr); %add white Gaussian noise
%  signal_in=A*S;
%  N=8;
%  X0=[];
%  for loop=1:N
% X0=cat(2,X0,signal_in(:,N-loop+1));
%  end
%  X0=X0.';
W(:,1)=array_manifold(M,theta(2)*pi/180,0.5,1);
% W0(2:N)=0;
% W0=W0.';
miu=0.00002;
X=signal_in(:,1);
e(1)=d(:,1)-W(:,1)'*X;
W(:,2)=W(:,1)+2*miu*X*e(1);
 
 
 
for n=2:number_array;
%     X=[];
%     for loop=1:N
%         X=cat(2,X,signal_in(:,n-loop+1));
%     end
%    X=X.';
    X=signal_in(:,n);
    e(n)=d(n)-X'*W(:,n);
    W(:,n+1)=W(:,n)+2*miu*X*e(n);
end
mse=e.*conj(e);
mse=sqrt(mse);
% mse=log10(mse);
 wopt=W(:,number_array);
 
 
 theta=[0:1:180];
 n=1:number_array;
A=array_manifold(M,theta.*pi/180,0.5,1);
 
tt=wopt'*A;
a=W(:,n)'*X;
gain=abs(a);
 
 
  yout=20*log10(abs(tt)/max(abs(tt)));                 %阵列输出方向图
   Power=yout;        %输出功率随快拍变化
   
% % x=[1:length(mse)];
%   semilogy(1:number_array,mse)
% hold on
    plot(theta,Power)
     xlabel('角度/°');
     ylabel('输出方向图/dB');
     
grid on
hold on
 