% 2011-11-20, 西安电子科技大学雷达信号处理国家重点实验室 郑桂妹博士 Email: gmzheng@stu.xidian.edu.cn
%%%Paper name---combined esprit_rootmusic for DOA DOD estimatino in polarimetric
%%% bistatic MIMO radar   and
clc;clear all;close all;
M=3;           %transmit antennas number
N=4;            %receive antennas number
snap=20;      % snapshots
monte=200;     %MONTE KALOR
a=[0:M-1]';     %transmit array vector
b=[0:N-1]' ;    %receive array vector
c=3e8;
f=300e6;
lamda=c/f;        %wavelength
dr=lamda/2 ;        %inter-element spacing at receiver
dt=lamda/2 ;        %inter-element spacing at transmitter

P=2;          %nmber of source
theta_r=[25 80]*pi/180; theta_t=[60 15]*pi/180;  gamma=[10 70]*pi/180;eta=[45 15]*pi/180;%the parameters of source
a_t=exp(j*2*pi/lamda*dt*a*sin(theta_t)); %transmitter steering vector
a_r=exp(j*2*pi/lamda*dr*b*sin(theta_r));   %receiver steering vector
v=[cos(gamma);sin(gamma).*exp(j*eta)];  %horizontal and vertical polarization response
A_mimo=[kron(a_t(:,1),a_r(:,1)) kron(a_t(:,2),a_r(:,2))];
A=[kron(v(:,1),A_mimo(:,1)) kron(v(:,2),A_mimo(:,2))];  %steering vector of polarimetric MIMO radar

s=exp(j*rand(P,snap)*2*pi);  %signals vector
tic

SNR=[0:5:40];    %signal to noise ratio
for ii=1:monte
    noise=(randn(2*M*N,snap)+j*randn(2*M*N,snap))/sqrt(2);
    for kk=1:length(SNR)
        x=10^(SNR(kk)/20)*A*s+noise;   % observation vector
        R_x=x*x'/snap;     %the covariance matrix
        [V,D]=eig(R_x);       %eigenvalue decomposition
        [D,index]=sort(diag(D));
        en=V(:,index(1:2*M*N-P));es=V(:,index(2*M*N-P+1:2*M*N)) ; % noise and signal subspace
 
        es1=es([(1:M*N-N) (1:M*N-N)+M*N],:);
        es2= es([N+1:M*N (N+1:M*N)+M*N],:);
        theta_T=pinv(es1)*es2;  %%% LS-ESPRIT
        [Vt,THETA_T]=eig(theta_T);
        THETA_T=diag(THETA_T);
        est_theta1_t=asin(lamda/(2*pi*dt)*angle(THETA_T))*180/pi;    %%% estimated DOD
        est_theta_t(:,ii,kk)=sort(est_theta1_t);
        mean_err_theta_t(:,ii,kk)=abs(sort(est_theta1_t)-sort(theta_t*180/pi).').^2;
        for jj=1:P
            est_a_t=exp(j*2*pi/lamda*dt*a*sin(est_theta_t(jj)*pi/180)); %estimated transmitter steering vector
            B=kron(eye(2),kron(est_a_t,eye(N)));
            phi_n=B'*en*en'*B;

            phi_n11=phi_n(1:N,1:N); phi_n12=phi_n(1:N,N+1:2*N); phi_n21=phi_n(N+1:2*N,1:N); phi_n22=phi_n(N+1:2*N,N+1:2*N);

            for kkk=-(N-1):(N-1)
                c1=0;c2=0;c3=0;c4=0;
                for ll=max(1,1-kkk):min(N,N-kkk)
                    c1=c1+(phi_n11(ll,kkk+ll));
                    c2=c2+(phi_n12(ll,kkk+ll));  %%%equation(20)in the paper
                    c3=c3+(phi_n21(ll,kkk+ll));
                    c4=c4+(phi_n22(ll,kkk+ll));
                end
                V11(kkk+N)=c1 ;  V12(kkk+N)=c2 ;  V21(kkk+N)=c3 ;  V22(kkk+N)=c4 ;
            end
            Q=V11.'*V22-V12.'*V21;
    
            for kkkk=1:4*N-3
                c5=0;
                for lll=max(1,kkkk-2*N+2):min(2*N-1,kkkk)
                    c5=c5+(Q(lll,kkkk-lll+1));%%%equation(19)in the paper
                end
                q(kkkk)=c5;
            end
            zz=roots(fliplr(q));
%             figure(1);plot(real(zz),imag(zz),'r*');hold on; % plot the roots in plane
%             theta0=-pi:0.01:pi;polar(theta0,sqrt(cos(theta0).^2+sin(theta0).^2),'k-');grid on; %% plot the umitary circle
%             axis([-2.0 2.0 -1.5 1.5]);
%             xlabel('real');ylabel('image');title('the roots of the estimating DOA');

            % ==== ==== root which inside and closest to the unitary circle
            clear i1 i0
            i0=find(abs(zz)<=1);zz0=zz(i0); % inside unitary circle
            i1=find((abs(abs(zz0)-1))==min(abs(abs(zz0)-1)));%%%closest to the unitary circle
            z0=zz0(i1);
            est_theta_r1(jj)=asin(angle(z0)*lamda/(2*pi*dr))/pi*180;
        end
        est_theta_r(:,ii,kk)=est_theta_r1.';
        mean_err_theta_r(:,ii,kk)=abs(est_theta_r1-sort(theta_r*180/pi,'descend')).^2;
    end
end

RMSE_theta_t=sqrt(sum(mean_err_theta_t,2)/monte); RMSE_theta1_t=squeeze(RMSE_theta_t);
RMSE_theta_r=sqrt(sum(mean_err_theta_r,2)/monte); RMSE_theta1_r=squeeze(RMSE_theta_r);
figure;axes('Fontsize',14)
semilogy(SNR,RMSE_theta1_t(1,:),'rs-',SNR,RMSE_theta1_t(2,:),'g^-','MarkerSize',6,'LineWidth',2);
xlabel('SNR (dB)');ylabel('\DOD RMSE (\circ)');
legend('Polarimetric ESPRIT-RootMUSIC Target 1','Polarimetric ESPRIT-RootMUSIC Target 2');
figure;axes('Fontsize',14)
semilogy(SNR,RMSE_theta1_r(1,:),'r+-',SNR,RMSE_theta1_r(2,:),'g^-','MarkerSize',6,'LineWidth',2);
xlabel('SNR (dB)');ylabel('\DOA RMSE (\circ)');
legend('Polarimetric ESPRIT-RootMUSIC Target 1','Polarimetric ESPRIT-RootMUSIC Target 2');
toc

save  ESPRIT_MUSIC RMSE_theta1_t RMSE_theta1_r

