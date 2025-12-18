clc ;clear all; close all;


snap=[10 50 100:100:1000];      % 快拍数

for iii=1:length(snap)

  
    SnsrX = 4;
    SnsrY = 4;
    SrcAll = 2;
    SrcFreq = 2*pi;
    Gamma = [0.25  0.25] * pi;
    Eta   = [-0.5  0.5] * pi;
    Theta = [10 30] * pi/180;
    TrialAll =  300;
    SNRdB =0;
    NsPwr = 10 ^ (-1*SNRdB/10);
    lamda=1;   %波长设置为多个入射波的最小波长

    dt=lamda;
    dr=lamda;
    D=1/2*lamda;
   a=[0:SnsrX-1]';     %发射阵列向量
b=[0:SnsrY-1]' ;    %接收阵列向量

    
    for src = 1 : SrcAll
        A(:,src)=ManifoldR(SnsrX,SnsrY,dt,dr,D,Theta(src),Gamma(src),Eta(src),lamda,a,b).';

        [A_THETA(:,src) A_GAMMA(:,src)   A_ETA(:,src)]=...
            Derivate_ManifoldR(SnsrX,SnsrY,dt,dr,D,Theta(src),Gamma(src),Eta(src),lamda,a,b);
    end
    
    
    R=A*A'+NsPwr*eye(2*SnsrX*SnsrY);
    J_THETA_THETA=2*snap(iii)*real(A'*inv(R)*A_THETA.*(A'*inv(R)*A_THETA).'+A'*inv(R)*A.*(A_THETA'*inv(R)*A_THETA).');
    J_THETA_GAMMA=2*snap(iii)*real(A'*inv(R)*A_GAMMA.*(A'*inv(R)*A_THETA).'+A'*inv(R)*A.*(A_GAMMA'*inv(R)*A_THETA).');
    J_GAMMA_THETA=J_THETA_GAMMA.';
    J_THETA_ETA=2*snap(iii)*real(A'*inv(R)*A_ETA.*(A'*inv(R)*A_THETA).'+A'*inv(R)*A.*(A_ETA'*inv(R)*A_THETA).');
    J_ETA_THETA=J_THETA_ETA.';
    J_GAMMA_GAMMA=2*snap(iii)*real(A'*inv(R)*A_GAMMA.*(A'*inv(R)*A_GAMMA).'+A'*inv(R)*A.*(A_GAMMA'*inv(R)*A_GAMMA).');
    J_ETA_GAMMA=2*snap(iii)*real(A'*inv(R)*A_GAMMA.*(A'*inv(R)*A_ETA).'+A'*inv(R)*A.*(A_GAMMA'*inv(R)*A_ETA).');
    J_GAMMA_ETA=J_ETA_GAMMA.';
    J_ETA_ETA=2*snap(iii)*real(A'*inv(R)*A_ETA.*(A'*inv(R)*A_ETA).'+A'*inv(R)*A.*(A_ETA'*inv(R)*A_ETA).');
    J=[J_THETA_THETA    J_THETA_GAMMA   J_THETA_ETA;...
        J_GAMMA_THETA     J_GAMMA_GAMMA   J_GAMMA_ETA;...
        J_ETA_THETA         J_ETA_GAMMA     J_ETA_ETA];
    CRB=sqrt(inv(J));
    Root_CRB=diag(CRB)*180/pi;


     CRB_theta_target1(iii)=Root_CRB(1);
    CRB_theta_target2(iii)=Root_CRB(2);
      CRB_gamma_target1(iii)=Root_CRB(3);
    CRB_gamma_target2(iii)=Root_CRB(4);
    CRB_eta_target1(iii)=Root_CRB(5);
    CRB_eta_target2(iii)=Root_CRB(6);
end;

CRB_theta_target=(CRB_theta_target1 +CRB_theta_target2)/2 ;
CRB_gamma_target=(CRB_gamma_target1+CRB_gamma_target2)/2;
 CRB_eta_target=(CRB_eta_target1+CRB_eta_target2)/2;

 save CRBDOA CRB_theta_target CRB_gamma_target CRB_eta_target



 
figure; axes('Fontsize',12)
semilogy(snap,CRB_theta_target,snap,CRB_gamma_target,snap,CRB_eta_target,'MarkerSize',9,'LineWidth',1.5);hold on;
xlabel('snapshots');ylabel('RMSE (\circ)');box off;
legend('theta','gamma','eta');


