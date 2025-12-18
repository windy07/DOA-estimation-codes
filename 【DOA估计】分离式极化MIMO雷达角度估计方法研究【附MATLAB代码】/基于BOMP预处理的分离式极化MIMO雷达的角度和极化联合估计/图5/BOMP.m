function x=BOMP(y,A,K,L)

%%% edit by Jian Pan, Tsinghua University
%    y=Ax 
%      y  is  the  known  vector
%      L  length of block
%      x  is  the sparse sinal  with structure 
%             every 4th have the same support
%      
%      K  is  the sparsity of x
  As=[]; %选入的列构成的子阵
  Bs=A;  %不含选入列的余子阵与As同时对应互补
  [M,N]=size(A);
  D=N/L;  
  denote=1:N; %绝对列标
  s=[];
  x=zeros(N,1);
  P=zeros(M,M);
  r=y;
  At=[];
for ii=1:K   % K < D 块稀疏度小于块的个数
    Di=D-ii+1;
    for jj=1:Di
        A1=Bs(:,L*(jj-1)+1:L*(jj-1)+L);
        resd(jj)=r'*A1*pinv(A1'*A1)*A1'*r;  % 计算投影差    r.'(P_)r 
    end   
    [vv,indx]=max(abs(resd));    
    clear resd
    
    %更新 As Bs s 的维度及值
    As=[As,Bs(:,L*(indx-1)+1:L*(indx-1)+L)];  % 加入列块 
    s=[s,denote(L*(indx-1)+1:L*(indx-1)+L)];  % 加入列块标
    
    %获得残差更新值
    At= Bs(:,L*(indx-1)+1:L*(indx-1)+L) ;     
    r=r-At*inv(At'*At)*At'*r;  %更新残差    
    Bs(:,L*(indx-1)+1:L*(indx-1)+L)=[];  %删除列块
    denote(L*(indx-1)+1:L*(indx-1)+L)=[];  %删除列块标    
end
xs=pinv(As)*y;
S=s.';
x(S)=xs;
end