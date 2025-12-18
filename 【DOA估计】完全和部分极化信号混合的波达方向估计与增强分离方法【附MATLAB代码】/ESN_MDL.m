function K = ESN_MDL(z,paras)

M = paras.M;
N = paras.N;

R = z*z'/N;
[~, d] = eig(R);
dd = diag(d);
dv = sort(dd,'descend');
MDL = zeros(2*M-1,1);
for n = 1:2*M-1 
        temp0 = sum(dv(n+1:end))/(2*M-n); 
        temp1 = prod(dv(n+1:end))^(1/(2*M-n)); 
        AIta = temp0/temp1; 
        MDL(n) = N*(2*M-n)*log(AIta)+1/2*n*(4*M-n)*log(N); 
end 
[~,Kt] = min(MDL);

RR = R(1:M,1:M)+R(M+1:2*M,M+1:2*M);
[~, d] = eig(RR);
dd = diag(d);
dv = sort(dd,'descend');
MDL = zeros(M-1,1);
for n = 1:M-1 
        temp0 = sum(dv(n+1:end))/(M-n); 
        temp1 = prod(dv(n+1:end))^(1/(M-n)); 
        AIta = temp0/temp1; 
        MDL(n) = N*(M-n)*log(AIta)+1/2*n*(2*M-n)*log(N); 
end 
[~,Ke]= min(MDL);
K1e = 2*Ke-Kt;
K2e = Kt-Ke;
K = [Ke;K1e;K2e];