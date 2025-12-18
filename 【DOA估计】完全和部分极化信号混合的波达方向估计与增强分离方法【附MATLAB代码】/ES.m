function [ange,Te] = ES(z,paras)
K = paras.K;
K1 = paras.K1;
K2 = paras.K2;
M = paras.M;
N = paras.N;
dl = paras.dl;
lambda = paras.lambda;
pos = paras.pos;
u = 2*pi*dl/lambda;


R = z*z'/N;
[v, d] = eig(R);
dd = diag(d);
[~,ind] = sort(dd);
Un = v(:,ind(1:2*M-(K1+2*K2)));
Ct = Un*Un';
C = Ct(1:M,1:M)+Ct(M+1:end,M+1:end);
idx = (M:-1:1) + (0:1:M-1).';
a = accumarray(idx(:),C(:));
ra = roots(a);
rb = ra(abs(ra)<1).';
[~,I] = sort(abs(abs(rb)-1));
angp = acosd(angle(rb(I(1:K)))/u);

evm = zeros(length(angp),1);
for k = 1:length(angp)
    a = exp(1j*u*pos.'*cosd(angp(k)));
    aa = kron(eye(2),a);
    tmp = aa'*Ct*aa;
    evm(k) = max(abs(eig(tmp)));
end
[~,ind] = sort(evm);
angp = angp(ind(1:K2));

RR = R(1:M,1:M)+R(M+1:2*M,M+1:2*M);
[v, d] = eig(RR); 
[~,ind] = sort(diag(d));
Un = v(:,ind(1:M-K));
C = Un*Un';
a = accumarray(idx(:),C(:));
ra = roots(a);
rb = ra(abs(ra)<1).';
[~,I] = sort(abs(abs(rb)-1));
angc = sort(acosd(angle(rb(I(1:K)))/u));

Ac = exp(1j*u*pos.'*cosd(angc));
Ap = exp(1j*u*pos.'*cosd(angp));
B = (Ac'*Ac)\Ac';
T = eye(M)-Ap*Ap'*(B'*B);
Rf = T*RR*T';
[v, d] = eig(Rf);
[~,ind] = sort(diag(d));
Un = v(:,ind(1:M-K1));
C = Un*Un';
a = accumarray(idx(:),C(:));
ra = roots(a);
rb = ra(abs(ra)<1).';
[~,I] = sort(abs(abs(rb)-1));
angc = sort(acosd(angle(rb(I(1:K1)))/u));

ange = [angc angp];
Te = eye(M) - T;