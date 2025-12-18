function [ange,Te] = ES_iter_newini(z,paras)
K = paras.K;
K1 = paras.K1;
K2 = paras.K2;
M = paras.M;
N = paras.N;
dl = paras.dl;
lambda = paras.lambda;
pos = paras.pos;
max_iter = 200;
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

Ap = zeros(2*M,2*K2);
for k = 1:K2
    a  = exp(1j*u*pos.'*cosd(angp(k)));
    Ap(:,2*k-1:2*k) = kron(eye(2),a);
end
T = eye(2*M) - Ap*((Ap'*Ap)\Ap');
Rf = T*R*T';
Ac = zeros(2*M,K1);
for ii = 1:max_iter
    Ac_last = Ac;
    [v, d] = eig(Rf);
    dd = diag(d);
    [~,ind] = sort(dd);
    Us = v(:,ind(2*M-K1+1:end));
    Us1 = Us(1:M,:); Us2 = Us(M+1:end,:);
    [U,~,~] = svd([Us1 Us2]);
    Uss = U(:,1:K1);
    Unn = eye(M)-Uss*Uss';
    a = accumarray(idx(:),(Unn(:)));
    ra = roots(a);
    rb = ra(abs(ra)<1).';
    [~,I] = sort(abs(abs(rb)-1));
    angc = sort(acosd(angle(rb(I(1:K1)))/u));
    At = exp(1j*u*pos.'*cosd(angc));
    tmp = ((At'*At)\At')';
    tmpp = tmp'*Us2*Us1'*tmp/(tmp'*(Us1*Us1')*tmp);
    Ac = kron([1; tmpp],At(:,1));
    if norm(Ac-Ac_last)/norm(Ac_last)<=1e-6
        break;
    end
    pR = eye(2*M) - Ac*((Ac'*Ac)\Ac');
    T = eye(2*M)-Ap*((Ap'*pR*Ap)\Ap'*pR);
    Rf = T*R*T';
end

ange = [angc angp];
Te = eye(2*M) - T;