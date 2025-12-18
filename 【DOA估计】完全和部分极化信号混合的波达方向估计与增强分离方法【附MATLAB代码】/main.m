clear;
% rng(0)
ang = [65 95];
K = length(ang);
alpha = [0 -pi/4];
beta = [0 pi/5];
DOP = [1 0.2]; % Degree of polarization
K1 = sum(DOP==1); % Number of completely polarized
K2 = K-K1;
sigma2c = DOP; % completely polarized, sigma2u+sigma2c = 1
sigma2u = 1 - sigma2c; % unpolarized
lambda = 1;
dl = lambda/2;
pos = 0:11;
M = length(pos);
SNR = 0;
N = 100;

sh = zeros(K,N);
sv = zeros(K,N);
for k = 1:K
    F = [cos(alpha(k)) sin(alpha(k));-sin(alpha(k)) cos(alpha(k))];
    w = [cos(beta(k)); 1j*sin(beta(k))];
    Rs = sigma2u(k)/2*eye(2)+sigma2c(k)*F*(w*w')*F';
    [v, d] = eig(Rs);
    sk = v*d.^(0.5)*sqrt(1/2)*(randn(2,N)+1j*randn(2,N));
    sh(k,:) = sk(1,:);
    sv(k,:) = sk(2,:);
end
Ax = exp(1j*2*pi*pos.'*dl/lambda*cosd(ang));
Ay = exp(1j*2*pi*pos.'*dl/lambda*cosd(ang));
noise = sqrt(10^(-SNR/10)/2)*(randn(2*M,N) + 1j*randn(2*M,N));
z = [Ax*sh; Ay*sv] + noise;

paras.K = K;
paras.K1 = K1;
paras.K2 = K2;
paras.N = N;
paras.M = M;
paras.lambda = lambda;
paras.dl = dl;
paras.pos = pos;

%% Signal Neumeration
K_ES = ESN_MDL(z,paras) % [K,K1,K2]:[Total number, CP, PP]

%% DOA estimation
DOA_ES = ES(z,paras) % 1. Non_iterative version
DOA_ES_iter = ES_iter_newini(z,paras) % 2. Iterative version
