clear; close all; clc;
format long;

P_music = zeros(); P_g = zeros();

% 设定初值
M = 15;                  % 阵元个数        
K = 2;                   % 信源数目
N = 15;                  % 快拍数
C = M/N;

%% 蒙特卡洛模拟
for snr = -5:1:10
    t1 = 0; mse = 0; mse_g = 0; t1 = 1;
    while t1<50         % 模拟次数

% 构建模型
lambda = 1;                                 % 信号波长设为单位1
dd = 0.5;                                   % 阵元间距 lambda/2
d = 0:dd:(M-1)*dd;                          % 构建阵列坐标
theta = [5 10];                             % 待估计角度
A = exp(-1i.*2*pi*d.'*sind(theta)/lambda);  % 构建方向矩阵（N×M维）
S = randn(K,N)+1i.*randn(K,N);              % 信源信号（圆高斯信号，实、虚部均值0，方差1，M×K维）
X = A*S;                                    % 构造接收信号（N×K维）
% X1 = awgn(X,snr,'measured');
% 手动加噪（实、虚部高斯均值0，标准差1/10^(snr/20)）
Noise = (1/10^(snr/20))*randn(M,N)+1i.*(1/10^(snr/20))*randn(M,N);
X2 = X+Noise;
R = X2*X2'/N;

% 奇异值分解
[U, eigVals, ~] = svd(R);
eigVals = fliplr(diag(eigVals)');    % 奇异值分解所得特征值由大到小排列，故压缩成一行时需左右翻转
eigVecs = fliplr(U(:, 1:M));         % 取翻转后(由小到大特征值对应)的特征向量
Un = eigVecs(:, 1:M-K);              % 取特征矩阵的前（N-M）列组成噪声子空间

% 求参数μ
syms miu1 F;
F = 0;
for k = 1:M
    F = F+eigVals(k)/(eigVals(k)-miu1);
end
miu1 = double((solve(F*C/M-1==0,miu1)));

% 分段求实值权重φ(m)
phi = zeros(M,1);
for m = 1:M-K
    for k1 = M-K+1:M
        phi(m) = phi(m)+(eigVals( : ,k1)/(eigVals( : ,m)-eigVals( : ,k1)))-(miu1(k1)/(eigVals( : ,m)-miu1(k1)));
    end
    phi(m) = phi(m)+1;
end
for m = M-K+1:M
    for k2 = 1:M-K
        phi(m) = phi(m)+(eigVals( : ,k2)/(eigVals( : ,m)-eigVals( : ,k2)))-(miu1(k2)/(eigVals( : ,m)-miu1(k2)));
    end
    phi(m) = -phi(m);
end

% 遍历每个角度，计算代价函数
angle(1:18001) = 0; cost(1:18001) = 0; cost_g(1:18001) = 0;
for idx = 9251:10250
    angle(idx) = (idx-9001)/100;                        % 按0.01°的精度扫描[-90°:90°]
    a = exp(-1i.*2*pi*d*sind(angle(idx))/lambda).';
    cost(idx) = 1/abs(a'*(Un*Un')*a);                   % MUSIC算法功率谱
    costfunc = zeros();
    for m = 1:M
        costfunc = costfunc+phi(m)*a'*eigVecs( : ,m)*eigVecs( : ,m)'*a;
    end
    cost_g(idx) = 1/abs(costfunc);                      % g-MUSIC算法功率谱
end
[~, ang1] = findpeaks(cost(9251:9750));
[~, ang2] = findpeaks(cost(9751:10250));
[~, ang1_g] = findpeaks(cost_g(9251:9750));
[~, ang2_g] = findpeaks(cost_g(9751:10500));
if size(ang1, 2)*size(ang2, 2)*size(ang1_g, 2)*size(ang2_g, 2) == 1
    mse = mse+(((ang1+250)/100-5)^2 + ((ang2+750)/100-10)^2)/2;
    mse_g = mse_g+(((ang1_g+250)/100-5)^2 + ((ang2_g+750)/100-10)^2)/2;
    t1 = t1+1;
end

    end

tt = snr+6; % 需要根据snr遍历的单位长度修改

snr1(tt) = snr;
MSE_music(tt) = mse/20;
MSE_g(tt) = mse_g/20;
end

%% 绘图
figure(1)
plot(snr1, MSE_music, 'r--', snr1, MSE_g, 'b', 'LineWidth', 1.5);
legend('MUSIC', 'g-MUSIC');
xlabel('信噪比/dB');
ylabel('MSE/°');
set(gca, 'XTick', (-10:5:25));
grid on;