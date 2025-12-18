clear; close all; clc;
format long;

P_music = zeros(); P_g = zeros();

% 设定初值
M = 10;                  % 阵元个数        
K = 2;                   % 信源数目
snr = 5;                % 信噪比
N = 5;                  % 快拍数
C = M/N;


%% 蒙特卡洛模拟
for delta = 1:0.5:10
    ui = 0; uj = 0;     % t1次迭代里有ui,uj次满足u*cost<0
    for t1 = 1:100       % 模拟次数

% 构建模型
lambda = 1;                                 % 信号波长设为单位1
dd = 0.5;                                   % 阵元间距 lambda/2
d = 0:dd:(M-1)*dd;                          % 构建阵列坐标
theta = [5 5+delta];                        % 待估计角度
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

% 算法正确性判别
u = [0.5 0.5 -1];
theta = [5 5+delta 5+delta/2];
A = exp(-1i.*2*pi*d.'*sind(theta)/lambda);

cost_music = abs(diag(A'*(Un*Un')*A));
ucost_music = u*cost_music;
if ucost_music<0
    uj = uj+1;
end

cost_g = zeros();
    for m = 1:M
        cost_g = cost_g+phi(m)*A'*eigVecs( : ,m)*eigVecs( : ,m)'*A;
    end
cost_g = abs(diag(cost_g));
ucost_g = u*cost_g;
if ucost_g<0
    ui = ui+1;
end

    end

tt = round(2*delta)-1;

D(tt) = delta;
P_music(tt) = uj/t1;  
P_g(tt) = ui/t1; 
end

%% 绘图
figure(1)
plot(D, P_music, 'r--', D, P_g, 'b', 'LineWidth', 1.5);
legend('MUSIC', 'g-MUSIC');
xlabel('角度差△\theta'); ylabel('分辨率性能');
xlim([0 10]); ylim([0 1]);
set(gca, 'XTick', (0:1:10));
grid on;