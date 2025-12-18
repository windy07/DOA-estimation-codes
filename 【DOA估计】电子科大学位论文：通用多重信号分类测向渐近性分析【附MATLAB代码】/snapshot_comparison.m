clear; close all; clc;
format long;

P_music = zeros(); P_g = zeros();

% 设定初值
M = 10;                  % 阵元个数        
K = 2;                   % 信源数目
snr = 8;                 % 信噪比
lambda = 1;              % 信号波长设为单位1
dd = 0.5;                % 阵元间距 lambda/2
d = 0:dd:(M-1)*dd;       % 构建阵列坐标
theta = [5 10];          % 待估计角度


for N = 5:5:30
    C = M/N;

% 构建模型

A = exp(-1i.*2*pi*d.'*sind(theta)/lambda);  % 构建方向矩阵（N×M维）
S = randn(K,N)+1i.*randn(K,N);              % 信源信号（圆高斯信号，实、虚部均值0，方差1，M×K维）
X = A*S;                                    % 构造接收信号（N×K维）
Noise = (1/10^(snr/20))*randn(M,N)+1i.*(1/10^(snr/20))*randn(M,N); 
X1 = X+Noise;
R = X1*X1'/N;

% 奇异值分解
[U, eigVals, ~] = svd(R);
eigVals = fliplr(diag(eigVals)');    % 奇异值分解所得特征值由大到小排列，故压缩成一行时需左右翻转
eigVecs = fliplr(U(:, 1:M));         % 取翻转后(由小到大特征值对应)的特征向量
Un = eigVecs(:, 1:M-K);              % 取特征矩阵的前（N-M）列组成噪声子空间

% 求参数μ
% syms miu1 F;
% F = 0;
% for k = 1:M
%     F = F+eigVals(k)/(eigVals(k)-miu1);
% end
% miu1 = double((solve(F*C/M-1==0,miu1)));
% 求参数μ
miu1(1:M) = 0;
for i = 1:M  
    miu1(i) = fsolve(@(miu)myfun(eigVals,miu,M,C),eigVals( : ,i)-0.00000001,optimset('Display','off'));
end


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
angle(1:1801) = 0; cost(1:1801) = 0; cost_g(1:1801) = 0;
for idx = 1:1801
    angle(idx) = (idx-901)/10;                          % 按0.1°的精度扫描[-90°:90°]
    a = exp(-1i.*2*pi*d*sind(angle(idx))/lambda).';
    cost(idx) = 1/abs(a'*(Un*Un')*a);                   % MUSIC算法功率谱
    costfunc = zeros();
    for m = 1:M
        costfunc = costfunc+phi(m)*a'*eigVecs( : ,m)*eigVecs( : ,m)'*a;
    end
    cost_g(idx) = 1/abs(costfunc);                        % g-MUSIC算法功率谱
end

cost_db = 10*log10(cost/max(cost));                     % 归一化处理，并转化为db表示
gcost_db = 10*log10(cost_g/max(cost_g));

% 绘制MUSIC和g-MUSIC代价函数
figure(1)
subplot(2,1,1);
plot(angle, cost_db, 'Color', [N/30 1-N/30 1-5/N]);
hold on;
xlabel('入射角/(°)');
ylabel('MUSIC空间谱函数/(dB)');
set(gca, 'XTick', (-90:15:90));
xlim([-20 20]);
grid on;

subplot(2,1,2);
plot(angle, gcost_db, 'Color', [N/30 1-N/30 1-5/N]);
hold on;
xlabel('入射角/(°)');
ylabel('g-MUSIC空间谱函数/(dB)');
set(gca, 'XTick', (-90:15:90));
xlim([-20 20]);
grid on;

end

subplot(2,1,1);
legend('N=5', 'N=10', 'N=15', 'N=20', 'N=25', 'N=30');
subplot(2,1,2);
legend('N=5', 'N=10', 'N=15', 'N=20', 'N=25', 'N=30');