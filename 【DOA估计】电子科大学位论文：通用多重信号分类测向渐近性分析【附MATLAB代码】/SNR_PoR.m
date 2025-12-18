clear; close all; clc;
format long;

P_music = zeros(); P_g = zeros();

% 设定初值
M = 15;                  % 阵元个数        
K = 2;                   % 信源数目
N = 10;                  % 快拍数
C = M/N;

%% 蒙特卡洛模拟
for snr = -10:1:20
     ui = 0; uj = 0;      % t1次迭代里有ui,uj次满足u*cost<0
     for t1 = 1:100       % 模拟次数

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

% 算法正确性判别
u = [0.5 0.5 -1];
theta = [5 10 7.5];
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

tt = snr+11; % 需要根据snr遍历的单位长度修改

snr1(tt) = snr;
P_music(tt) = uj/t1;  
P_g(tt) = ui/t1; 
end

%% 绘图
figure(1)
plot(snr1, P_music, 'r--', snr1, P_g, 'b', 'LineWidth', 1.5);
legend('MUSIC', 'g-MUSIC');
xlabel('信噪比/dB');
ylabel('分辨率性能');
set(gca, 'XTick', (-10:5:25));
grid on;

% %% 参数计算
% % 为特征值r_m赋值
% eigVals_r(1:K+1) = 0;
% eigVals_r( : ,1) = 1/10^(snr/10); % 第一个特征值等于噪声方差
% for i = 2:K+1
%     eigVals_r( : ,i) = eigVals( : ,i+M-K-1);
% end
% 
% % 计算每个特征值有几个重根Kn
% Kn(1:K+1)=0;
% for i = 1:K+1
%     if i==1
%         Kn(i) = M-K;
%     else
%         Kn(i) = 1;
%     end
% end
% 
% syms f S;
% S = 0;
% for k = 1:K+1
%     S = S+Kn(k)*(eigVals_r( : ,k)/(eigVals_r( : ,k)-f))^2;
% end
% f = double(solve(S*C/M-1 == 0,f));   % f的虚部应为0
% 
% temp(1:K*2) = 0; xx(1:K*2) = 0;
% for i = 1:K+1
%     for j = 1:K*2
%         temp(j) = temp(j)+Kn(i)*eigVals_r( : ,i)/(eigVals_r( : ,i)-f(j));
%     end
% end
% for i = 1:K*2
%     xx(i) = f(i)*(1-C*temp(i)/M);
% end
% 
% % 计算系数矩阵ξ（(K+1)×(K+1)维）
% ksai = zeros(K+1:K+1);
% ksai1 = zeros(K+1:K+1);
% for r = 1:K+1
%     for k = 1:K+1
%         if ((r==1)&&(r==k))
%             ksai(r,k) = -N/Kn(1);
%         else
%             ksai(r,k) = 0;
%         end
%         x = xx(1);              % 求ksai中的积分
%         while x<xx(2)
%             syms w Wt           % 从隐函数中解出w
%             Wt=0;
%             for m=1:K+1   
%                 Wt=Kn(m)*eigVals_r(m)/(eigVals_r(m)-w)+Wt;
%             end
%             Wt = (1-Wt/N)*w-x;
%             w = solve(Wt,w);
%             w = vpa(w);
%             omega = w(2);       % 虚部为正
%             omega1 = w(1);      % 虚部为负
%             sum = 0; sum1 = 0;
%             for m = 1:K+1
%                 sum = sum+1/N*Kn(m)*eigVals_r(m)^2/(eigVals_r(m)-omega)^2;
%                 sum1 = sum1+1/N*Kn(m)*eigVals_r(m)^2/(eigVals_r(m)-omega1)^2;
%             end
%             domega = 1/(1-sum);    %计算w'
%             domega1 = 1/(1-sum1);
%             ksai(r,k) = ksai(r,k)+2/pi*0.005*eigVals_r(r)*eigVals_r(k)*(abs(domega))^2*imag(omega)/(abs(eigVals_r(r)-omega))^2/(abs(eigVals_r(k)-omega))^2;
%             ksai1(r,k) = ksai1(r,k)+2/pi*0.005*eigVals_r(r)*eigVals_r(k)*(abs(domega1))^2*imag(omega1)/(abs(eigVals_r(r)-omega1))^2/(abs(eigVals_r(k)-omega1))^2;
%             x = x+0.005;
%         end
%     end
% end
% 
% % 计算协方差矩阵Γ（(K+1)×(K+1)维）
% T = zeros(K+1,K+1);
% for p = 1:K+1
%     for q = 1:K+1
%         for r = 1:K+1
%             for k = 1:K+1
%                 if r==1 && k==1
%                    T(p,q) = T(p,q)+ksai(r,k)*A( : ,p)'*(Un*Un')*A( : ,q)*A( : ,q)'*(Un*Un')*A( : ,p);
%                 elseif r==1 && k~=1
%                    T(p,q) = T(p,q)+ksai(r,k)*A( : ,p)'*(Un*Un')*A( : ,q)*A( : ,q)'*eigVecs( : ,M-K-1+k)*eigVecs( : ,M-K-1+k)'*A( : ,p);  
%                 elseif r~=1 && k==1
%                    T(p,q) = T(p,q)+ksai(r,k)*A( : ,p)'*eigVecs( : ,M-K-1+r)*eigVecs( : ,M-K-1+r)'*A( : ,q)*A( : ,q)'*(Un*Un')*A( : ,p);
%                 else
%                    T(p,q) = T(p,q)+ksai(r,k)*A( : ,p)'*eigVecs( : ,M-K-1+r)*eigVecs( : ,M-K-1+r)'*A( : ,q)*A( : ,q)'*eigVecs( : ,M-K-1+k)*eigVecs( : ,M-K-1+k)'*A( : ,p); 
%                 end
%             end
%         end
%     end
% end
% 
% %% 计算无噪情况
% % 构建模型
% lambda = 1;                                 % 信号波长设为单位1
% dd = 0.5;                                   % 阵元间距 lambda/2
% d = 0:dd:(M-1)*dd;                          % 构建阵列坐标
% theta = [45 50];                            % 待估计角度
% A = exp(-1i.*2*pi*d.'*sind(theta)/lambda);  % 构建方向矩阵（N×M维）
% S = randn(K,N)+1i.*randn(K,N);              % 信源信号（圆高斯信号，实、虚部均值0，方差1，M×K维）
% X = A*S;                                    % 构造接收信号（N×K维）
% R = X;
% % 奇异值分解
% [U, eigVals, V] = svd(R);
% eigVals = fliplr(diag(eigVals)');    % 奇异值分解所得特征值由大到小排列，故压缩成一行时需左右翻转
% eigVecs = fliplr(U(:, 1:M));         % 取翻转后(由小到大特征值对应)的特征向量
% Un = eigVecs(:, 1:M-K);              % 取特征矩阵的前（N-M）列组成噪声子空间
% 
% % 求参数μ
% syms miu1 F;
% F = 0;
% for k = 1:M
%     F = F+eigVals(k)/(eigVals(k)-miu1);
% end
% miu1 = double((solve(F*C/M-1==0,miu1)));
% 
% % 分段求实值权重φ(m)
% phi = zeros(M,1);
% for m = 1:M-K
%     for k1 = M-K+1:M
%         phi(m) = phi(m)+(eigVals( : ,k1)/(eigVals( : ,m)-eigVals( : ,k1)))-(miu1(k1)/(eigVals( : ,m)-miu1(k1)));
%     end
%     phi(m) = phi(m)+1;
% end
% for m = M-K+1:M
%     for k2 = 1:M-K
%         phi(m) = phi(m)+(eigVals( : ,k2)/(eigVals( : ,m)-eigVals( : ,k2)))-(miu1(k2)/(eigVals( : ,m)-miu1(k2)));
%     end
%     phi(m) = -phi(m);
% end
% 
% theta = [45 50 47.5];
% A = exp(-1i.*2*pi*d.'*sind(theta)/lambda);
% 
% cost_g = zeros();
%     for m = 1:M
%         cost_g = cost_g+phi(m)*A'*eigVecs( : ,m)*eigVecs( : ,m)'*A;
%     end
% cost_g = abs(diag(cost_g));
% 
% syms x;
% sigma = u*T;
% % kk = -100:5:0;
% % p_kk = u*cost_g+exp(-kk^2/(2*sigma))/(sqrt(2*pi*N*sigma));
% for i = 1:3
%     P_res(i) = int(u(i)*cost_g(i)+exp(-x^2/(2*sigma(i)))/(sqrt(2*pi*N*sigma(i))) ,-100, 0);
% end
% P_res