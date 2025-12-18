%{
 论文复现：J. Xu, W. -Q. Wang and R. Gui, "Computational Efficient DOA, DOD, and Doppler Estimation Algorithm for MIMO Radar," in IEEE Signal Processing Letters, vol. 26, no. 1, pp. 44-48, Jan. 2019, doi: 10.1109/LSP.2018.2879546.
 复现时间：2024.10.21.pm - 2024.10.22.am
 复现人：知乎云烟
%}
clc; clear; close all; % 清空命令窗口、清除变量、关闭所有图形窗口

%% 定义雷达系统参数
M = 8; % 发射天线数量
N = 4; % 接收天线数量
phi0 = pi/10; % 离开角 (假设值)  DOD
theta0 = 2*pi/5; % 到达角 (假设值)  DOA
omega0 = pi/5; % 多普勒频移 (假设值)
ksi = [ 0.8 0.2].'; % 目标、干扰的RCS

K = 100; % 快照数量
SNR = 10; % 信噪比 (dB)
nd = 100; % 多普勒频率搜索网格数量
nphi = 180; % DOD搜索网格数量
ntheta = 180; % DOA搜索网格数量

% 噪声和干扰假设
sigma_n = 1; % 噪声方差
sigma_i = 1; % 干扰方差
theta_i = -pi/5; % 干扰角度

% 发射和接收阵列导向向量
a_phi = @(phi) exp(1j * (0:M-1)' * phi); % 离开角方向的发射阵列导向向量
b_theta = @(theta) exp(1j * (0:N-1)' * theta); % 到达角方向的接收阵列导向向量

%%   回波信号模型、协方差矩阵
X = zeros(M*N, K); % 初始化观测矩阵   (2)
G = zeros(M, K);
N_matrix = zeros(M*N, K); % 噪声矩阵 
for kk = 1:K
    G(:, kk) = sigma_i*randn(M,1);
    N_matrix(:, kk) = sigma_n * randn(M*N, 1);

    % 雷达回波信号 (包括噪声和干扰)    (1)与(2)
    X(:, kk) = ksi(1)*kron( b_theta(theta0), a_phi(phi0) ) * exp(1j * omega0 * kk) + ... 
              ksi(2)*kron( b_theta(theta_i), G(:, kk) ) + N_matrix(:, kk);
end
R_X = (1/K) * (X * X'); % 协方差矩阵

%%  多普勒频率估计 (一维搜索)    （7）
doppler_grid = linspace(-180, 180, nd); % 多普勒频率搜索网格，角度制
doppler_grid_rad = deg2rad(doppler_grid); % 将多普勒频率转换为弧度制
d = @(omega) mean( X .* exp(-1j * omega * (1:K)), 2 ); % 论文中的d(w)

cost_doppler = zeros(1, nd);
for i = 1:nd
    omega = doppler_grid_rad(i);
    cost_doppler(i) = real( d(omega)' * inv(R_X) * d(omega) ); % 代价函数   （7） 
end
[~, idx] = max(cost_doppler); % 寻找最大的代价函数的索引  （7）
omega_hat = doppler_grid_rad(idx); % 多普勒频率估计  （7）

fprintf('1.多普勒频率估计结果:\n');
fprintf('-----------------------\n');
fprintf('| 参数名\t\t | 值 (Hz)\t |\n');
fprintf('-----------------------\n');
fprintf('| 期望多普勒频率\t | %.3f\t |\n', omega0);
fprintf('| 估计多普勒频率\t | %.3f\t |\n', omega_hat);
fprintf('-----------------------\n\n');

% 绘制多普勒频率的图像
hf1 =figure('Position', [100, 100, 800, 500]); % 设置图像大小和位置
plot(doppler_grid_rad, 10*log10(cost_doppler/max(cost_doppler)), 'LineWidth', 2, 'Color', [0.2, 0.4, 0.8]); % 调整线宽和颜色
hold on;
plot(omega0, 0, 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r'); % 标记真实值
plot(omega_hat, 0, 'go', 'MarkerSize', 8, 'MarkerFaceColor', 'g'); % 标记估计值
xlim([doppler_grid_rad(1) doppler_grid_rad(end)]);
ylim([-30 5]); % 设置y轴范围
xlabel('Doppler Frequency / rad', 'FontSize', 12);
ylabel('Normalized Cost Function / dB', 'FontSize', 12);
title('Doppler Frequency Estimation', 'FontSize', 14, 'FontWeight', 'bold');
grid on; % 添加网格线
grid minor; % 添加次要网格线
legend('Cost Function', 'True Value', 'Estimated Value', 'Location', 'best'); % 添加图例
set(gca, 'FontSize', 10, 'LineWidth', 1.2); % 设置坐标轴字体大小和线宽

%% DOD估计

% DOD的参数准备
% 参数Y  (13)
ksi0_tilde = ksi(1)/K*sum( exp( 1j*( omega0-omega_hat )*( 1:K ).' ) );
beta0 = ksi0_tilde * b_theta(theta0);
g_tilde = 1/K*sum( G.*exp( -1j*omega_hat*( 1:K ) ), 2 );

N_tilde_pre = 1/K*sum( N_matrix.*exp( -1j*omega_hat*( 1:K ) ), 2 );
N_tilde_pre1 = N_tilde_pre.';
N_tilde = zeros( M,N );
for ii = 1:N
    N_tilde( :,ii ) = N_tilde_pre1( ( (ii-1)*M+1 ):( (ii)*M )  ).';
end

Y = beta0*a_phi(phi0).' + ksi(2)*b_theta(theta_i)*g_tilde.' + N_tilde.'; % 向量化后的目标回波数据  (13)
R_Y = 1/M*( Y*Y' ); % 处理后的数据的协方差矩阵

% v_phi = @(phi) 1/M*Y*conj( a_phi );  该写法不对，故换成下面那种
v_phi = @(phi) 1/M*Y*conj( exp(1j * (0:M-1)' * phi) );

% DOD (一维搜索)  (17)
dod_grid = linspace(-180, 180, nphi); % DOD搜索网格，角度制
dod_grid_rad = deg2rad(dod_grid); % 将角度转换为弧度
cost_dod = zeros(1, nphi); % DOD的代价函数
for ii = 1:nphi
    phi = dod_grid_rad(ii);
    v_phi_temp = v_phi(phi);
    
    cost_dod(ii) = abs( v_phi_temp'*inv(R_Y)*v_phi_temp ); % (17)
end
[~, idx] = max(cost_dod);
phi_hat = dod_grid_rad(idx); % 离开角估计

fprintf('2.DOD估计结果:\n');
fprintf('-----------------------\n');
fprintf('| 参数名\t\t | 值 (rad)\t |\n');
fprintf('-----------------------\n');
fprintf('| 期望DOD\t | %.3f\t |\n', phi0);
fprintf('| 估计DOD\t | %.3f\t |\n', phi_hat);
fprintf('-----------------------\n\n');

% 绘制DOD的图像
hf2 =figure('Position', [100, 100, 800, 500]); % 设置图像大小和位置
plot(dod_grid_rad, 10*log10(cost_dod/max(cost_dod)), 'LineWidth', 2, 'Color', [0.8, 0.2, 0.2]); % 调整线宽和颜色
hold on;
plot(phi0, 0, 'bo', 'MarkerSize', 8, 'MarkerFaceColor', 'b'); % 标记真实值
plot(phi_hat, 0, 'go', 'MarkerSize', 8, 'MarkerFaceColor', 'g'); % 标记估计值
xlim([dod_grid_rad(1) dod_grid_rad(end)]);
ylim([-30 5]); % 设置y轴范围
xlabel('DOD Angle / rad', 'FontSize', 12);
ylabel('Normalized Cost Function / dB', 'FontSize', 12);
title('DOD Estimation', 'FontSize', 14, 'FontWeight', 'bold');
grid on; % 添加网格线
grid minor; % 添加次要网格线
legend('Cost Function', 'True Value', 'Estimated Value', 'Location', 'best'); % 添加图例
set(gca, 'FontSize', 10, 'LineWidth', 1.2); % 设置坐标轴字体大小和线宽

%% DOA估计

% DOA的参数准备
beta_hat_u = v_phi(phi_hat); % (18)
Q_tilde = R_Y - beta_hat_u*beta_hat_u' ; % (19)

% DOA (一维搜索)
doa_grid = linspace(-180, 180, ntheta); % DOA搜索网格，角度制
doa_grid_rad = deg2rad(doa_grid); % 将角度转换为弧度
cost_doa = zeros(1, ntheta);
for i = 1:ntheta
    theta = doa_grid_rad(i);
    b_theta_temp = b_theta(theta);

    cost_doa(i) = abs( b_theta_temp' * inv(Q_tilde) * beta_hat_u)^2 ...
                   /( b_theta_temp' *inv(Q_tilde)* b_theta_temp );
    cost_doa(i) = abs( cost_doa(i) );
end
[~, idx] = max(cost_doa);
theta_hat = doa_grid_rad(idx); % 到达角估计

fprintf('3.DOA估计结果:\n');
fprintf('-----------------------\n');
fprintf('| 参数名\t\t | 值 (rad)\t |\n');
fprintf('-----------------------\n');
fprintf('| 期望DOA\t | %.3f\t |\n', theta0);
fprintf('| 估计DOA\t | %.3f\t |\n', theta_hat);
fprintf('-----------------------\n\n');

% 绘制DOA的图像
hf3 =figure('Position', [100, 100, 800, 500]); % 设置图像大小和位置
plot(doa_grid_rad, 10*log10(cost_doa/max(cost_doa)), 'LineWidth', 2, 'Color', [0.2, 0.7, 0.2]); % 调整线宽和颜色
hold on;
plot(theta0, 0, 'mo', 'MarkerSize', 8, 'MarkerFaceColor', 'm'); % 标记真实值
plot(theta_hat, 0, 'go', 'MarkerSize', 8, 'MarkerFaceColor', 'g'); % 标记估计值
xlim([doa_grid_rad(1) doa_grid_rad(end)]);
ylim([-30 5]); % 设置y轴范围
xlabel('DOA Angle / rad', 'FontSize', 12);
ylabel('Normalized Cost Function / dB', 'FontSize', 12);
title('DOA Estimation', 'FontSize', 14, 'FontWeight', 'bold');
grid on; % 添加网格线
grid minor; % 添加次要网格线
legend('Cost Function', 'True Value', 'Estimated Value', 'Location', 'best'); % 添加图例
set(gca, 'FontSize', 10, 'LineWidth', 1.2); % 设置坐标轴字体大小和线宽

%% 新增：不同天线数量和快拍数量下的DOA估计误差分析
% 设置要测试的参数范围
antennas_range = [4, 8, 12, 16, 20]; % 不同的天线数量
snapshots_range = [50, 100, 150, 200, 250]; % 不同的快拍数量
num_runs = 20; % 每个参数组合的运行次数

% 初始化结果矩阵
doa_error_antenna = zeros(length(antennas_range), num_runs);
doa_error_snapshot = zeros(length(snapshots_range), num_runs);

% 测试不同天线数量对DOA估计误差的影响
fprintf('计算不同天线数量下的DOA估计误差...\n');
for a_idx = 1:length(antennas_range)
    M_test = antennas_range(a_idx);
    % 修复：动态调整接收天线数量，保持与发射天线的比例关系
    N_test = M_test/2;  % 保持接收天线数为发射天线数的一半
    
    for run = 1:num_runs
        % 重新生成数据
        X_test = zeros(M_test*N_test, K);
        G_test = zeros(M_test, K);
        N_matrix_test = zeros(M_test*N_test, K);
        
        for kk = 1:K
            G_test(:, kk) = sigma_i*randn(M_test,1);
            N_matrix_test(:, kk) = sigma_n * randn(M_test*N_test, 1);
            
            % 修复：使用正确的天线数量定义导向向量函数
            a_phi_test = @(phi) exp(1j * (0:M_test-1)' * phi);
            b_theta_test = @(theta) exp(1j * (0:N_test-1)' * theta);
            
            X_test(:, kk) = ksi(1)*kron( b_theta_test(theta0), a_phi_test(phi0) ) * exp(1j * omega0 * kk) + ... 
                          ksi(2)*kron( b_theta_test(theta_i), G_test(:, kk) ) + N_matrix_test(:, kk);
        end
        
        % 计算协方差矩阵
        R_X_test = (1/K) * (X_test * X_test');
        
        % 多普勒频率估计
        cost_doppler_test = zeros(1, nd);
        for i = 1:nd
            omega = doppler_grid_rad(i);
            cost_doppler_test(i) = real( mean( X_test .* exp(-1j * omega * (1:K)), 2 )' * inv(R_X_test) * mean( X_test .* exp(-1j * omega * (1:K)), 2 ) );
        end
        [~, idx] = max(cost_doppler_test);
        omega_hat_test = doppler_grid_rad(idx);
        
        % DOD估计
        ksi0_tilde_test = ksi(1)/K*sum( exp( 1j*( omega0-omega_hat_test )*( 1:K ).' ) );
        beta0_test = ksi0_tilde_test * b_theta_test(theta0);  % 使用测试用的接收天线数
        g_tilde_test = 1/K*sum( G_test.*exp( -1j*omega_hat_test*( 1:K ) ), 2 );
        
        N_tilde_pre_test = 1/K*sum( N_matrix_test.*exp( -1j*omega_hat_test*( 1:K ) ), 2 );
        N_tilde_pre1_test = N_tilde_pre_test.';
        N_tilde_test = zeros( M_test,N_test );  % 使用正确的维度
        for ii = 1:N_test
            N_tilde_test( :,ii ) = N_tilde_pre1_test( ( (ii-1)*M_test+1 ):( (ii)*M_test )  ).';
        end
        
        % 修复：确保矩阵乘法维度匹配
        Y_test = beta0_test*a_phi_test(phi0).' + ksi(2)*b_theta_test(theta_i)*g_tilde_test.' + N_tilde_test.';
        R_Y_test = 1/M_test*( Y_test*Y_test' );
        
        v_phi_test = @(phi) 1/M_test*Y_test*conj( exp(1j * (0:M_test-1)' * phi) );
        
        cost_dod_test = zeros(1, nphi);
        for ii = 1:nphi
            phi = dod_grid_rad(ii);
            v_phi_temp_test = v_phi_test(phi);
            cost_dod_test(ii) = abs( v_phi_temp_test'*inv(R_Y_test)*v_phi_temp_test );
        end
        [~, idx] = max(cost_dod_test);
        phi_hat_test = dod_grid_rad(idx);
        
        % DOA估计
        beta_hat_u_test = v_phi_test(phi_hat_test);
        Q_tilde_test = R_Y_test - beta_hat_u_test*beta_hat_u_test';
        
        cost_doa_test = zeros(1, ntheta);
        for i = 1:ntheta
            theta = doa_grid_rad(i);
            % 使用测试用的接收天线数定义导向向量
            b_theta_temp_test = b_theta_test(theta);
            
            cost_doa_test(i) = abs( b_theta_temp_test' * inv(Q_tilde_test) * beta_hat_u_test)^2 ...
                           /( b_theta_temp_test' *inv(Q_tilde_test)* b_theta_temp_test );
            cost_doa_test(i) = abs( cost_doa_test(i) );
        end
        [~, idx] = max(cost_doa_test);
        theta_hat_test = doa_grid_rad(idx);
        
        % 计算误差
        doa_error_antenna(a_idx, run) = abs(theta_hat_test - theta0);
    end
end

% 测试不同快拍数量对DOA估计误差的影响
fprintf('计算不同快拍数量下的DOA估计误差...\n');
for s_idx = 1:length(snapshots_range)
    K_test = snapshots_range(s_idx);
    
    for run = 1:num_runs
        % 重新生成数据
        X_test = zeros(M*N, K_test);
        G_test = zeros(M, K_test);
        N_matrix_test = zeros(M*N, K_test);
        
        for kk = 1:K_test
            G_test(:, kk) = sigma_i*randn(M,1);
            N_matrix_test(:, kk) = sigma_n * randn(M*N, 1);
            
            X_test(:, kk) = ksi(1)*kron( b_theta(theta0), a_phi(phi0) ) * exp(1j * omega0 * kk) + ... 
                          ksi(2)*kron( b_theta(theta_i), G_test(:, kk) ) + N_matrix_test(:, kk);
        end
        
        % 计算协方差矩阵
        R_X_test = (1/K_test) * (X_test * X_test');
        
        % 多普勒频率估计
        cost_doppler_test = zeros(1, nd);
        for i = 1:nd
            omega = doppler_grid_rad(i);
            cost_doppler_test(i) = real( mean( X_test .* exp(-1j * omega * (1:K_test)), 2 )' * inv(R_X_test) * mean( X_test .* exp(-1j * omega * (1:K_test)), 2 ) );
        end
        [~, idx] = max(cost_doppler_test);
        omega_hat_test = doppler_grid_rad(idx);
        
        % DOD估计
        ksi0_tilde_test = ksi(1)/K_test*sum( exp( 1j*( omega0-omega_hat_test )*( 1:K_test ).' ) );
        beta0_test = ksi0_tilde_test * b_theta(theta0);
        g_tilde_test = 1/K_test*sum( G_test.*exp( -1j*omega_hat_test*( 1:K_test ) ), 2 );
        
        N_tilde_pre_test = 1/K_test*sum( N_matrix_test.*exp( -1j*omega_hat_test*( 1:K_test ) ), 2 );
        N_tilde_pre1_test = N_tilde_pre_test.';
        N_tilde_test = zeros( M,N );
        for ii = 1:N
            N_tilde_test( :,ii ) = N_tilde_pre1_test( ( (ii-1)*M+1 ):( (ii)*M )  ).';
        end
        
        Y_test = beta0_test*a_phi(phi0).' + ksi(2)*b_theta(theta_i)*g_tilde_test.' + N_tilde_test.';
        R_Y_test = 1/M*( Y_test*Y_test' );
        
        v_phi_test = @(phi) 1/M*Y_test*conj( exp(1j * (0:M-1)' * phi) );
        
        cost_dod_test = zeros(1, nphi);
        for ii = 1:nphi
            phi = dod_grid_rad(ii);
            v_phi_temp_test = v_phi_test(phi);
            cost_dod_test(ii) = abs( v_phi_temp_test'*inv(R_Y_test)*v_phi_temp_test );
        end
        [~, idx] = max(cost_dod_test);
        phi_hat_test = dod_grid_rad(idx);
        
        % DOA估计
        beta_hat_u_test = v_phi_test(phi_hat_test);
        Q_tilde_test = R_Y_test - beta_hat_u_test*beta_hat_u_test';
        
        cost_doa_test = zeros(1, ntheta);
        for i = 1:ntheta
            theta = doa_grid_rad(i);
            b_theta_temp_test = b_theta(theta);
            
            cost_doa_test(i) = abs( b_theta_temp_test' * inv(Q_tilde_test) * beta_hat_u_test)^2 ...
                           /( b_theta_temp_test' *inv(Q_tilde_test)* b_theta_temp_test );
            cost_doa_test(i) = abs( cost_doa_test(i) );
        end
        [~, idx] = max(cost_doa_test);
        theta_hat_test = doa_grid_rad(idx);
        
        % 计算误差
        doa_error_snapshot(s_idx, run) = abs(theta_hat_test - theta0);
    end
end

% 计算平均误差和标准偏差
mean_error_antenna = mean(doa_error_antenna, 2);
std_error_antenna = std(doa_error_antenna, 0, 2);
mean_error_snapshot = mean(doa_error_snapshot, 2);
std_error_snapshot = std(doa_error_snapshot, 0, 2);

% 绘制天线数量对DOA估计误差的影响
hf4 =figure('Position', [100, 100, 800, 500]);
errorbar(antennas_range, mean_error_antenna, std_error_antenna, 'LineWidth', 2, 'Marker', 'o', 'MarkerSize', 8, 'MarkerFaceColor', 'b');
xlabel('Number of Antennas', 'FontSize', 12);
ylabel('DOA Estimation Error (rad)', 'FontSize', 12);
title('Effect of Antenna Number on DOA Estimation Error', 'FontSize', 14, 'FontWeight', 'bold');
grid on;
grid minor;
set(gca, 'FontSize', 10, 'LineWidth', 1.2);

% 绘制快拍数量对DOA估计误差的影响
hf5 =figure('Position', [100, 100, 800, 500]);
errorbar(snapshots_range, mean_error_snapshot, std_error_snapshot, 'LineWidth', 2, 'Marker', 's', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
xlabel('Number of Snapshots', 'FontSize', 12);
ylabel('DOA Estimation Error (rad)', 'FontSize', 12);
title('Effect of Snapshot Number on DOA Estimation Error', 'FontSize', 14, 'FontWeight', 'bold');
grid on;
grid minor;
set(gca, 'FontSize', 10, 'LineWidth', 1.2);


%% 新增：自动保存图像为300dpi
% 创建保存目录（如果不存在）
if ~exist('results', 'dir')
    mkdir('results');
end
% 保存所有图形为300dpi的PNG文件
saveas(hf1, fullfile('results', 'doppler_estimation.png'), 'png');
saveas(hf2, fullfile('results', 'dod_estimation.png'), 'png');
saveas(hf3, fullfile('results', 'doa_estimation.png'), 'png');
saveas(hf4, fullfile('results', 'doa_error_vs_antennas.png'), 'png');
saveas(hf5, fullfile('results', 'doa_error_vs_snapshots.png'), 'png');

% 导出高分辨率图像
print(hf1, fullfile('results', 'doppler_estimation_highres.png'), '-dpng', '-r300');
print(hf2, fullfile('results', 'dod_estimation_highres.png'), '-dpng', '-r300');
print(hf3, fullfile('results', 'doa_estimation_highres.png'), '-dpng', '-r300');
print(hf4, fullfile('results', 'doa_error_vs_antennas_highres.png'), '-dpng', '-r300');
print(hf5, fullfile('results', 'doa_error_vs_snapshots_highres.png'), '-dpng', '-r300');

fprintf('\n所有图像已保存至 results 文件夹，包含标准分辨率和300dpi高分辨率版本。\n');