%% ------------------------------------函数说明-------------------------------------
%% 功能：基于TDOA-AOA定位算法，计算目标点克拉美罗界的迹，并开根号，相当于计算定位误差
% --------输入--------
% Stations：雷达节点坐标（XYZ），大小：N*3
% Target：目标网格点坐标，大小：1*3
% TotalError：仪器测量误差
% --------输出--------
% LocErr：定位误差
%% 函数主体
function LocErr = Calc_SqrtCRLB_A(Stations, Target, TotalError)
	c = 3e8;
	RadarNum = size(Stations, 1);% 雷达节点个数

	% 获取x-xi, y-yi, z-zi, i = 0, 1, ..., N-1
	TSCoor_Distance = Target - Stations;

	% 计算距离相关变量
	R_Square = TSCoor_Distance .^ 2;
	R_3D = sqrt(sum(R_Square, 2));% 计算各个节点到目标的三维距离
	R_2D = sqrt(R_Square(:, 1) + R_Square(:, 2));% 计算节点和目标在x-y平面投影的距离
	R_2D_Square = R_Square(:, 1) + R_Square(:, 2);% 计算节点和目标在x-y平面投影距离的平方

	% TDOA FIM 矩阵相关参数
	f1 = TSCoor_Distance ./ R_3D;
	F_RDOA = f1(2:end, :) - f1(1, :);% 观测向量的雅各比矩阵，F在f的基础上，第一列减去f0x，第二列减去f0y，第三列减去f0z
	P_dR = diag((c*TotalError(1))^2 .* ones(RadarNum-1, 1));% TDOA测量误差协方差矩阵

	% AOA_Azi FIM 矩阵相关参数
	f2 = TSCoor_Distance ./ R_2D_Square;
	F_AOA_Azi = [-f2(:, 1), f2(:, 2), zeros(RadarNum, 1)];
	P_dAzi = diag(TotalError(2)^2 .* ones(RadarNum, 1));

	% AOA_Ele FIM 矩阵相关参数
	F_AOA_Ele = [-(TSCoor_Distance(:, 1) .* TSCoor_Distance(:, 3) ./ R_2D), -(TSCoor_Distance(:, 2) .* TSCoor_Distance(:, 3) ./ R_2D), R_2D] ./ sum(R_Square, 2);
	P_dEle = diag(TotalError(3)^2 .* ones(RadarNum, 1));

	% Fisher信息矩阵
	FIM = F_RDOA' / P_dR * F_RDOA + F_AOA_Azi' / P_dAzi * F_AOA_Azi + F_AOA_Ele' / P_dEle * F_AOA_Ele;

	CRLB = inv(FIM);

	LocErr = sqrt(trace(CRLB));
end
