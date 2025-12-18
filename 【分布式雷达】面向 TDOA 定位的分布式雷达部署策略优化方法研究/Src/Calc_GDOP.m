%% ------------------------------------函数说明-------------------------------------
%% 功能：基于TDOA定位算法，计算目标点的GDOP
% --------输入--------
% Stations：雷达节点坐标（XYZ），大小：N*3
% Target：目标网格点坐标，大小：1*3
% TotalError：整体误差功率
% dx：站址误差标准差，单位：m
% --------输出--------
% GDOP：目标网格点的GDOP值
%% 函数主体
function GDOP = Calc_GDOP(Stations, Target, TotalError, dx)
	RadarNum = size(Stations, 1);% 雷达节点个数

	% 目标GR源与雷达之间的三维距离
	R = zeros(RadarNum, 1);% 雷达站点与网格点的距离
	for i = 1:RadarNum
		R(i) = norm(Target - Stations(i, :));
	end

	% 几何位置关系参量
	f = (Target - Stations) ./ R;

	% 几何位置矩阵
	F = f(1:end-1, :) - f(end, :);% F在f的基础上，第一列减去最后一列的[fx, fy, fz]

	% 站址误差系数矩阵
	M = zeros(RadarNum-1, 3*RadarNum);
	for i = 1:RadarNum-1
		for j = 1:3*RadarNum
			if j <= 3
				M(i, j) = f(end, j);
			elseif i == floor((j-1)/3)
				M(i, j) = -f(i, mod(j-1, 3)+1);
			else
				M(i, j) = 0;
			end
		end
	end

	% TDOA测量误差协方差矩阵
	P_dR = diag(TotalError);

	% 站址误差协方差矩阵
	P_ds = diag(dx^2.*ones(3*RadarNum, 1));

	% 定位误差的协方差矩阵
	B = pinv(F'*F) * F';
	P_du = B*(P_dR+M*P_ds*M')*B';

	% GDOP值
	GDOP = sqrt(trace(P_du));
end
