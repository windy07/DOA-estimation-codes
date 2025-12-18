%% ------------------------------------函数说明-------------------------------------
%% 功能：计算对RMA的覆盖率
%% Author：冯柯维
% --------输入--------
% CR_MeshX：网格化并向量化的RMA网格点x坐标
% CR_MeshY：网格化并向量化的RMA网格点y坐标
% Particle：布阵方案
% RMA：RMA数据结构体
% MaxAngleAzi：雷达方位向最大扫描范围
% --------输出--------
% CR：RMA覆盖率
% CR_Fitness：CR指标适应度值
% CoveredNum：RMA网格点覆盖情况
%% 时间：2024.11.12
%% 函数主体
function [CR_Fitness, CR, CoveredNum] = Calc_RMA_CR(CR_MeshX, CR_MeshY, Particle, RMA, MaxAngleAzi)
	SlopeAngle = atan((CR_MeshY - Particle(:, 2)') ./ (CR_MeshX - Particle(:, 1)'));% 计算网格点与雷达连线的倾斜角
	LogicIndices = SlopeAngle < 0;
	SlopeAngle(LogicIndices) = SlopeAngle(LogicIndices) + pi;
	Angle = abs(SlopeAngle - Particle(:, 3)');% 计算网格点与雷达指向线的夹角
	CoveredNum = reshape(sum(Angle <= MaxAngleAzi/2, 2), length(RMA.Y), length(RMA.X));% 记录每个网格点有多少雷达指向
	CR_Fitness = sum(CoveredNum <= 1, 'all') / RMA.GridNum;
	CR = 1 - CR_Fitness; 
end
