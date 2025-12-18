%% ------------------------------------函数说明-------------------------------------
%% Author: 冯柯维
%% 时间: 2025.03.03
%% 功能: 计算解集的的世代距离
% --------输入：--------
% NormBound: 归一化边界
% MasterPoints: 主控档案点
% RefPoints: 参考点
% --------输出：--------
% GD: 世代距离
%% 函数主体
function GD = Calc_GenerationDistance(NormBound, MasterPoints, RefPoints)
	% 归一化
	MasterPoints = MasterPoints ./ NormBound;
	RefPoints = RefPoints ./ NormBound;

	% 计算GD
	D = min(pdist2(MasterPoints, RefPoints), [], 2);
	GD = norm(D) / length(D);
end