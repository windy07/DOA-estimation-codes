%% ------------------------------------函数说明-------------------------------------
%% Author: 冯柯维
%% 时间: 2025.02.25
%% 功能: 根据相对基学习原理，获得粒子的反向位置
% --------输入：--------
% Para: 参数结构体
% EdgePoints: 边缘点坐标
% Swarm: 种群结构体
% RDA: 雷达部署区结构体
% Circle: 边界圆结构体
% --------输出：--------
% OppsPosition: 粒子反向位置
%% 函数主体
function OppsPosition = func_GetOppositePosition(Para, EdgePoints, Swarm, RDA, Circle)
	N = Para.ParticleNum;% 粒子数量
	OppsPosition = zeros(size(Swarm.Particle));

	% x坐标
	OppsPosition(:, :, 1) = RDA.X(1) + RDA.X(end) - Swarm.Particle(:, :, 1);
	LC_Flag = Swarm.LocConstraintFlag;% 位置约束标志

	% y坐标
	OppsPosition(:, ~LC_Flag, 2) = RDA.Y(1) + RDA.Y(end) - Swarm.Particle(:, ~LC_Flag, 2);

	CoorLimit_Y = Circle.LowerBoundary(Swarm.Particle(:, LC_Flag, 1), Circle.Radius, Circle.Center);% y坐标上界约束
	OppsPosition(:, LC_Flag, 2) = RDA.Y(1) + CoorLimit_Y - mod(Swarm.Particle(:, LC_Flag, 2), CoorLimit_Y - RDA.Y(1));

	% 阵面朝向
	SlopeAngle = zeros(N, Para.RadarNum, size(EdgePoints, 1));% 索引结构：(粒子序号, 雷达序号, 边缘点序号)
	for i = 1:size(EdgePoints, 1)
        SlopeAngle(:, :, i) = atan((EdgePoints(i, 2) - Swarm.Particle(:, :, 2)) ... 
                            ./ (EdgePoints(i, 1) - Swarm.Particle(:, :, 1)));% 计算KS边缘点与雷达连线的倾斜角
    end

    % 记录角度小于0的值，将atan返回值范围移动到0~pi上
    SlopeAngle(SlopeAngle < 0) = SlopeAngle(SlopeAngle < 0) + pi;

    % 利用LC_Flag对节点的划分，首先对不能集体调整阵面朝向的节点进行约束
    for i = find(~LC_Flag)
    	Index = find(Swarm.PairStrategy(:, i));% 计算节点i需要覆盖的KS的索引
    	OppsPosition(:, i, 3) = SlopeAngle(:, i, 2*Index(1)-1) + SlopeAngle(:, i, 2*Index(end)) - Swarm.Particle(:, i, 3);
    end

    Index = [1, Para.RadiationNum];
    OppsPosition(:, LC_Flag, 3) = SlopeAngle(:, LC_Flag, 2*Index(1)-1) + SlopeAngle(:, LC_Flag, 2*Index(end)) - Swarm.Particle(:, LC_Flag, 3);
end