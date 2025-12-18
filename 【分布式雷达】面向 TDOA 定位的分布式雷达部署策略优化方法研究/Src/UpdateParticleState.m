%% ------------------------------------函数说明-------------------------------------
%% 功能：更新粒子的速度和位置，并根据边界限制粒子
%% Author：冯柯维
%% 输入：
% Para：参数结构体
% EdgePoint：所有KS的下边缘点，[KS1 x, KS1 y, KS1 z; ... ; KSN x, KSN y, KSN z]
% Swarm：种群结构体
% RDA：雷达部署区结构体
% Circle: 边界圆结构体
%% 输出：
% UpdatedSwarm：更新后的种群结构体
%% 时间：2024.11.12
%% 函数主体
function UpdatedSwarm = UpdateParticleState(Para, EdgePoints, Swarm, RDA, Circle)
	% 获取参数
    N = Para.ParticleNum;% 粒子数量
	RadarNum = Para.RadarNum;% 雷达数
	RadarOptDim = Para.RadarOptDim;% 雷达优化维数

	r1 = rand(1);% 个体学习随机数
	r2 = rand(1);% 全局学习随机数

	% 速度
	Swarm.Velocity = Para.w_v * Swarm.Velocity + Para.c1* r1 * (Swarm.IndividualOpt - Swarm.Particle) + ... 
						Para.c2 * r2 * (Swarm.GlobalOpt - Swarm.Particle);% 速度更新
	Swarm.Velocity(Swarm.Velocity(:, :, 1:2) > Para.VelocityLimit) = Para.VelocityLimit;% 查询超出限制值的速度并限制
	Swarm.Velocity(Swarm.Velocity(:, :, 1:2) < -Para.VelocityLimit) = -Para.VelocityLimit;
	LogicIndices = cat(RadarOptDim, false(N, RadarNum, RadarOptDim-1), Swarm.Velocity(:, :, 3) > Para.AngularVelocityLimit);% 查询超出限制值的角速度
	Swarm.Velocity(LogicIndices) = Para.AngularVelocityLimit;% 限制
	LogicIndices = cat(RadarOptDim, false(N, RadarNum, RadarOptDim-1), Swarm.Velocity(:, :, 3) < -Para.AngularVelocityLimit);
	Swarm.Velocity(LogicIndices) = -Para.AngularVelocityLimit;

	% 位置
	Swarm.Particle = Swarm.Particle + Swarm.Velocity;% 位置更新
	% x坐标
	LogicIndices = false(size(Swarm.Particle));% 初始化逻辑索引
	LogicIndices(:, :, 1) = Swarm.Particle(:, :, 1) > RDA.XRange / 2;% 对超出约束范围的y坐标的索引做标记
	Swarm.Particle(LogicIndices) = RDA.XRange / 2;% 位置约束

	LogicIndices = LogicIndices & 0;% Clear
	LogicIndices(:, :, 1) = Swarm.Particle(:, :, 1) < -RDA.XRange / 2;
	Swarm.Particle(LogicIndices) = -RDA.XRange / 2;

	% y坐标，利用x坐标和圆的参数计算y坐标的边界，并进行约束
	LC_Flag = Swarm.LocConstraintFlag;% 位置约束标志

	LogicIndices = LogicIndices & 0;
	LogicIndices(:, :, 2) = Swarm.Particle(:, :, 2) < 0;
	Swarm.Particle(LogicIndices) = 0;% 对下界做约束

	% 对于y坐标上界无特殊约束的雷达
	LogicIndices = LogicIndices & 0;
	LogicIndices(:, ~LC_Flag, 2) = Swarm.Particle(:, ~LC_Flag, 2) > RDA.YRange;
	Swarm.Particle(LogicIndices) = RDA.YRange;

	% 对于y坐标上界有特殊约束的雷达
	LogicIndices = LogicIndices & 0;
	LogicIndices(:, LC_Flag, 2) = Swarm.Particle(:, LC_Flag, 2) > ... 
							Circle.LowerBoundary(Swarm.Particle(:, LC_Flag, 1), Circle.Radius, Circle.Center);
	Swarm.Particle(LogicIndices) = Circle.LowerBoundary(Swarm.Particle(LogicIndices), Circle.Radius, Circle.Center);

	% 阵面朝向角
	SlopeAngle = zeros(N, Para.RadarNum, size(EdgePoints, 1));% 索引结构：(粒子序号, 雷达序号, 边缘点序号)
    for i = 1:size(EdgePoints, 1)
        SlopeAngle(:, :, i) = atan((EdgePoints(i, 2) - Swarm.Particle(:, :, 2)) ... 
                            ./ (EdgePoints(i, 1) - Swarm.Particle(:, :, 1)));% 计算KS边缘点与雷达连线的倾斜角
    end

    % 记录角度小于0的值，将atan返回值范围移动到0~pi上
    SlopeAngle(SlopeAngle < 0) = SlopeAngle(SlopeAngle < 0) + pi;

    % 利用LC_Flag对节点的划分，首先对不能集体调整阵面朝向的节点进行约束
    LogicIndices_Angle = false(N, RadarNum, size(EdgePoints, 1));
    for i = find(~LC_Flag)
    	Index = find(Swarm.PairStrategy(:, i));% 计算节点i需要覆盖的KS的索引

    	LogicIndices = LogicIndices & 0;% Clear
        LogicIndices_Angle = LogicIndices_Angle & 0;
    	LogicIndices(:, i, 3) = Swarm.Particle(:, i, 3) > SlopeAngle(:, i, 2*Index(end)) + Para.MaxAngleAzi / 2;
    	LogicIndices_Angle(:, i, 2*Index(end)) = LogicIndices(:, i, 3);
    	Swarm.Particle(LogicIndices) = SlopeAngle(LogicIndices_Angle) + Para.MaxAngleAzi / 2;

    	LogicIndices = LogicIndices & 0;
    	LogicIndices_Angle = LogicIndices_Angle & 0;
    	LogicIndices(:, i, 3) = Swarm.Particle(:, i, 3) < SlopeAngle(:, i, 2*Index(1)-1) - Para.MaxAngleAzi / 2;
    	LogicIndices_Angle(:, i, 2*Index(1)-1) = LogicIndices(:, i, 3);
    	Swarm.Particle(LogicIndices) = SlopeAngle(LogicIndices_Angle) - Para.MaxAngleAzi / 2;
    end

    % 然后对可以集体调整阵面朝向的节点进行约束
    Index = [1, Para.RadiationNum];

    LogicIndices = LogicIndices & 0;% Clear
    LogicIndices_Angle = LogicIndices_Angle & 0;
    LogicIndices(:, LC_Flag, 3) = Swarm.Particle(:, LC_Flag, 3) > SlopeAngle(:, LC_Flag, 2*Index(end)) + Para.MaxAngleAzi / 2;
    LogicIndices_Angle(:, LC_Flag, 2*Index(end)) = LogicIndices(:, LC_Flag, 3);
    Swarm.Particle(LogicIndices) = SlopeAngle(LogicIndices_Angle) + Para.MaxAngleAzi / 2;

    LogicIndices = LogicIndices & 0;
    LogicIndices_Angle = LogicIndices_Angle & 0;
    LogicIndices(:, LC_Flag, 3) = Swarm.Particle(:, LC_Flag, 3) < SlopeAngle(:, LC_Flag, 2*Index(1)-1) - Para.MaxAngleAzi / 2;
    LogicIndices_Angle(:, LC_Flag, 2*Index(1)-1) = LogicIndices(:, LC_Flag, 3);
    Swarm.Particle(LogicIndices) = SlopeAngle(LogicIndices_Angle) - Para.MaxAngleAzi / 2;

    % 更新Swarm
	UpdatedSwarm = Swarm;
end