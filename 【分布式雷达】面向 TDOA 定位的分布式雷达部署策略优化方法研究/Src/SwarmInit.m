%% ------------------------------------函数说明-------------------------------------
%% 功能：初始化种群
%% Author：冯柯维
%% 输入：
% N：粒子数量
% EdgePoints：所有KS的下边缘点，[KS1 x, KS1 y, KS1 z; ... ; KSN x, KSN y, KSN z]
% Para：参数结构体
% PairStrategy：节点-KS配对策略
% RDA：雷达部署区结构体
% Circle：圆结构体
%% 输出：
% Swarm：初始化后的种群结构体
%% 时间：2024.11.12
%% 函数主体
function Swarm = SwarmInit(N, EdgePoints, Para, PairStrategy, RDA, Circle)
	PairStrategy = reshape(PairStrategy, Para.RadiationNum, Para.RadarNum);

	% 初始化基本参数
	Swarm.Particle = rand(N, Para.RadarNum, Para.RadarOptDim);% 定义粒子（粒子数，雷达数，优化维度）
	% Swarm{i}.Velocity = 1e3*rand(N, Para.RadarNum, 3);% 种群的速度
	Swarm.Velocity = zeros(N, Para.RadarNum, Para.RadarOptDim);% 种群的速度
	Swarm.CRLB_Fitness = zeros(N, 1);% 记录当前迭代下粒子的定位性能适应度值
	Swarm.CR_Fitness = zeros(N, 1);% 记录当前迭代下粒子的监视性能适应度值
	Swarm.CRLB_HistIndividualOptFitness = inf * ones(N, 1);% 记录粒子的定位性能历史最优适应度值
	Swarm.CR_HistIndividualOptFitness = inf * ones(N, 1);% 记录粒子的监视性能历史最优适应度值
	Swarm.CRLB_OptFitness = zeros(Para.Iterations, 1);% 种群迭代过程中定位性能最优适应度值
	Swarm.CR_OptFitness = zeros(Para.Iterations, 1);% 种群迭代过程中监视性能最优适应度值
	Swarm.IndividualOpt = zeros(N, Para.RadarNum, Para.RadarOptDim);% 种群迭代过程中的个体最优
	Swarm.GlobalOpt = zeros(1, Para.RadarNum, Para.RadarOptDim);% 种群迭代过程中的全局最优

	% 初始化特殊参数
	Swarm.PairStrategy = PairStrategy;% 节点-KS配对策略
	Swarm.LocConstraintFlag = PairStrategy(1, :) & PairStrategy(end, :);% 对需要做位置约束的节点做标记，本程序中这些节点覆盖全部KS
	LC_Flag = Swarm.LocConstraintFlag;

	% 使粒子随机分布在优化空间中
	% x坐标
	Swarm.Particle(:, :, 1) = RDA.XRange * (Swarm.Particle(:, :, 1) - 0.5);% RDA
	
    % % ********** Debug Start **********
	% Swarm.Particle(1, :, :) = [0,      0,      0.01; ...  % 主站设为参考节点
    %         -40,    80,      0; ...
    %         -20,    0,      0; ...
    %         40,     50,      0; ... 
    %         20,     50,      0] * 1e3;
	% % **********  Debug End  **********
    
	% y坐标
	Swarm.Particle(:, ~LC_Flag, 2) = RDA.YRange * Swarm.Particle(:, ~LC_Flag, 2);% RDA
	Swarm.Particle(:, LC_Flag, 2) = Circle.LowerBoundary(Swarm.Particle(:, LC_Flag, 1), Circle.Radius, Circle.Center) .* ... 
										Swarm.Particle(:, LC_Flag, 2);% JDA

	% 阵面朝向角，按照雷达-KS分配策略对阵面朝向角进行初始化
	SlopeAngle = zeros(N, Para.RadarNum, size(EdgePoints, 1));% 索引结构：(粒子序号, 雷达序号, 边缘点序号)
    for i = 1:size(EdgePoints, 1)
        SlopeAngle(:, :, i) = atan((EdgePoints(i, 2) - Swarm.Particle(:, :, 2)) ... 
                            ./ (EdgePoints(i, 1) - Swarm.Particle(:, :, 1)));% 计算KS边缘点与雷达连线的倾斜角
    end

    % 记录角度小于0的值，将atan返回值范围移动到0~pi上
    LogicIndices = SlopeAngle < 0;
    SlopeAngle(LogicIndices) = SlopeAngle(LogicIndices) + pi;

    % 利用LC_Flag对节点的划分，首先对不能集体调整阵面朝向的节点进行处理
    for i = find(~LC_Flag)
    	Index = find(Swarm.PairStrategy(:, i));% 计算节点i需要覆盖的KS的索引
    	AngleMargin = Para.MaxAngleAzi - abs(SlopeAngle(:, i, 2*Index(1)-1) - SlopeAngle(:, i, 2*Index(end)));% 计算角度裕量
    	Swarm.Particle(:, i, 3) = AngleMargin .* (Swarm.Particle(:, i, 3) - 0.5) + ... 		% 随机项
    								(SlopeAngle(:, i, 2*Index(1)-1) + SlopeAngle(:, i, 2*Index(end))) / 2;% 常数项
    end

    % 然后对可以集体调整阵面朝向的节点进行处理
    Index = [1, Para.RadiationNum];% 覆盖所有KS
    AngleMargin = Para.MaxAngleAzi - abs(SlopeAngle(:, LC_Flag, 2*Index(1)-1) - SlopeAngle(:, LC_Flag, 2*Index(end)));
    AngleMargin(AngleMargin < 0) = 0;% 将角度裕量不为正的元素置零
    Swarm.Particle(:, LC_Flag, 3) = AngleMargin .* (Swarm.Particle(:, LC_Flag, 3) - 0.5) + ... 		% 随机项
    									(SlopeAngle(:, LC_Flag, 2*Index(1)-1) + SlopeAngle(:, LC_Flag, 2*Index(end))) / 2;% 常数项
end