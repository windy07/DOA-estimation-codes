%% 传统多目标粒子群优化算法
% 对雷达阵型和波束指向进行优化，确保至少有4个雷达指向一个干扰源
%% Author：冯柯维
%% 时间：2024.11.12
clear; clc; close all;
%% 读取节点-KS分配方案
FilePath = '../KS_2_Radar_5.mat';
PairStrategy = Load_PairStrategy(FilePath);

%% 基本参数
MonteCarloNum = 120;
Para = ParameterSetting();% 加载雷达相关参数
c = Para.c;% 光速
RadarNum = Para.RadarNum;% 雷达数
RadarOptDim = Para.RadarOptDim;% 优化维度

% 设置粒子群相关参数
Iterations = Para.Iterations;% 迭代次数
M = size(PairStrategy, 3);% 种群数
N = Para.ParticleNum;% 粒子数
ExternalArchivesSizeLimit = 15;% 外部档案大小

% 设置定位任务参数
Pj = Para.RadiationPower;% 辐射源发射功率，单位：W
w_Loc = [0.4; 0.6];% 定位任务权重，每个值代表对应关键子区的重要程度
dx = 1; % 站址误差，单位：m
MeasurementSD = [Para.TimeMeasurementErr, Para.MainArrayAziErr, Para.MainArrayEleErr];% 仪器测量误差标准差，包含TDOA测量误差，AOA方位角测量误差，AOA俯仰角测量误差

%% 区域划分，分为雷达部署区域（RDA）和雷达任务区域（RMA）
% 雷达总区域，坐标范围X: -100km~100km，Y: 0~280km，网格大小2km*2km
X = -180e3:2e3:180e3;
Y = 0e3:2e3:300e3;

% 雷达部署区域，部署范围80km*80km，网格大小2km*2km
RDA.X = -40e3:2e3:40e3;
RDA.Y = 0:2e3:80e3;
RDA.XRange = 80e3;% 雷达横坐标可部署长度，单位：m
RDA.YRange = 80e3;% 雷达纵坐标可部署长度，单位：m

% 雷达任务区域，总区域中减去雷达部署区
RMA.X = X(1):2e3:X(end);
RMA.Y = RDA.Y(end):2e3:Y(end);
RMA.GridNum = length(RMA.Y) * length(RMA.X);% 网格点数量

% 雷达任务区域的关键子区（Key Subareas）
KeySubareaNum = Para.RadiationNum;% 关键区域数量
KeySubareas(1).CoordinateBoundary = [-41, -16, 219, 250] * 1e3;
KeySubareas(2).CoordinateBoundary = [131, 157, 117, 143] * 1e3;
for i = 1:KeySubareaNum
    % KeySubareas(i).CoordinateBoundary = KS_Capture(Para.RadiationAzi(i), Para.MainArrayAziErr, Para.RadiationDistance, Para.RadiationDisRange);% 获取关键子区边界坐标
    KeySubareas(i).XGrid = KeySubareas(i).CoordinateBoundary(1):2e3:KeySubareas(i).CoordinateBoundary(2);% 网格点x坐标
    KeySubareas(i).YGrid = KeySubareas(i).CoordinateBoundary(3):2e3:KeySubareas(i).CoordinateBoundary(4);% 网格点y坐标
    KeySubareas(i).GridNum = length(KeySubareas(i).XGrid) * length(KeySubareas(i).YGrid);
    KeySubareas(i).CRLB = cell(M, 1);% CRLB值
end

% 雷达共同部署区(Joint Placement Area, JPA)，已知雷达最大接收角度，获取共同部署边界，至少要将3个雷达部署在共同部署区
EdgePoints = [KeySubareas(1).XGrid(1), KeySubareas(1).YGrid(1), 0; ...
             KeySubareas(1).XGrid(end), KeySubareas(1).YGrid(1), 0; ... 
             KeySubareas(2).XGrid(1), KeySubareas(2).YGrid(end), 0; ...
             KeySubareas(2).XGrid(end), KeySubareas(2).YGrid(1), 0];% 按照KS顺序进行排序
Circle = JointDeploymentArea_Capture(EdgePoints([1, end], :), Para.MaxAngleAzi, RDA);% 获取边界交点以及圆结构体

%% 预设系数及部分变量初始化
Max_CRLB_A = zeros(KeySubareaNum, 1);% 记录各KS的最大trace(CRLB)
[CR_MeshX, CR_MeshY] = meshgrid(RMA.X, RMA.Y);% 获取RMA网格点坐标
CR_MeshX = repmat(reshape(CR_MeshX, [], 1), 1, RadarNum);% 将坐标进行重复，结果大小为RMA.GridNum*RadarNum
CR_MeshY = repmat(reshape(CR_MeshY, [], 1), 1, RadarNum);

%% Debug
% Swarm = SwarmInit(N, EdgePoints, Para, PairStrategy(:, :, 3), RDA, Circle);
% FigureN = 1;
% for ii = 1:Para.ParticleNum
% 	CRLB_OptParticle = reshape(Swarm.Particle(ii, :, :), RadarNum, RadarOptDim);
% 	[~, CR, RMA.CoveredNum] = Calc_RMA_CR(CR_MeshX, CR_MeshY, CRLB_OptParticle, RMA, Para.MaxAngleAzi);
% 	% 绘制雷达任务区的监视情况
% 	cmap = [
% 	    0, 0, 0.5;  % 深蓝色
% 	    0, 0, 1;    % 蓝色
% 	    0, 0.5, 1;  % 浅蓝色
% 	    1, 0.5, 0;  % 橙色
% 	    1, 0, 0;    % 红色
% 	    0.5, 0, 0;  % 深红色
% 	];
% 	l = 500e3;
% 	EndPoint = zeros(RadarNum, 2, 2);% 射线端点，数据格式：(雷达编号，左右端点，横纵坐标)
% 	EndPoint(:, 1, 1) = CRLB_OptParticle(:, 1) + l * cos(CRLB_OptParticle(:, 3) + Para.MaxAngleAzi/2);% 左端点横坐标
% 	EndPoint(:, 2, 1) = CRLB_OptParticle(:, 1) + l * cos(CRLB_OptParticle(:, 3) - Para.MaxAngleAzi/2);% 右端点横坐标
% 	EndPoint(:, 1, 2) = CRLB_OptParticle(:, 2) + l * sin(CRLB_OptParticle(:, 3) + Para.MaxAngleAzi/2);% 左端点纵坐标
% 	EndPoint(:, 2, 2) = CRLB_OptParticle(:, 2) + l * sin(CRLB_OptParticle(:, 3) - Para.MaxAngleAzi/2);% 右端点纵坐标
% 	fig = figure(FigureN);
% 	FigureN = FigureN + 1;
% 	set(fig, 'Position', [100, 100, 700, 560]);
% 	axes('XLim', [X(1), X(end)]/1e3, 'YLim', [Y(1), Y(end)]/1e3);% 坐标显示范围
% 	colormap(cmap);% 设置颜色映射
% 	hold on;
% 	pcolor(RMA.X/1e3, RMA.Y/1e3, RMA.CoveredNum);% 绘制雷达任务区监视率
% 	pcolor(RDA.X/1e3, RDA.Y/1e3, zeros(length(RDA.Y), length(RDA.X)));% 绘制雷达部署区
% 	shading flat;% 隐藏色块间的网格线
% 	for i = 1:KeySubareaNum 		% 绘制关键子区
% 		rectangle('Position', [KeySubareas(i).XGrid(1)/1e3, KeySubareas(i).YGrid(1)/1e3, ... 
% 							  (KeySubareas(i).XGrid(end)-KeySubareas(i).XGrid(1))/1e3, ... 
% 							  (KeySubareas(i).YGrid(end)-KeySubareas(i).YGrid(1))/1e3], ...
% 							  'EdgeColor', 'k', 'LineWidth', 1);% 绘制关键子区边界
% 	end
% 	Color = parula(RadarNum);
% 	for i = 1:RadarNum
% 		line([CRLB_OptParticle(i, 1), EndPoint(i, 1, 1)]/1e3, [CRLB_OptParticle(i, 2), EndPoint(i, 1, 2)]/1e3, ... 
% 				'Color', Color(i, :), 'LineWidth', 1);% 左侧射线
% 		line([CRLB_OptParticle(i, 1), EndPoint(i, 2, 1)]/1e3, [CRLB_OptParticle(i, 2), EndPoint(i, 2, 2)]/1e3, ... 
% 				'Color', Color(i, :), 'LineWidth', 1);% 右侧射线
% 	end
% 	text(55, 40, sprintf('Coverage：%.1f%%', CR(Swarm_Number)*100), 'Color', 'k', 'FontWeight', 'bold', 'FontSize', 15);
% 	scatter(CRLB_OptParticle(:, 1)/1e3, CRLB_OptParticle(:, 2)/1e3, ... 
% 			'Marker', '^', 'MarkerFaceColor', 'white', 'MarkerEdgeColor', 'black', 'LineWidth', 1);
% 	for i = 1:RadarNum
% 		text(CRLB_OptParticle(i, 1)/1e3, CRLB_OptParticle(i, 2)/1e3, num2str(i), ... 
% 				'FontSize', 12, 'FontWeight', 'bold', 'Color', 'w', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
% 	end
% 	hold off;
% 	xlabel('x/km', 'FontName', 'Arial', 'FontSize', 12);
% 	ylabel('y/km', 'FontName', 'Arial', 'FontSize', 12);
% 	colorbar('Ticks', (1:2:11)*5/12, 'TickLabels', {'0', '1', '2', '3', '4', '5'});
% 	caxis([0, 5]);
% 	box on;
% 	close all;
% end

% %% Monte Carlo迭代
% tic;
% for p = 1:MonteCarloNum
% 	% 外部档案初始化
% 	GlobalArchive = struct('ExternalArchive', []);% 总外部档案，存储所有种群的外部档案

% 	% 种群初始化
% 	for m = 1:M
% 		Swarm(m) = SwarmInit(N, EdgePoints, Para, PairStrategy(:, :, m), RDA, Circle);
% 	end

% 	% 计算初始适应度值，准备开始迭代
% 	IterationFlag = 1;
% 	for m = 1:M 		% 遍历种群
% 		PS = Swarm(m).PairStrategy;% 简记PairStrategy
% 		PS_RadarNum = sum(PS, 2);% 计算每个KS有多少个节点覆盖
% 		for i = 1:N 		% 遍历粒子
% 			% 种群定位性能计算
% 		    for j = 1:KeySubareaNum         % 遍历关键子区
% 		    	[Max_CRLB_A(j), ~] = Calc_KS_CRLBTrace(IterationFlag, KeySubareas(j).XGrid, KeySubareas(j).YGrid, ...
% 		    							reshape(Swarm(m).Particle(i, PS(j, :), :), PS_RadarNum(j), RadarOptDim), ...
% 		    							Para.RadiationHeight, MeasurementSD);% 计算CRLB矩阵的迹
% 		    end
% 		    Swarm(m).CRLB_Fitness(i) = w_Loc' * Max_CRLB_A;

% 		    % 种群监视性能计算
% 		    [Swarm(m).CR_Fitness(i), ~, ~] = Calc_RMA_CR(CR_MeshX, CR_MeshY, reshape(Swarm(m).Particle(i, :, :), RadarNum, RadarOptDim), RMA, Para.MaxAngleAzi);

% 		   	% 初始化适应度值及个体最优
% 		    Swarm(m).CRLB_HistIndividualOptFitness(i) = Swarm(m).CRLB_Fitness(i);
% 		    Swarm(m).CR_HistIndividualOptFitness(i) = Swarm(m).CR_Fitness(i);
% 		    Swarm(m).IndividualOpt(i, :, :) = Swarm(m).Particle(i, :, :);
% 		end
% 	end

% 	% 更新外部档案，获取全局最优值
% 	for m = 1:M
% 		GlobalArchive(m).ExternalArchive = UpdateExternalArchives([], Swarm(m), ExternalArchivesSizeLimit);
% 		GlobalArchive(m).PSNumber = m;% 记录配对策略的序号
% 		ExtArcSize = numel(GlobalArchive(m).ExternalArchive);% 外部档案大小
% 		ExtArcDistance = arrayfun(@(x) x.Distance, GlobalArchive(m).ExternalArchive);% 获取外部档案粒子的稀疏度
% 		if ExtArcSize <= 2
% 			Swarm(m).GlobalOpt = GlobalArchive(m).ExternalArchive(1).Particle;
% 		else
% 			[~, max_idx] = max(ExtArcDistance(2:ExtArcSize-1));
% 			Swarm(m).GlobalOpt = GlobalArchive(m).ExternalArchive(max_idx+1).Particle;
% 		end
% 	end

% 	% 开始迭代
% 	for k = 1:Iterations
% 		for m = 1:M
% 			% 更新种群中粒子的速度和位置
% 			Swarm(m) = UpdateParticleState(Para, EdgePoints, Swarm(m), RDA, Circle);

% 			PS = Swarm(m).PairStrategy;% 简记PairStrategy
% 			PS_RadarNum = sum(PS, 2);% 计算每个KS有多少个节点覆盖

% 			% 计算适应度值
% 			for i = 1:N 		% 遍历粒子
% 				% 种群定位性能计算
% 		    	for j = 1:KeySubareaNum         % 遍历关键子区
% 		    		[Max_CRLB_A(j), ~] = Calc_KS_CRLBTrace(IterationFlag, KeySubareas(j).XGrid, KeySubareas(j).YGrid, ...
% 		    								reshape(Swarm(m).Particle(i, PS(j, :), :), PS_RadarNum(j), RadarOptDim), ...
% 		    								Para.RadiationHeight, MeasurementSD);% 计算CRLB矩阵的迹
% 		    	end
% 		    	Swarm(m).CRLB_Fitness(i) = w_Loc' * Max_CRLB_A;
		
% 		    	% 种群监视性能计算
% 		    	[Swarm(m).CR_Fitness(i), ~, ~] = Calc_RMA_CR(CR_MeshX, CR_MeshY, reshape(Swarm(m).Particle(i, :, :), RadarNum, RadarOptDim), RMA, Para.MaxAngleAzi);

% 			   	% 更新适应度值及个体最优
% 			   	if Swarm(m).CRLB_HistIndividualOptFitness(i) > Swarm(m).CRLB_Fitness(i) && Swarm(m).CR_HistIndividualOptFitness(i) > Swarm(m).CR_Fitness(i) && Swarm(m).CRLB_Fitness(i) < 4e3
% 		    	    Swarm(m).CRLB_HistIndividualOptFitness(i) = Swarm(m).CRLB_Fitness(i);
% 		    	    Swarm(m).CR_HistIndividualOptFitness(i) = Swarm(m).CR_Fitness(i);
% 		    	    Swarm(m).IndividualOpt(i, :, :) = Swarm(m).Particle(i, :, :);
% 		    	elseif (Swarm(m).CRLB_HistIndividualOptFitness(i) > Swarm(m).CRLB_Fitness(i) || Swarm(m).CR_HistIndividualOptFitness(i) > Swarm(m).CR_Fitness(i)) && Swarm(m).CRLB_Fitness(i) < 4e3
% 		            if rand(1) > 0.5
% 		    			Swarm(m).CRLB_HistIndividualOptFitness(i) = Swarm(m).CRLB_Fitness(i);
% 		    	    	Swarm(m).CR_HistIndividualOptFitness(i) = Swarm(m).CR_Fitness(i);
% 		    	    	Swarm(m).IndividualOpt(i, :, :) = Swarm(m).Particle(i, :, :);
% 		            end
% 		    	end
% 			end

% 			% 更新外部档案，获取全局最优值
% 			GlobalArchive(m).ExternalArchive = UpdateExternalArchives(GlobalArchive(m).ExternalArchive, ... 
% 																		Swarm(m), ExternalArchivesSizeLimit);
% 			ExtArcSize = numel(GlobalArchive(m).ExternalArchive);% 外部档案大小
% 			ExtArcDistance = arrayfun(@(x) x.Distance, GlobalArchive(m).ExternalArchive);% 获取外部档案粒子的稀疏度
% 			if ExtArcSize <= 2
% 				Swarm(m).GlobalOpt = GlobalArchive(m).ExternalArchive(1).Particle;
% 			else
% 				[~, max_idx] = max(ExtArcDistance(2:ExtArcSize-1));
% 				Swarm(m).GlobalOpt = GlobalArchive(m).ExternalArchive(max_idx+1).Particle;
% 			end

% 			% % 记录适应度值变化
% 			% Swarm(m).CRLB_OptFitness(k) = min(GlobalArchive(m).ExternalArchive(1).CRLB_HistIndividualOptFitness);
% 			% Swarm(m).CR_OptFitness(k) = min(GlobalArchive(m).ExternalArchive(end).CR_HistIndividualOptFitness);
% 		end
% 		Para.w_v = Para.w_vmax - (Para.w_vmax - Para.w_vmin) * k / Iterations;
% 	end
% 	SavePath = sprintf('../Data/M1/GlobalArchive_%d', p+100);
% 	save(SavePath, 'GlobalArchive');
% 	fprintf('Monte Carlo Number: %d\n', p); 
% end
% endtime = toc;
% fprintf('用时: %.6f\n', endtime);

%% 获取主控档案
MonteCarloArchive = [];
MCArch_Size = 0;
for p = 1:MonteCarloNum
	LoadPath = sprintf('../Data/M1/GlobalArchive_%d', p);
	GlobalArchive = load(LoadPath, 'GlobalArchive').GlobalArchive;

	PairStrategyNum = numel(GlobalArchive);
	for i = 1:PairStrategyNum		% 遍历所有配对策略下的全局档案
		for j = 1:numel(GlobalArchive(i).ExternalArchive)		% 遍历当前配对策略下全局档案的粒子
			if MCArch_Size == 0
				MonteCarloArchive(1).Particle = GlobalArchive(1).ExternalArchive(1).Particle;
				MonteCarloArchive(1).CRLB_HistIndividualOptFitness = GlobalArchive(1).ExternalArchive(1).CRLB_HistIndividualOptFitness;
				MonteCarloArchive(1).CR_HistIndividualOptFitness = GlobalArchive(1).ExternalArchive(1).CR_HistIndividualOptFitness;
				MonteCarloArchive(1).PSNumber = 1;
				MCArch_Size = MCArch_Size + 1;
                continue;
			else
				AddFlag = 1;% 决定是否将当前粒子加入主控档案，1：加入，0：不加入
				DeleteFlag = 0;% 决定主控档案的粒子是否删除，1：删除，0：不删除
				DeleteNum = [];% 记录需要删除的主控档案粒子的序号

				for k = 1:MCArch_Size		% 遍历主控档案
					if (GlobalArchive(i).ExternalArchive(j).CRLB_HistIndividualOptFitness >= MonteCarloArchive(k).CRLB_HistIndividualOptFitness && ... % 两个适应度都更差
						GlobalArchive(i).ExternalArchive(j).CR_HistIndividualOptFitness >= MonteCarloArchive(k).CR_HistIndividualOptFitness)
						AddFlag = 0;
						break;
					elseif (GlobalArchive(i).ExternalArchive(j).CRLB_HistIndividualOptFitness > MonteCarloArchive(k).CRLB_HistIndividualOptFitness && ... % 其中一个适应度更差
							GlobalArchive(i).ExternalArchive(j).CR_HistIndividualOptFitness < MonteCarloArchive(k).CR_HistIndividualOptFitness) || ... 
						   (GlobalArchive(i).ExternalArchive(j).CRLB_HistIndividualOptFitness < MonteCarloArchive(k).CRLB_HistIndividualOptFitness && ...
							GlobalArchive(i).ExternalArchive(j).CR_HistIndividualOptFitness > MonteCarloArchive(k).CR_HistIndividualOptFitness)
						continue;
					elseif (GlobalArchive(i).ExternalArchive(j).CRLB_HistIndividualOptFitness <= MonteCarloArchive(k).CRLB_HistIndividualOptFitness && ... % 两个适应度都更好，需要将主控档案中该粒子删除
							GlobalArchive(i).ExternalArchive(j).CR_HistIndividualOptFitness <= MonteCarloArchive(k).CR_HistIndividualOptFitness)
						DeleteNum = [DeleteNum, k];
						DeleteFlag = 1;
						continue;
					end
				end
			end

			if DeleteFlag == 1
				LogicIndices = true(size(MonteCarloArchive));% 创建逻辑向量，用于删除主控档案中的粒子
				LogicIndices(DeleteNum) = false;% 获取被删除位置
				MonteCarloArchive = MonteCarloArchive(LogicIndices);% 删除粒子
				MCArch_Size = MCArch_Size - length(DeleteNum);
			end

			if AddFlag == 0
				continue;
			else 		% 直接添加粒子
				MonteCarloArchive(MCArch_Size + 1).Particle = GlobalArchive(i).ExternalArchive(j).Particle;
				MonteCarloArchive(MCArch_Size + 1).CRLB_HistIndividualOptFitness = GlobalArchive(i).ExternalArchive(j).CRLB_HistIndividualOptFitness;
				MonteCarloArchive(MCArch_Size + 1).CR_HistIndividualOptFitness = GlobalArchive(i).ExternalArchive(j).CR_HistIndividualOptFitness;
				MonteCarloArchive(MCArch_Size + 1).PSNumber = i;
				MCArch_Size = MCArch_Size + 1;
			end
		end
	end

    % 主控档案排序
    DataToBeSorted = arrayfun(@(x) x.CRLB_HistIndividualOptFitness, MonteCarloArchive);% 根据此数据进行排序
	[~, SortedIdx] = sort(DataToBeSorted);% 获取排序后的索引
	MonteCarloArchive = MonteCarloArchive(SortedIdx);% 外部档案排序
	fprintf('Global Archive %d processed\n', p);
end

%% 绘图
close all;
FigureN = 1;

% 获取Moute Carlo筛选后主控档案的适应度值
CRLB_MCArcFitness = arrayfun(@(x) x.CRLB_HistIndividualOptFitness, MonteCarloArchive);
CR_MCArcFitness = arrayfun(@(x) x.CR_HistIndividualOptFitness, MonteCarloArchive);

MasterArchive = load('../Data/Ex_1/MasterArchive_N1.mat', 'MasterArchive').MasterArchive;
CRLB_MstArcFitness = arrayfun(@(x) x.CRLB_HistIndividualOptFitness, MasterArchive);
CR_MstArcFitness = arrayfun(@(x) x.CR_HistIndividualOptFitness, MasterArchive);

cmap = [
    0, 0, 1;      % 蓝色
    0, 0.8, 0;    % 绿色
    0.5, 0, 0.5;  % 紫色
    1, 0, 0;      % 红色
];
Symbol = ['o'; 'v'; 's'; 'd'];

% 绘制粒子分布情况
fig = figure(FigureN);
FigureN = FigureN + 1;
set(fig, 'Position', [100, 100, 700, 560]);
hold on;
plot(CRLB_MCArcFitness, CR_MCArcFitness, [Symbol(1), '-'], 'MarkerSize', 5, 'MarkerFaceColor', cmap(1, :), 'MarkerEdgeColor', 'n', 'Color', cmap(1, :), 'DisplayName', 'Monte Carlo Archive');
plot(CRLB_MstArcFitness, CR_MstArcFitness, [Symbol(2), '-'], 'MarkerSize', 5, 'MarkerFaceColor', cmap(4, :), 'MarkerEdgeColor', 'n', 'Color', cmap(4, :), 'DisplayName', 'Master Archive');
% for m = 1:M
% 	LogicIndices = [MasterArchive.PSNumber] == m;
% 	scatter(CRLB_ExtArcFitness(LogicIndices), CR_ExtArcFitness(LogicIndices), 50, ... 
% 			'Marker', Symbol(m), 'MarkerFaceColor', cmap(m, :), 'MarkerEdgeColor', 'n', ...
% 			'DisplayName', sprintf('Pair Strategy %d', m));
% end
hold off;
legend('show');
xlabel('Fitness on localization performance');
ylabel('Fitness on surveillance performance');
grid on;
box on;