%% 传统多目标粒子群优化算法
% 对雷达阵型和波束指向进行优化，确保至少有4个雷达指向一个干扰源
%% Author：冯柯维
%% 时间：2024.11.12
clear; clc; close all;
%% 读取节点-KS分配方案
FilePath = '../KS_2_Radar_5.mat';
PairStrategy = Load_PairStrategy(FilePath);
% PairStrategy = reshape(PairStrategy(:, :, 4), 2, 5);

%% 基本参数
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
Max_CRLB_A = zeros(KeySubareaNum, 2);% 记录各KS的最大trace(CRLB)，另外还要记录反向坐标各KS的最大trace(CRLB)
[CR_MeshX, CR_MeshY] = meshgrid(RMA.X, RMA.Y);% 获取RMA网格点坐标
CR_MeshX = repmat(reshape(CR_MeshX, [], 1), 1, RadarNum);% 将坐标进行重复，结果大小为RMA.GridNum*RadarNum
CR_MeshY = repmat(reshape(CR_MeshY, [], 1), 1, RadarNum);

%% 外部档案初始化
GlobalArchive = struct('ExternalArchive', []);% 总外部档案，存储所有种群的外部档案

%% 种群初始化
for m = 1:M
	Swarm(m) = SwarmInit(N, EdgePoints, Para, PairStrategy(:, :, m), RDA, Circle);
end
save('../Data/Opposition Based Learning/Swarm1.mat', 'Swarm');

%% 预训练数据注入
% Data = load('./Data/DifferentPj_Comparison/MOPSO_W4_6_CRLB275_Pj1400_PosAcc339_232_ExpAcc470_450_CR47.9.mat', 'ExternalArchives');
% Swarm(m).Particle(1, :, :) = reshape(Data.ExternalArchives{6}.Particle, 1, RadarNum, Para.RadarOptDim);
% Swarm(m).Particle(2, :, :) = reshape(Data.ExternalArchives{15}.Particle, 1, RadarNum, Para.RadarOptDim);

%% 计算初始适应度值，准备开始迭代
IterationFlag = 1;
for m = 1:M 		% 遍历种群
	PS = Swarm(m).PairStrategy;% 简记PairStrategy
	PS_RadarNum = sum(PS, 2);% 计算每个KS有多少个节点覆盖

	OppsPosition = func_GetOppositePosition(Para, EdgePoints, Swarm(m), RDA, Circle);% 获得当前种群粒子位置的反向位置
	for i = 1:N 		% 遍历粒子
		% 种群定位性能计算
	    for j = 1:KeySubareaNum         % 遍历关键子区
	    	% [TotalError, ~] = Calc_KSGrid_Error(Pj, KeySubareas(j).XGrid, KeySubareas(j).YGrid, MeasurementSD, ... 
	        %                     	reshape(Swarm(m).Particle(i, :, :), RadarNum, RadarOptDim), Para);% 计算相关噪声

	    	[Max_CRLB_A(j, 1), ~] = Calc_KS_CRLBTrace(IterationFlag, KeySubareas(j).XGrid, KeySubareas(j).YGrid, ...
	    							reshape(Swarm(m).Particle(i, PS(j, :), :), PS_RadarNum(j), RadarOptDim), ...
	    							Para.RadiationHeight, MeasurementSD);% 计算CRLB矩阵的迹，原位置

	    	[Max_CRLB_A(j, 2), ~] = Calc_KS_CRLBTrace(IterationFlag, KeySubareas(j).XGrid, KeySubareas(j).YGrid, ...
	    							reshape(OppsPosition(i, PS(j, :), :), PS_RadarNum(j), RadarOptDim), ...
	    							Para.RadiationHeight, MeasurementSD);% 计算CRLB矩阵的迹，反向位置
	    end
	    f1 = w_Loc' * Max_CRLB_A(:, 1);
	    f2 = w_Loc' * Max_CRLB_A(:, 2);

	    % 种群监视性能计算
	    [t1, ~, ~] = Calc_RMA_CR(CR_MeshX, CR_MeshY, reshape(Swarm(m).Particle(i, :, :), RadarNum, RadarOptDim), RMA, Para.MaxAngleAzi);
	    [t2, ~, ~] = Calc_RMA_CR(CR_MeshX, CR_MeshY, reshape(OppsPosition(i, :, :), RadarNum, RadarOptDim), RMA, Para.MaxAngleAzi);

	    % 初始化适应度值及个体最优
	    if (f1 >= f2 && t1 >= t2)
	    	Swarm(m).CRLB_Fitness(i) = f2;
	    	Swarm(m).CR_Fitness(i) = t2;
	    	Swarm(m).Particle(i, :, :) = OppsPosition(i, :, :);
	    else
	    	Swarm(m).CRLB_Fitness(i) = f1;
	    	Swarm(m).CR_Fitness(i) = t1;
	    end

	    Swarm(m).CRLB_HistIndividualOptFitness(i) = Swarm(m).CRLB_Fitness(i);
	    Swarm(m).CR_HistIndividualOptFitness(i) = Swarm(m).CR_Fitness(i);
	    Swarm(m).IndividualOpt(i, :, :) = Swarm(m).Particle(i, :, :);
	end
end

% 更新外部档案，获取全局最优值
for m = 1:M
	GlobalArchive(m).ExternalArchive = UpdateExternalArchives([], Swarm(m), ExternalArchivesSizeLimit);
	GlobalArchive(m).PSNumber = m;% 记录配对策略的序号
	ExtArcSize = numel(GlobalArchive(m).ExternalArchive);% 外部档案大小
	ExtArcDistance = arrayfun(@(x) x.Distance, GlobalArchive(m).ExternalArchive);% 获取外部档案粒子的稀疏度
	if ExtArcSize <= 2
		Swarm(m).GlobalOpt = GlobalArchive(m).ExternalArchive(1).Particle;
	else
		[~, max_idx] = max(ExtArcDistance(2:ExtArcSize-1));
		Swarm(m).GlobalOpt = GlobalArchive(m).ExternalArchive(max_idx+1).Particle;
	end
end

%% 开始迭代
tic;
cnt = 0;
HV = zeros(Iterations, 1);
for k = 1:Iterations
	for m = 1:M
		% 更新种群中粒子的速度和位置
		Swarm(m) = UpdateParticleState(Para, EdgePoints, Swarm(m), RDA, Circle);

		PS = Swarm(m).PairStrategy;% 简记PairStrategy
		PS_RadarNum = sum(PS, 2);% 计算每个KS有多少个节点覆盖

		OppsPosition = func_GetOppositePosition(Para, EdgePoints, Swarm(m), RDA, Circle);% 获得当前种群粒子位置的反向位置
		% 计算适应度值
		for i = 1:N 		% 遍历粒子
			% 种群定位性能计算
	    	for j = 1:KeySubareaNum         % 遍历关键子区
	    		% [TotalError, ~] = Calc_KSGrid_Error(Pj, KeySubareas(j).XGrid, KeySubareas(j).YGrid, MeasurementSD, ... 
	    	    %                     	reshape(Swarm(m).Particle(i, :, :), RadarNum, RadarOptDim), Para);% 计算相关噪声

	    		[Max_CRLB_A(j, 1), ~] = Calc_KS_CRLBTrace(IterationFlag, KeySubareas(j).XGrid, KeySubareas(j).YGrid, ...
		    							reshape(Swarm(m).Particle(i, PS(j, :), :), PS_RadarNum(j), RadarOptDim), ...
		    							Para.RadiationHeight, MeasurementSD);% 计算CRLB矩阵的迹，原位置
	
		    	[Max_CRLB_A(j, 2), ~] = Calc_KS_CRLBTrace(IterationFlag, KeySubareas(j).XGrid, KeySubareas(j).YGrid, ...
		    							reshape(OppsPosition(i, PS(j, :), :), PS_RadarNum(j), RadarOptDim), ...
		    							Para.RadiationHeight, MeasurementSD);% 计算CRLB矩阵的迹，反向位置
	    	end

	    	f1 = w_Loc' * Max_CRLB_A(:, 1);
	    	f2 = w_Loc' * Max_CRLB_A(:, 2);

	    	% 种群监视性能计算
	    	[t1, ~, ~] = Calc_RMA_CR(CR_MeshX, CR_MeshY, reshape(Swarm(m).Particle(i, :, :), RadarNum, RadarOptDim), RMA, Para.MaxAngleAzi);
	    	[t2, ~, ~] = Calc_RMA_CR(CR_MeshX, CR_MeshY, reshape(OppsPosition(i, :, :), RadarNum, RadarOptDim), RMA, Para.MaxAngleAzi);

	    	if (f1 >= f2 && t1 >= t2)
	    		Swarm(m).CRLB_Fitness(i) = f2;
	    		Swarm(m).CR_Fitness(i) = t2;
	    		Swarm(m).Particle(i, :, :) = OppsPosition(i, :, :);
	    	else
	    		Swarm(m).CRLB_Fitness(i) = f1;
	    		Swarm(m).CR_Fitness(i) = t1;
	    	end

		   	% 更新适应度值及个体最优
		   	if Swarm(m).CRLB_HistIndividualOptFitness(i) > Swarm(m).CRLB_Fitness(i) && Swarm(m).CR_HistIndividualOptFitness(i) > Swarm(m).CR_Fitness(i) && Swarm(m).CRLB_Fitness(i) < 4e3
	    	    Swarm(m).CRLB_HistIndividualOptFitness(i) = Swarm(m).CRLB_Fitness(i);
	    	    Swarm(m).CR_HistIndividualOptFitness(i) = Swarm(m).CR_Fitness(i);
	    	    Swarm(m).IndividualOpt(i, :, :) = Swarm(m).Particle(i, :, :);
	    	elseif (Swarm(m).CRLB_HistIndividualOptFitness(i) > Swarm(m).CRLB_Fitness(i) || Swarm(m).CR_HistIndividualOptFitness(i) > Swarm(m).CR_Fitness(i)) && Swarm(m).CRLB_Fitness(i) < 4e3
	            if rand(1) > 0.3
	    			Swarm(m).CRLB_HistIndividualOptFitness(i) = Swarm(m).CRLB_Fitness(i);
	    	    	Swarm(m).CR_HistIndividualOptFitness(i) = Swarm(m).CR_Fitness(i);
	    	    	Swarm(m).IndividualOpt(i, :, :) = Swarm(m).Particle(i, :, :);
	            end
	    	end
		end

		% 更新外部档案，获取全局最优值
		GlobalArchive(m).ExternalArchive = UpdateExternalArchives(GlobalArchive(m).ExternalArchive, ... 
																	Swarm(m), ExternalArchivesSizeLimit);
		ExtArcSize = numel(GlobalArchive(m).ExternalArchive);% 外部档案大小
		ExtArcDistance = arrayfun(@(x) x.Distance, GlobalArchive(m).ExternalArchive);% 获取外部档案粒子的稀疏度
		if ExtArcSize <= 2
			Swarm(m).GlobalOpt = GlobalArchive(m).ExternalArchive(1).Particle;
		else
			[~, max_idx] = max(ExtArcDistance(2:ExtArcSize-1));
			Swarm(m).GlobalOpt = GlobalArchive(m).ExternalArchive(max_idx+1).Particle;
		end

		% 记录适应度值变化
		CRLB_ExtArcFitness = arrayfun(@(x) x.CRLB_HistIndividualOptFitness, GlobalArchive(m).ExternalArchive);
		CR_ExtArcFitness = arrayfun(@(x) x.CR_HistIndividualOptFitness, GlobalArchive(m).ExternalArchive);

		Swarm(m).CRLB_OptFitness(k) = sum(CRLB_ExtArcFitness) / ExtArcSize;
		Swarm(m).CR_OptFitness(k) = sum(CR_ExtArcFitness) / ExtArcSize;
	end

	% 计算超体积
	MasterArchive = CreateMasterArchive(GlobalArchive);
	HV(k) = Calc_Hypervolume(Para, MasterArchive);

	% if (mod(k, 50) == 0)
	% 	cnt = cnt + 1;
	% 	MasterArchive = CreateMasterArchive(GlobalArchive);
	% 	save(sprintf('../Data/Opposition Based Learning/MasterArchive_Cvg%d.mat', cnt), 'MasterArchive');
	% end
	
	Para.VelocityLimit = Para.VelocityLimitMax - (Para.VelocityLimitMax - Para.VelocityLimitMin) * k / Iterations;
	Para.w_v = Para.w_vmax - (Para.w_vmax - Para.w_vmin) * k / Iterations;
    disp(k);
end
endtime = toc;
fprintf('用时: %.6f\n', endtime);

%% 获取主控档案
MasterArchive = CreateMasterArchive(GlobalArchive);
% Data = load('../Data/MasterArch.mat');
% MasterArchive = Data.MasterArchive;
% Data = load('../Data/GlobalArch.mat');
% GlobalArchive = Data.GlobalArchive;

%% 保存数据
save('../Data/Opposition Based Learning/GlobalArchive_OBL1.mat', 'GlobalArchive');
save('../Data/Opposition Based Learning/MasterArchive_OBL1.mat', 'MasterArchive');

%% 取出示例粒子
for m = 1:M
	Swarm(m).GlobalOpt = reshape(GlobalArchive(m).ExternalArchive(1).Particle, RadarNum, RadarOptDim);
end

%% 计算优化后的定位性能和监视性能
IterationFlag = 0;
CRLB_Max = zeros(M, KeySubareaNum);
CR = zeros(M, 1);
RMA.CoveredNum = cell(M, 1);
for m = 1:M
	PS = Swarm(m).PairStrategy;% 简记PairStrategy
	PS_RadarNum = sum(PS, 2);% 计算每个KS有多少个节点覆盖

	% 计算CRLB矩阵的迹
	for j = 1:KeySubareaNum         % 遍历关键子区
		% [TotalError, ~] = Calc_KSGrid_Error(Pj, KeySubareas(j).XGrid, KeySubareas(j).YGrid, MeasurementSD, Swarm(m).GlobalOpt, Para);% 计算相关噪声

		[CRLB_Max(m, j), KeySubareas(j).CRLB{m}] = Calc_KS_CRLBTrace(IterationFlag, KeySubareas(j).XGrid, KeySubareas(j).YGrid, ...
										Swarm(m).GlobalOpt(PS(j, :), :), Para.RadiationHeight, MeasurementSD);% 计算CRLB矩阵的迹
	end

	% 计算覆盖率
	[~, CR(m), RMA.CoveredNum{m}] = Calc_RMA_CR(CR_MeshX, CR_MeshY, Swarm(m).GlobalOpt, RMA, Para.MaxAngleAzi);
end

%% 绘图
close all;

% 设置全局字体和字体大小
set(groot, 'DefaultAxesFontName', 'Arial'); % 坐标轴字体
set(groot, 'DefaultTextFontName', 'Arial'); % 文本字体
set(groot, 'DefaultAxesFontSize', 10); % 坐标轴字体大小
set(groot, 'DefaultTextFontSize', 12); % 文本字体大小

FigureN = 1;
Swarm_Number = 1;

% % 绘制关键子区的CRLB
% fig = figure(FigureN);
% FigureN = FigureN + 1;
% set(fig, 'Position', [100, 100, 700, 560]);
% axes('XLim', [X(1), X(end)]/1e3, 'YLim', [Y(1), Y(end)]/1e3);% 绘制坐标范围
% hold on;
% for j = 1:KeySubareaNum
% 	rectangle('Position', [KeySubareas(j).XGrid(1)/1e3, KeySubareas(j).YGrid(1)/1e3, ... 
% 						  (KeySubareas(j).XGrid(end)-KeySubareas(j).XGrid(1))/1e3, ... 
% 						  (KeySubareas(j).YGrid(end)-KeySubareas(j).YGrid(1))/1e3], ...
% 						  'EdgeColor', 'k', 'LineWidth', 1);% 绘制关键子区边界
% 	text(KeySubareas(j).XGrid(1)/1e3+18, KeySubareas(j).YGrid(1)/1e3-18, ... 
% 		['KS ', int2str(j), sprintf('\n%.1fm', CRLB_Max(Swarm_Number, j))], ... 
% 		'FontSize', 15, 'HorizontalAlignment', 'center');

% 	contour(KeySubareas(j).XGrid/1e3, KeySubareas(j).YGrid/1e3, KeySubareas(j).CRLB{Swarm_Number});% 绘制关键子区CRLB
% end
% scatter(Swarm(Swarm_Number).GlobalOpt(:, 1)/1e3, Swarm(Swarm_Number).GlobalOpt(:, 2)/1e3, ... 
% 		'Marker', '^', 'MarkerFaceColor', 'white', 'MarkerEdgeColor', 'black', 'LineWidth', 1);
% for i = 1:RadarNum
% 	text(Swarm(Swarm_Number).GlobalOpt(i, 1)/1e3, Swarm(Swarm_Number).GlobalOpt(i, 2)/1e3, num2str(i), ... 
% 			'Color', 'k', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
% end
% hold off;
% xlabel('x/km');
% ylabel('y/km');
% colorbar;
% grid on;
% box on;
% % saveas(fig, '../Image/Pre_Simulation/Solu_Loc_CRLB.svg');
% % saveas(fig, '../Image/Pre_Simulation/Solu_Loc_CRLB.fig');

% % 绘制雷达任务区的监视情况
% cmap = [
%     0, 0, 0.5;  % 深蓝色
%     0, 0, 1;    % 蓝色
%     0, 0.5, 1;  % 浅蓝色
%     1, 0.5, 0;  % 橙色
%     1, 0, 0;    % 红色
%     0.5, 0, 0;  % 深红色
% ];
% l = 500e3;
% EndPoint = zeros(RadarNum, 2, 2);% 射线端点，数据格式：(雷达编号，左右端点，横纵坐标)
% EndPoint(:, 1, 1) = Swarm(Swarm_Number).GlobalOpt(:, 1) + l * cos(Swarm(Swarm_Number).GlobalOpt(:, 3) + Para.MaxAngleAzi/2);% 左端点横坐标
% EndPoint(:, 2, 1) = Swarm(Swarm_Number).GlobalOpt(:, 1) + l * cos(Swarm(Swarm_Number).GlobalOpt(:, 3) - Para.MaxAngleAzi/2);% 右端点横坐标
% EndPoint(:, 1, 2) = Swarm(Swarm_Number).GlobalOpt(:, 2) + l * sin(Swarm(Swarm_Number).GlobalOpt(:, 3) + Para.MaxAngleAzi/2);% 左端点纵坐标
% EndPoint(:, 2, 2) = Swarm(Swarm_Number).GlobalOpt(:, 2) + l * sin(Swarm(Swarm_Number).GlobalOpt(:, 3) - Para.MaxAngleAzi/2);% 右端点纵坐标
% fig = figure(FigureN);
% FigureN = FigureN + 1;
% set(fig, 'Position', [100, 100, 700, 560]);
% axes('XLim', [X(1), X(end)]/1e3, 'YLim', [Y(1), Y(end)]/1e3);% 坐标显示范围
% colormap(cmap);% 设置颜色映射
% hold on;
% pcolor(RMA.X/1e3, RMA.Y/1e3, RMA.CoveredNum{Swarm_Number});% 绘制雷达任务区监视率
% pcolor(RDA.X/1e3, RDA.Y/1e3, zeros(length(RDA.Y), length(RDA.X)));% 绘制雷达部署区
% shading flat;% 隐藏色块间的网格线
% for i = 1:KeySubareaNum 		% 绘制关键子区
% 	rectangle('Position', [KeySubareas(i).XGrid(1)/1e3, KeySubareas(i).YGrid(1)/1e3, ... 
% 						  (KeySubareas(i).XGrid(end)-KeySubareas(i).XGrid(1))/1e3, ... 
% 						  (KeySubareas(i).YGrid(end)-KeySubareas(i).YGrid(1))/1e3], ...
% 						  'EdgeColor', 'k', 'LineWidth', 1);% 绘制关键子区边界
% end
% Color = parula(RadarNum);
% for i = 1:RadarNum
% 	line([Swarm(Swarm_Number).GlobalOpt(i, 1), EndPoint(i, 1, 1)]/1e3, [Swarm(Swarm_Number).GlobalOpt(i, 2), EndPoint(i, 1, 2)]/1e3, ... 
% 			'Color', Color(i, :), 'LineWidth', 1);% 左侧射线
% 	line([Swarm(Swarm_Number).GlobalOpt(i, 1), EndPoint(i, 2, 1)]/1e3, [Swarm(Swarm_Number).GlobalOpt(i, 2), EndPoint(i, 2, 2)]/1e3, ... 
% 			'Color', Color(i, :), 'LineWidth', 1);% 右侧射线
% end
% text(55, 40, sprintf('Coverage：%.1f%%', CR(Swarm_Number)*100), 'Color', 'k', 'FontWeight', 'bold', 'FontSize', 15);
% scatter(Swarm(Swarm_Number).GlobalOpt(:, 1)/1e3, Swarm(Swarm_Number).GlobalOpt(:, 2)/1e3, ... 
% 		'Marker', '^', 'MarkerFaceColor', 'white', 'MarkerEdgeColor', 'black', 'LineWidth', 1);
% hold off;
% xlabel('x/km');
% ylabel('y/km');
% colorbar('Ticks', (1:2:11)*5/12, 'TickLabels', {'0', '1', '2', '3', '4', '5'});
% caxis([0, 5]);
% box on;
% % saveas(fig, '../Image/Pre_Simulation/Solu_Loc_CR.svg');
% % saveas(fig, '../Image/Pre_Simulation/Solu_Loc_CR.fig');

% 绘制定位性能收敛曲线
fig = figure(FigureN);
FigureN = FigureN + 1;
set(fig, 'Position', [100, 100, 700, 560]);
plot(1:Iterations, Swarm(Swarm_Number).CRLB_OptFitness);
xlabel('Number of Iterations');
ylabel('Fitness on Localization Performance');

% 绘制监视性能收敛曲线
fig = figure(FigureN);
FigureN = FigureN + 1;
set(fig, 'Position', [100, 100, 700, 560]);
plot(1:Iterations, Swarm(Swarm_Number).CR_OptFitness);
xlabel('Number of Iterations');
ylabel('Fitness on Surveillance Performance');

% 绘制超体积变化曲线
fig = figure(FigureN);
FigureN = FigureN + 1;
set(fig, 'Position', [100, 100, 700, 560]);
plot(1:Iterations, HV);
xlabel('Number of Iterations');
ylabel('Hypervolume');

% fig = figure(FigureN);
% FigureN = FigureN + 1;
% set(fig, 'Position', [100, 100, 700, 560]);
% CRLB_ExtArcFitness = arrayfun(@(x) x.CRLB_HistIndividualOptFitness, GlobalArchive(Swarm_Number).ExternalArchive);
% CR_ExtArcFitness = arrayfun(@(x) x.CR_HistIndividualOptFitness, GlobalArchive(Swarm_Number).ExternalArchive);
% scatter(CRLB_ExtArcFitness, CR_ExtArcFitness, 'Marker', '^', 'MarkerFaceColor', 'black');
% xlabel('Fitness on localization performance', 'FontSize', 12, 'FontName', 'Arial');
% ylabel('Fitness on surveillance performance', 'FontSize', 12, 'FontName', 'Arial');
% grid on;
% box on;

% 绘制Master Archive中的粒子分布情况
cmap = [
    0, 0, 1;      % 蓝色
    0, 0.8, 0;    % 绿色
    0.5, 0, 0.5;  % 紫色
    1, 0, 0;      % 红色
];
Symbol = ['o'; 'v'; 's'; 'd'];

fig = figure(FigureN);
FigureN = FigureN + 1;
set(fig, 'Position', [100, 100, 700, 560]);
CRLB_ExtArcFitness = arrayfun(@(x) x.CRLB_HistIndividualOptFitness, MasterArchive);
CR_ExtArcFitness = arrayfun(@(x) x.CR_HistIndividualOptFitness, MasterArchive);
hold on;
for m = 1:M
	LogicIndices = [MasterArchive.PSNumber] == m;
	scatter(CRLB_ExtArcFitness(LogicIndices), CR_ExtArcFitness(LogicIndices), 50, ... 
			'Marker', Symbol(m), 'MarkerFaceColor', cmap(m, :), 'MarkerEdgeColor', 'n', ...
			'DisplayName', sprintf('Pair Strategy %d', m));
end
hold off;
legend('show', 'FontSize', 12);
xlabel('Fitness on Localization Performance');
ylabel('Fitness on Surveillance Performance');
grid on;
box on;
% saveas(fig, '../Image/Pre_Simulation/MasterArch_PS_4.svg');
% saveas(fig, '../Image/Pre_Simulation/MasterArch_PS_4.fig');

% 绘制Global Archive中的粒子分布情况
fig = figure(FigureN);
FigureN = FigureN + 1;
set(fig, 'Position', [100, 100, 700, 560]);
hold on;
for m = 1:M
	CRLB_ExtArcFitness = arrayfun(@(x) x.CRLB_HistIndividualOptFitness, GlobalArchive(m).ExternalArchive);
	CR_ExtArcFitness = arrayfun(@(x) x.CR_HistIndividualOptFitness, GlobalArchive(m).ExternalArchive);
	scatter(CRLB_ExtArcFitness, CR_ExtArcFitness, 50, ... 
			'Marker', Symbol(m), 'MarkerFaceColor', cmap(m, :), 'MarkerEdgeColor', 'n', ...
			'DisplayName', sprintf('Pair Strategy %d', m));
end
hold off;
legend('show', 'FontSize', 12);
xlabel('Fitness on Localization Performance');
ylabel('Fitness on Surveillance Performance');
grid on;
box on;
% saveas(fig, '../Image/Pre_Simulation/GlobalArch_PS_4.svg');
% saveas(fig, '../Image/Pre_Simulation/GlobalArch_PS_4.fig');

% 对比现有主控档案、蒙特卡洛仿真和随机布阵的粒子分布情况
Super_MasterArchive = load('../Data/M1/MasterArchive.mat').MasterArchive;
RandomArchive = load('../Data/SortedSchemes.mat').SortedSchemes;

fig = figure(FigureN);
FigureN = FigureN + 1;
set(fig, 'Position', [100, 100, 700, 560]);
hold on;
CRLB_ExtArcFitness = arrayfun(@(x) x.Weighted_CRLB, RandomArchive);
CR_ExtArcFitness = arrayfun(@(x) x.CR_Fitness, RandomArchive);
scatter(CRLB_ExtArcFitness, 1-CR_ExtArcFitness, 50, ... 
        'Marker', Symbol(1), 'MarkerFaceColor', cmap(1, :), 'MarkerEdgeColor', 'n', ...
        'DisplayName', sprintf('Random Archive'));

CRLB_ExtArcFitness = arrayfun(@(x) x.CRLB_HistIndividualOptFitness, MasterArchive);
CR_ExtArcFitness = arrayfun(@(x) x.CR_HistIndividualOptFitness, MasterArchive);
scatter(CRLB_ExtArcFitness, 1-CR_ExtArcFitness, 50, ... 
        'Marker', Symbol(2), 'MarkerFaceColor', cmap(2, :), 'MarkerEdgeColor', 'n', ...
        'DisplayName', sprintf('Master Archive'));

CRLB_ExtArcFitness = arrayfun(@(x) x.CRLB_HistIndividualOptFitness, Super_MasterArchive);
CR_ExtArcFitness = arrayfun(@(x) x.CR_HistIndividualOptFitness, Super_MasterArchive);
scatter(CRLB_ExtArcFitness, 1-CR_ExtArcFitness, 50, ... 
        'Marker', Symbol(3), 'MarkerFaceColor', cmap(3, :), 'MarkerEdgeColor', 'n', ...
        'DisplayName', sprintf('Super Master Archive'));
hold off;
legend('show', 'FontSize', 12);
xlabel('Weighted RMSE', 'FontSize', 12);
ylabel('Coverage', 'FontSize', 12);
grid on;
box on;

% 绘制主控档案在迭代过程中的收敛情况
fig = figure(FigureN);
FigureN = FigureN + 1;
set(fig, 'Position', [100, 100, 700, 560]);
hold on;
for i = 1:4
	DataPath = sprintf('../Data/Ex_4/MasterArchive_Cvg%d.mat', i);

	MasterArchive_Cvg = load(DataPath).MasterArchive;

	CRLB_ExtArcFitness = arrayfun(@(x) x.CRLB_HistIndividualOptFitness, MasterArchive_Cvg);
	CR_ExtArcFitness = arrayfun(@(x) x.CR_HistIndividualOptFitness, MasterArchive_Cvg);

	scatter(CRLB_ExtArcFitness, 1-CR_ExtArcFitness, 50, ... 
        	'Marker', Symbol(i), 'MarkerFaceColor', cmap(i, :), 'MarkerEdgeColor', 'n', ...
        	'DisplayName', sprintf('Iterations %d', i * 2));
end
hold off;
legend('show', 'FontSize', 12);
xlabel('Weighted RMSE', 'FontSize', 12);
ylabel('Coverage', 'FontSize', 12);
grid on;
box on;