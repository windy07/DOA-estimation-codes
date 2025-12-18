%% 随机布阵方案生成脚本
% 功能：随机生成布阵方案，筛选出其中互不支配的方案，并存储所有方案的数据
%% Author：冯柯维
%% 时间：2025.02.14
clear; clc; close all;
%% 读取节点-KS分配方案
FilePath = '../KS_2_Radar_5.mat';
PairStrategy = Load_PairStrategy(FilePath);

%% 基本参数
Para = ParameterSetting();% 加载雷达相关参数
c = Para.c;% 光速
RadarNum = Para.RadarNum;% 雷达数
RadarOptDim = Para.RadarOptDim;% 优化维度
CRLB_Threshold = inf;

% 设置粒子群相关参数
Iterations = Para.Iterations;% 迭代次数
M = size(PairStrategy, 3);% 种群数
N = Para.ParticleNum;% 粒子数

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
    KeySubareas(i).CRLB = zeros(length(KeySubareas(i).YGrid), length(KeySubareas(i).XGrid));% CRLB值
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
CR_MeshX = repmat(reshape(CR_MeshX, [], 1), 1, RadarNum);% 将坐标进行重复，结果大小为RMA.GridNum * RadarNum
CR_MeshY = repmat(reshape(CR_MeshY, [], 1), 1, RadarNum);

%% 随机生成布阵方案，记录加权GDOP和覆盖率
NumSchemes = 20000;% 每种配对策略生成的随机方案数量
TotalNum_Schemes = 0;% 已采集的方案数量
cnt = 0;% 已采集的布阵方案数量计数器

% RandomSchemes = load('../Data/RandomSchemes.mat').RandomSchemes;
tic;
RandomSchemes = struct('Particle', [], 'Weighted_CRLB', [], 'CR_Fitness', [], 'PSNumber', []);% 初始化所要采集的布阵方案
% 开始生成随机布阵方案
IterationFlag = 1;
for i = 1:M
    PS = PairStrategy(:, :, i);
    PS_RadarNum = sum(PS, 2);% 计算每个KS有多少个节点覆盖
    while cnt < NumSchemes
        Particle = SwarmInit(1, EdgePoints, Para, PS, RDA, Circle).Particle;
        % 采集定位性能
        for j = 1:KeySubareaNum         % 遍历关键子区
            [Max_CRLB_A(j), ~] = Calc_KS_CRLBTrace(IterationFlag, KeySubareas(j).XGrid, KeySubareas(j).YGrid, ...
                                    reshape(Particle(1, PS(j, :), :), PS_RadarNum(j), RadarOptDim), ...
                                    Para.RadiationHeight, MeasurementSD);% 计算CRLB矩阵的迹
        end

        if Max_CRLB_A' * w_Loc <= CRLB_Threshold
            cnt = cnt + 1;
            TotalNum_Schemes = TotalNum_Schemes + 1;

            RandomSchemes(TotalNum_Schemes).Weighted_CRLB = Max_CRLB_A' * w_Loc;
            RandomSchemes(TotalNum_Schemes).Particle = Particle;
            RandomSchemes(TotalNum_Schemes).PSNumber = i;
            % 加权CRLB_A满足条件后再计算监视性能
            [RandomSchemes(TotalNum_Schemes).CR_Fitness, ~, ~] = Calc_RMA_CR(CR_MeshX, CR_MeshY, reshape(Particle(1, :, :), RadarNum, RadarOptDim), RMA, Para.MaxAngleAzi);
            
        end
    end
    fprintf('Swarm: %d\n', i);
    cnt = 0;
end

%% Non-dominated Sorting, 算法类似 CreateSchemesSorted 函数
% SortedSchemes = load('../Data/SortedSchemes.mat').SortedSchemes;

SortedSchemes = struct('Particle', [], 'Weighted_CRLB', [], 'CR_Fitness', [], 'PSNumber', []);% 初始化筛选后的解集
SortedSchemes(1) = RandomSchemes(1);
SortedSchemes_Size = 1;
for i = 1:numel(RandomSchemes)
    AddFlag = 1;
    DeleteFlag = 0;
    DeleteNum = [];

    % 遍历筛选后的方案
    for j = 1:SortedSchemes_Size       % 遍历主控档案
        if (RandomSchemes(i).Weighted_CRLB >= SortedSchemes(j).Weighted_CRLB && ... % 两个适应度都更差
            RandomSchemes(i).CR_Fitness >= SortedSchemes(j).CR_Fitness)
            AddFlag = 0;
            break;
        elseif (RandomSchemes(i).Weighted_CRLB >= SortedSchemes(j).Weighted_CRLB && ... % 其中一个适应度更差
                RandomSchemes(i).CR_Fitness < SortedSchemes(j).CR_Fitness) || ... 
               (RandomSchemes(i).Weighted_CRLB < SortedSchemes(j).Weighted_CRLB && ...
                RandomSchemes(i).CR_Fitness >= SortedSchemes(j).CR_Fitness)
            continue;
        elseif (RandomSchemes(i).Weighted_CRLB < SortedSchemes(j).Weighted_CRLB && ... % 两个适应度都更好
                RandomSchemes(i).CR_Fitness < SortedSchemes(j).CR_Fitness)
            DeleteNum = [DeleteNum, j];
            DeleteFlag = 1;
            continue;
        end
    end

    if DeleteFlag == 1
        LogicIndices = true(size(SortedSchemes));% 创建逻辑向量，用于删除粒子
        LogicIndices(DeleteNum) = false;% 获取被删除位置
        SortedSchemes = SortedSchemes(LogicIndices);% 删除粒子
        SortedSchemes_Size = SortedSchemes_Size - length(DeleteNum);
    end

    if AddFlag == 0
        continue;
    else        % 直接添加粒子
        SortedSchemes(SortedSchemes_Size + 1) = RandomSchemes(i);
        SortedSchemes_Size = SortedSchemes_Size + 1;
    end
end

% 方案排序
DataToBeSorted = arrayfun(@(x) x.Weighted_CRLB, SortedSchemes);% 根据此数据进行排序
[~, SortedIdx] = sort(DataToBeSorted);% 获取排序后的索引
SortedSchemes = SortedSchemes(SortedIdx);% 排序

endtime = toc;
fprintf('用时: %.6f\n', endtime);

%% 保存数据
save(sprintf('../Data/S4/SortedSchemes.mat'), 'SortedSchemes');

%% 绘图
close all;

% 绘制Random Schemes粒子分布图
cmap = [
    0, 0, 1;      % 蓝色
    0, 0.8, 0;    % 绿色
    0.5, 0, 0.5;  % 紫色
    1, 0, 0;      % 红色
];
Symbol = ['o'; 'v'; 's'; 'd'];

fig = figure;
set(fig, 'Position', [100, 100, 700, 560]);
Weighted_CRLB = arrayfun(@(x) x.Weighted_CRLB, SortedSchemes);
CR_Fitness = arrayfun(@(x) x.CR_Fitness, SortedSchemes);
hold on;
for m = 1:M
    LogicIndices = [SortedSchemes.PSNumber] == m;
    scatter(Weighted_CRLB(LogicIndices), CR_Fitness(LogicIndices), 50, ... 
            'Marker', Symbol(m), 'MarkerFaceColor', cmap(m, :), 'MarkerEdgeColor', 'n', ...
            'DisplayName', sprintf('Pair Strategy %d', m));
end
hold off;
legend('show');
xlabel('WRMSE');
ylabel('CR Fitness');
grid on;
box on;

% % 绘制加权GDOP统计图
% fig = figure;
% set(fig, 'Position', [100, 100, 700, 560]);
% Num_Bins = 30;% 容器数量
% Weighted_CRLB = arrayfun(@(x) x.Weighted_CRLB, RandomSchemes);
% histogram(Weighted_CRLB, Num_Bins, ... 
%             'BinLimits', [min(Weighted_CRLB), max(Weighted_CRLB)], 'Normalization', 'probability');
% xlabel('Weighted GDOP', 'FontName', 'Times New Roman', 'FontSize', 15);
% ylabel('Probability', 'FontName', 'Times New Roman', 'FontSize', 15);
% grid on;
% box on;

% % 绘制覆盖率统计图
% fig = figure;
% set(fig, 'Position', [100, 100, 700, 560]);
% Num_Bins = 30;% 容器数量
% CR_Fitness = arrayfun(@(x) x.CR_Fitness, RandomSchemes);
% histogram(CR_Fitness, Num_Bins, ... 
%             'BinLimits', [min(CR_Fitness), max(CR_Fitness)], 'Normalization', 'probability');
% xlabel('Weighted GDOP', 'FontName', 'Times New Roman', 'FontSize', 15);
% ylabel('Probability', 'FontName', 'Times New Roman', 'FontSize', 15);
% grid on;
% box on;