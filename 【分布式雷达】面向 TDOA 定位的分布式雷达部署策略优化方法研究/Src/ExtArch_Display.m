%% 外部档案处理脚本 (包含global archive和master archive的处理)
% 功能：读取粒子数据，进行进一步处理
%% Author：冯柯维
%% 时间：2025.02.14
clear; clc; close all;
%% 加载数据
MasterArchive = load('../Data/S1/MasterArchive.mat').MasterArchive;
GlobalArchive = load('../Data/S1/GlobalArchive.mat').GlobalArchive;
RandomArchive = load('../Data/SortedSchemes.mat').SortedSchemes;
Super_MasterArchive = load('../Data/M1/MasterArchive.mat').MasterArchive;

%% 读取节点-KS分配方案
FilePath = '../KS_2_Radar_5.mat';
PairStrategy = Load_PairStrategy(FilePath);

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

% 雷达任务区域
RMA.X = X(1):2e3:X(end);
RMA.Y = RDA.Y(end):2e3:Y(end);
RMA.XRange = RMA.X(end) - RMA.X(1);
RMA.YRange = RMA.Y(end) - RMA.Y(1);
RMA.GridNum = length(RMA.Y) * length(RMA.X);% 网格点数量
RMA.CoveredNum = cell(4, 1);

% 无关区域
URA.X = [X(1):2e3:RDA.X(1), RDA.X(end):2e3:X(end)];
URA.Y = [Y(1):2e3:RDA.Y(end), Y(1):2e3:RDA.Y(end)];

% 雷达任务区域的关键子区（Key Subareas）
KeySubareaNum = Para.RadiationNum;% 关键区域数量
KeySubareas(1).CoordinateBoundary = [-41, -16, 219, 250] * 1e3;
KeySubareas(2).CoordinateBoundary = [131, 157, 117, 143] * 1e3;
for i = 1:KeySubareaNum
    % KeySubareas(i).CoordinateBoundary = KS_Capture(Para.RadiationAzi(i), Para.MainArrayAziErr, Para.RadiationDistance, Para.RadiationDisRange);% 获取关键子区边界坐标
    KeySubareas(i).XGrid = KeySubareas(i).CoordinateBoundary(1):2e3:KeySubareas(i).CoordinateBoundary(2);% 网格点x坐标
    KeySubareas(i).YGrid = KeySubareas(i).CoordinateBoundary(3):2e3:KeySubareas(i).CoordinateBoundary(4);% 网格点y坐标
    KeySubareas(i).GridNum = length(KeySubareas(i).XGrid) * length(KeySubareas(i).YGrid);
    KeySubareas(i).CRLB = cell(4, 1);
end

%% 预设系数及部分变量初始化
[CR_MeshX, CR_MeshY] = meshgrid(RMA.X, RMA.Y);% 获取RMA网格点坐标
CR_MeshX = repmat(reshape(CR_MeshX, [], 1), 1, RadarNum);% 将坐标进行重复，结果大小为RMA.GridNum * RadarNum
CR_MeshY = repmat(reshape(CR_MeshY, [], 1), 1, RadarNum);

%% 计算master archive中粒子的定位性能和监视性能
IterationFlag = 0;
Ex_ArcLoc = cell(4, 1);
PS = cell(4, 1);
Ex_ArcLoc{1} = reshape(MasterArchive(1).Particle, RadarNum, RadarOptDim);
PS{1} = PairStrategy(:, :, MasterArchive(1).PSNumber);
Ex_ArcLoc{2} = reshape(RandomArchive(1).Particle, RadarNum, RadarOptDim);
PS{2} = PairStrategy(:, :, RandomArchive(1).PSNumber);
Ex_ArcLoc{3} = reshape(MasterArchive(end).Particle, RadarNum, RadarOptDim);
PS{3} = PairStrategy(:, :, MasterArchive(end).PSNumber);
Ex_ArcLoc{4} = reshape(RandomArchive(end).Particle, RadarNum, RadarOptDim);
PS{4} = PairStrategy(:, :, RandomArchive(end).PSNumber);

Max_CRLB_A = zeros(4, 2);
CR = zeros(4, 1);

for i = 1:4
    % 计算定位性能
    for j = 1:KeySubareaNum         % 遍历关键子区
        % [TotalError, ~] = Calc_KSGrid_Error(Pj, KeySubareas(j).XGrid, KeySubareas(j).YGrid, MeasurementSD, Swarm(m).GlobalOpt, Para);% 计算相关噪声

        [Max_CRLB_A(i, j), KeySubareas(j).CRLB{i}] = Calc_KS_CRLBTrace(IterationFlag, KeySubareas(j).XGrid, KeySubareas(j).YGrid, ...
                                        Ex_ArcLoc{i}(PS{i}(j, :), :), Para.RadiationHeight, MeasurementSD);% 计算CRLB矩阵的迹
    end

    % 计算覆盖率
    [~, CR(i), RMA.CoveredNum{i}] = Calc_RMA_CR(CR_MeshX, CR_MeshY, Ex_ArcLoc{i}, RMA, Para.MaxAngleAzi);
end

%% 绘图
close all;

% % 设置全局字体和字体大小
% set(groot, 'DefaultAxesFontName', 'Arial'); % 坐标轴字体
% set(groot, 'DefaultTextFontName', 'Arial'); % 文本字体
% set(groot, 'DefaultAxesFontSize', 10); % 坐标轴字体大小
% set(groot, 'DefaultTextFontSize', 12); % 文本字体大小

FigureN = 1;
% % 绘制关键子区的CRLB
% for i = 1:2
%     fig = figure(FigureN);
%     FigureN = FigureN + 1;
%     set(fig, 'Position', [100, 100, 700, 560]);
%     axes('XLim', [X(1), X(end)]/1e3, 'YLim', [Y(1), Y(end)]/1e3);% 绘制坐标范围
%     hold on;
%     rectangle('Position', [RDA.X(1)/1e3, RDA.Y(1)/1e3, RDA.XRange/1e3, RDA.YRange/1e3], ...
%                           'EdgeColor', 'k', 'LineWidth', 1);
%     rectangle('Position', [RMA.X(1)/1e3, RMA.Y(1)/1e3, RMA.XRange/1e3, RMA.YRange/1e3], ...
%                           'EdgeColor', 'k', 'LineWidth', 1);
%     for j = 1:KeySubareaNum
%         % % 绘制等高线图
%         [C, h] = contour(KeySubareas(j).XGrid/1e3, KeySubareas(j).YGrid/1e3, KeySubareas(j).CRLB{i}, 8);% 绘制关键子区CRLB
%         t = clabel(C, h, 'manual', 'FontSize', 8);% 手动标注等高线，并获取文本对象句柄

%         % 格式化标注文本为整数
%         for k = 1:length(t)
%             % 获取当前文本内容
%             currentLabel = str2double(t(k).String);
%             % 使用 sprintf 格式化文本
%             t(k).String = sprintf('%d', round(currentLabel));
%         end

%         rectangle('Position', [KeySubareas(j).XGrid(1)/1e3, KeySubareas(j).YGrid(1)/1e3, ... 
%                               (KeySubareas(j).XGrid(end)-KeySubareas(j).XGrid(1))/1e3, ... 
%                               (KeySubareas(j).YGrid(end)-KeySubareas(j).YGrid(1))/1e3], ...
%                               'EdgeColor', 'k', 'LineWidth', 0.6);% 绘制关键子区边界
%         text(KeySubareas(j).XGrid(1)/1e3+15, KeySubareas(j).YGrid(1)/1e3-17, ... 
%             ['KS ', int2str(j), sprintf('\n%.1fm', Max_CRLB_A(i, j))], ... 
%             'FontSize', 15, 'HorizontalAlignment', 'center');
%     end
%     scatter(Ex_ArcLoc{i}(:, 1)/1e3, Ex_ArcLoc{i}(:, 2)/1e3, 50, ... 
%             'Marker', '^', 'MarkerFaceColor', 'white', 'MarkerEdgeColor', 'black', 'LineWidth', 1, 'DisplayName', 'Radar Node');
%     hold off;
%     xlabel('X (km)', 'FontSize', 12);
%     ylabel('Y (km)', 'FontSize', 12);
%     grid on;
%     box on;

%     if mod(i, 2) ~= 0
%         saveas(fig, '../Image/Ex_1/Solution_Focused_on_Loc_MasterArchive.svg');
%         saveas(fig, '../Image/Ex_1/Solution_Focused_on_Loc_MasterArchive.fig');
%     else 
%         saveas(fig, '../Image/Ex_1/Solution_Focused_on_Loc_RandomArchive.svg');
%         saveas(fig, '../Image/Ex_1/Solution_Focused_on_Loc_RandomArchive.fig');
%     end
% end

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
% for i = 3:4
%     EndPoint(:, 1, 1) = Ex_ArcLoc{i}(:, 1) + l * cos(Ex_ArcLoc{i}(:, 3) + Para.MaxAngleAzi/2);% 左端点横坐标
%     EndPoint(:, 2, 1) = Ex_ArcLoc{i}(:, 1) + l * cos(Ex_ArcLoc{i}(:, 3) - Para.MaxAngleAzi/2);% 右端点横坐标
%     EndPoint(:, 1, 2) = Ex_ArcLoc{i}(:, 2) + l * sin(Ex_ArcLoc{i}(:, 3) + Para.MaxAngleAzi/2);% 左端点纵坐标
%     EndPoint(:, 2, 2) = Ex_ArcLoc{i}(:, 2) + l * sin(Ex_ArcLoc{i}(:, 3) - Para.MaxAngleAzi/2);% 右端点纵坐标
%     fig = figure(FigureN);
%     FigureN = FigureN + 1;
%     set(fig, 'Position', [100, 100, 700, 560]);
%     axes('XLim', [X(1), X(end)]/1e3, 'YLim', [Y(1), Y(end)]/1e3);% 坐标显示范围
%     colormap(cmap);% 设置颜色映射
%     hold on;
%     pcolor(RMA.X/1e3, RMA.Y/1e3, RMA.CoveredNum{i});% 绘制雷达任务区监视率
%     % pcolor(URA.X/1e3, URA.Y/1e3, zeros(length(URA.Y), length(URA.X)));
%     pcolor(RDA.X/1e3, RDA.Y/1e3, zeros(length(RDA.Y), length(RDA.X)));% 绘制雷达部署区
%     rectangle('Position', [RDA.X(1)/1e3, RDA.Y(1)/1e3, RDA.XRange/1e3, RDA.YRange/1e3], ...
%                           'EdgeColor', 'k', 'LineWidth', 1);% 绘制雷达部署区
%     shading flat;% 隐藏色块间的网格线
%     for j = 1:KeySubareaNum         % 绘制关键子区
%         rectangle('Position', [KeySubareas(j).XGrid(1)/1e3, KeySubareas(j).YGrid(1)/1e3, ... 
%                               (KeySubareas(j).XGrid(end)-KeySubareas(j).XGrid(1))/1e3, ... 
%                               (KeySubareas(j).YGrid(end)-KeySubareas(j).YGrid(1))/1e3], ...
%                               'EdgeColor', 'k', 'LineWidth', 1);% 绘制关键子区边界
%     end
%     for k = 1:RadarNum
%         line([Ex_ArcLoc{i}(k, 1), EndPoint(k, 1, 1)]/1e3, [Ex_ArcLoc{i}(k, 2), EndPoint(k, 1, 2)]/1e3, ... 
%                 'Color', 'k', 'LineWidth', 1);% 左侧射线
%         line([Ex_ArcLoc{i}(k, 1), EndPoint(k, 2, 1)]/1e3, [Ex_ArcLoc{i}(k, 2), EndPoint(k, 2, 2)]/1e3, ... 
%                 'Color', 'k', 'LineWidth', 1);% 右侧射线
%     end
%     text(-165, 40, sprintf('Coverage: %.1f%%', CR(i)*100), 'Color', 'k', 'FontWeight', 'bold', 'FontSize', 15);
%     scatter(Ex_ArcLoc{i}(:, 1)/1e3, Ex_ArcLoc{i}(:, 2)/1e3, 50, ... 
%             'Marker', '^', 'MarkerFaceColor', 'white', 'MarkerEdgeColor', 'black', 'LineWidth', 1);
%     hold off;
%     xlabel('X (km)', 'FontSize', 12);
%     ylabel('Y (km)', 'FontSize', 12);
%     colorbar('Ticks', (1:2:11)*5/12, 'TickLabels', {'0', '1', '2', '3', '4', '5'});
%     caxis([0, 5]);
%     box on;

%     if mod(i, 2) ~= 0
%         saveas(fig, '../Image/Ex_1/Solution_Focused_on_Sur_MasterArchive.svg');
%         saveas(fig, '../Image/Ex_1/Solution_Focused_on_Sur_MasterArchive.fig');
%     else 
%         saveas(fig, '../Image/Ex_1/Solution_Focused_on_Sur_RandomArchive.svg');
%         saveas(fig, '../Image/Ex_1/Solution_Focused_on_Sur_RandomArchive.fig');
%     end
% end

% % 绘制档案对比图
% cmap = [
%     0    0.4470    0.7410; % 蓝色
%     0.8500    0.3250    0.0980; % 橙色
%     0.9290    0.6940    0.1250; % 黄色
%     0.4940    0.1840    0.5560; % 紫色
% ];
% Symbol = ['d'; 'v'; '*'; '+'];

% fig = figure(FigureN);
% FigureN = FigureN + 1;
% set(fig, 'Position', [100, 100, 700, 560]);
% CRLB_ExtArcFitness = arrayfun(@(x) x.CRLB_HistIndividualOptFitness, MasterArchive);
% CR_ExtArcFitness = arrayfun(@(x) x.CR_HistIndividualOptFitness, MasterArchive);
% hold on;
% plot(CRLB_ExtArcFitness, 1-CR_ExtArcFitness, ... 
%     'LineStyle', '--', 'Marker', 's', 'MarkerSize', 12, 'Color', 'r', 'LineWidth', 1.5, ...
%         'DisplayName', sprintf('Non-dominated Solution Set'));

% for m = 1:M
%     CRLB_ExtArcFitness = arrayfun(@(x) x.CRLB_HistIndividualOptFitness, GlobalArchive(m).ExternalArchive);
%     CR_ExtArcFitness = arrayfun(@(x) x.CR_HistIndividualOptFitness, GlobalArchive(m).ExternalArchive);
%     scatter(CRLB_ExtArcFitness, 1-CR_ExtArcFitness, 40, ... 
%             'Marker', Symbol(m), 'MarkerFaceColor', cmap(m, :), 'MarkerEdgeColor', cmap(m, :),'LineWidth', 1.5, ...
%             'DisplayName', sprintf('Assignment Strategy %d', m));
% end

% CRLB_ExtArcFitness = arrayfun(@(x) x.Weighted_CRLB, RandomArchive);
% CR_ExtArcFitness = arrayfun(@(x) x.CR_Fitness, RandomArchive);
% scatter(CRLB_ExtArcFitness, 1-CR_ExtArcFitness, 40, ... 
%         'Marker', 'o', 'MarkerFaceColor', 'k', 'MarkerEdgeColor', 'n', ...
%         'DisplayName', sprintf('Random Solution Set'));
% hold off;
% legend('show', 'Location', 'southeast', 'FontSize', 12);
% xlabel('Weighted RMSE', 'FontSize', 12);
% ylabel('Coverage', 'FontSize', 12);
% grid on;
% box on;
% % saveas(fig, '../Image/Ex_1/Master_Global_Random_Comparison.svg');
% % saveas(fig, '../Image/Ex_1/Master_Global_Random_Comparison.fig');

% % 对比4个不同初始种群的解集和Monte Carlo仿真得到的解集
% cmap = [
%     0    0.4470    0.7410; % 蓝色
%     0.8500    0.3250    0.0980; % 橙色
%     0.9290    0.6940    0.1250; % 黄色
%     0.4940    0.1840    0.5560; % 紫色
% ];
% Symbol = ['d'; 'v'; '*'; '+'];

% fig = figure(FigureN);
% FigureN = FigureN + 1;
% set(fig, 'Position', [100, 100, 700, 560]);
% CRLB_ExtArcFitness = arrayfun(@(x) x.CRLB_HistIndividualOptFitness, Super_MasterArchive);
% CR_ExtArcFitness = arrayfun(@(x) x.CR_HistIndividualOptFitness, Super_MasterArchive);
% hold on;
% plot(CRLB_ExtArcFitness, 1-CR_ExtArcFitness, ... 
%     'LineStyle', '--', 'Marker', 's', 'MarkerSize', 10, 'MarkerFaceColor', 'r', 'Color', 'r', 'LineWidth', 1.5, ...
%         'DisplayName', sprintf('Reference Solution Set'));

% for i = 1:4
%     MasterArchive = load(sprintf('../Data/S%d/MasterArchive.mat', i)).MasterArchive;
    
%     CRLB_ExtArcFitness = arrayfun(@(x) x.CRLB_HistIndividualOptFitness, MasterArchive);
%     CR_ExtArcFitness = arrayfun(@(x) x.CR_HistIndividualOptFitness, MasterArchive);
%     plot(CRLB_ExtArcFitness, 1-CR_ExtArcFitness, ... 
%     'LineStyle', '--', 'Marker', Symbol(i), 'MarkerSize', 6, 'MarkerFaceColor', cmap(i, :), 'Color', cmap(i, :), 'LineWidth', 1.5, ...
%         'DisplayName', sprintf('Initial Swarm %d', i));
% end
% hold off;
% legend('show', 'Location', 'southeast', 'FontSize', 12);
% xlabel('Weighted RMSE', 'FontSize', 12);
% ylabel('Coverage', 'FontSize', 12);
% grid on;
% box on;
% % saveas(fig, '../Image/Ex_2/Convergence_4_Initial_Swarm.svg');
% % saveas(fig, '../Image/Ex_2/Convergence_4_Initial_Swarm.fig');

% 计算世代距离
fig = figure(FigureN);
FigureN = FigureN + 1;
set(fig, 'Position', [100, 100, 700, 560]);
GD = zeros(5, 1);
RefPoints = load('../Data/M1/RefPoints.mat').RefPoints;
NormBound = [Para.CRLB_NormBound, Para.CR_NormBound];

CRLB_ExtArcFitness = arrayfun(@(x) x.Weighted_CRLB, RandomArchive);
CR_ExtArcFitness = arrayfun(@(x) x.CR_Fitness, RandomArchive);
RandomPoints = [CRLB_ExtArcFitness', CR_ExtArcFitness'];
GD(5) = Calc_GenerationDistance(NormBound, RandomPoints, RefPoints);

for i = 1:4
    MasterArchive = load(sprintf('../Data/S%d/MasterArchive.mat', i)).MasterArchive;
    CRLB_ExtArcFitness = arrayfun(@(x) x.CRLB_HistIndividualOptFitness, MasterArchive);
    CR_ExtArcFitness = arrayfun(@(x) x.CR_HistIndividualOptFitness, MasterArchive);
    MasterPoints = [CRLB_ExtArcFitness', CR_ExtArcFitness'];
    GD(i) = Calc_GenerationDistance(NormBound, MasterPoints, RefPoints);
end

Name = {'', '', '', '', ''};

bar(GD);
xticklabels(Name); % 设置x轴刻度标签
xlabel('Swarms', 'FontSize', 12);
ylabel('Generation Distance', 'FontSize', 12);
grid on;
box on;
saveas(fig, '../Image/Ex_2/Generation_Distance.svg');
saveas(fig, '../Image/Ex_2/Generation_Distance.fig');

