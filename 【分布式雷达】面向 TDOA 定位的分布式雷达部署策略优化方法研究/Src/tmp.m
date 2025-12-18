%% 传统多目标粒子群优化算法
% 对雷达阵型和波束指向进行优化，确保至少有4个雷达指向一个干扰源
%% Author：冯柯维
%% 时间：2024.11.12
clear; clc; close all;
%% 读取雷达-KS分配方案
FilePath = '../KS_2_Radar_5.mat';
PairStrategy = Load_PairStrategy(FilePath);
PairStrategy = reshape(PairStrategy(:, :, 4), 2, 5);

M = 4;

%% 基本参数
Para = ParameterSetting();% 加载雷达相关参数
c = Para.c;% 光速
RadarNum = Para.RadarNum;% 雷达数
RadarOptDim = Para.RadarOptDim;% 优化维度

% 设置定位任务参数
Pj = Para.RadiationPower;% 辐射源发射功率，单位：W
w_Loc = [0.4; 0.6];% 定位任务权重，每个值代表对应关键子区的重要程度
dx = 1; % 站址误差，单位：m
MeasurementSD = [Para.TimeMeasurementErr, Para.MainArrayAziErr, Para.MainArrayEleErr];% 仪器测量误差标准差，包含TDOA测量误差，AOA方位角测量误差，AOA俯仰角测量误差

%% 区域划分，分为雷达部署区域（RDA）和雷达任务区域（RSA）
% 雷达总区域，坐标范围X: -100km~100km，Y: 0~280km，网格大小2km*2km
X = -180e3:2e3:180e3;
Y = 0e3:2e3:300e3;

% 雷达部署区域，部署范围80km*80km，网格大小2km*2km
RDA.X = -40e3:2e3:40e3;
RDA.Y = 0:2e3:80e3;
RDA.XRange = 80e3;% 雷达横坐标可部署长度，单位：m
RDA.YRange = 80e3;% 雷达纵坐标可部署长度，单位：m

% 雷达任务区域，总区域中减去雷达部署区
RSA.X = X(1):2e3:X(end);
RSA.Y = RDA.Y(end):2e3:Y(end);
RSA.GridNum = length(RSA.Y) * length(RSA.X);% 网格点数量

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

%% 绘图
close all;

% 设置全局字体为 Times New Roman
set(groot, 'DefaultAxesFontName', 'Times New Roman'); % 坐标轴字体
set(groot, 'DefaultTextFontName', 'Times New Roman'); % 文本字体
set(groot, 'DefaultAxesFontSize', 12); % 坐标轴字体大小
set(groot, 'DefaultTextFontSize', 12); % 文本字体大小

FigureN = 1;

% 绘制关键子区的CRLB
fig = figure(FigureN);
FigureN = FigureN + 1;
set(fig, 'Position', [100, 100, 700, 560]);
axes('XLim', [X(1), X(end)]/1e3, 'YLim', [Y(1), Y(end)]/1e3);% 绘制坐标范围
hold on;
for j = 1:KeySubareaNum
	rectangle('Position', [KeySubareas(j).XGrid(1)/1e3, KeySubareas(j).YGrid(1)/1e3, ... 
						  (KeySubareas(j).XGrid(end)-KeySubareas(j).XGrid(1))/1e3, ... 
						  (KeySubareas(j).YGrid(end)-KeySubareas(j).YGrid(1))/1e3], ...
						  'EdgeColor', 'k', 'LineWidth', 0.5);% 绘制关键子区边界
	contour(KeySubareas(j).XGrid/1e3, KeySubareas(j).YGrid/1e3, zeros(length(KeySubareas(j).YGrid), length(KeySubareas(j).XGrid)));% 绘制关键子区CRLB
end
rectangle('Position', [RDA.X(1)/1e3, RDA.Y(1)/1e3, ... 
						  RDA.XRange/1e3, ... 
						  RDA.YRange/1e3], ...
						  'EdgeColor', 'k', 'LineWidth', 0.5);
line([X(1), X(end)]/1e3, [RDA.Y(end), RDA.Y(end)]/1e3, 'LineWidth', 0.5, 'Color', 'k');
hold off;
xlabel('X (km)');
ylabel('Y (km)');
grid on;
box on;