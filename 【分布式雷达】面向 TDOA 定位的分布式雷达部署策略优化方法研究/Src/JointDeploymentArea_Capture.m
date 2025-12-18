%% ------------------------------------函数说明-------------------------------------
%% 功能：根据干扰源位置，获取其边界圆的参数
%% Author：冯柯维
%% 输入：
% PointsOnCircle：圆上已知点的坐标A，B，大小2*3，[x1, y1, z1; x2, y2, z2]
% MaxAngleAzi：雷达方位向最大接收角度，单位：弧度
% RDA：雷达部署区结构体
%% 输出：
% Circle：圆参数结构体
%% 时间：2024.4.11
%% 函数主体
function Circle = JointDeploymentArea_Capture(PointsOnCircle, MaxAngleAzi, RDA)
    % 计算圆参数
    L = norm(PointsOnCircle(1, 1:2) - PointsOnCircle(2, 1:2));% 两个干扰源的欧氏距离
    M = (PointsOnCircle(1, 1:2) + PointsOnCircle(2, 1:2)) / 2;% A, B中点M的坐标
    Circle.Radius = L / 2 / sin(MaxAngleAzi);% 圆的半径

    % 计算圆心和M连线上的单位向量
    DeltaX = PointsOnCircle(2, 1) - PointsOnCircle(1, 1);
    DeltaY = PointsOnCircle(2, 2) - PointsOnCircle(1, 2);
    UnitVec = [-DeltaY / L, DeltaX / L];

    % 计算M和圆心的距离
    d = sqrt(Circle.Radius^2 - (L / 2)^2);

    Circle.Center = M - d * UnitVec;% 圆心坐标

    Circle.LowerBoundary = @(Xmatrix, Radius, Circle_Coor) -sqrt(Radius^2 - (Xmatrix - Circle_Coor(1)).^2) + Circle_Coor(2);

%     % 圆的方程
%     t = linspace(0, 2*pi, 1000);
%     a = Circle.Center(1) + Circle.Radius * cos(t);
%     b = Circle.Center(2) + Circle.Radius * sin(t);
%     figure;
%     plot(a/1e3, b/1e3);
%     hold on;
%     scatter(PointsOnCircle(:, 1)/1e3, PointsOnCircle(:, 2)/1e3);
%     hold on;
%     rectangle('Position', [RDA.X(1), RDA.Y(1), RDA.XRange, RDA.YRange]/1e3, 'EdgeColor', 'k');
%     axis equal;
%     axis([-180, 180, 0, 320]);
end