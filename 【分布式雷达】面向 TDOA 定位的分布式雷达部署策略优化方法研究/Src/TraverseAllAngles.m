%% ------------------------------------函数说明-------------------------------------
%% 功能：遍历角度值，获取最大覆盖范围
%% 输入：
% EdgePoint：所有KS的下边缘点，[KS1 x, KS1 y, KS1 z; ... ; KSN x, KSN y, KSN z]
% Para：参数结构体
% ParticleN：粒子结构体，包含雷达坐标和一组未规划的雷达指向
% RMA：雷达任务区结构体
% dAngle：遍历角度时的增量大小
%% 输出：
% Particle：规划指向后的粒子结构体
%% 函数主体
function Particle = TraverseAllAngles(EdgePoints, Para, ParticleN, RMA, dAngle)
    % 网格初始化
    [CR_MeshX, CR_MeshY] = meshgrid(RMA.X, RMA.Y);% 获取RMA网格点坐标
    CR_MeshX = repmat(reshape(CR_MeshX, 1, []), Para.RadarNum, 1);% 将坐标进行重复，结果大小为RMA.GridNum*RadarNum
    CR_MeshY = repmat(reshape(CR_MeshY, 1, []), Para.RadarNum, 1);

    % 初始化角度值
    SlopeAngle = cell(size(EdgePoints, 1), 1);
    for i = 1:size(EdgePoints, 1)
        SlopeAngle{i} = atan((EdgePoints(i, 2) - ParticleN(:, 2)) ... 
                            ./ (EdgePoints(i, 1) - ParticleN(:, 1)));% 计算KS边缘点与雷达连线的倾斜角
        SlopeAngle{i}(SlopeAngle{i} < 0) = SlopeAngle{i}(SlopeAngle{i} < 0) + pi;% 将atan返回值范围移动到0~pi上
    end

    AngleMargin = (Para.MaxAngleAzi - abs(SlopeAngle{1}(3:5) - SlopeAngle{end}(3:5))) / 2;% 计算角度裕量
    AngleMargin(AngleMargin < 0) = 0;% 将角度裕量不为正的元素置零

    Start_Angle_R1 = SlopeAngle{1}(1) - Para.MaxAngleAzi / 2;
    Start_Angle_R2 = SlopeAngle{3}(2) - Para.MaxAngleAzi / 2;
    Start_Angle_R3 = (SlopeAngle{1}(3) + SlopeAngle{end}(3)) / 2 - AngleMargin(1);
    Start_Angle_R4 = (SlopeAngle{1}(4) + SlopeAngle{end}(4)) / 2 - AngleMargin(2);
    Start_Angle_R5 = (SlopeAngle{1}(5) + SlopeAngle{end}(5)) / 2 - AngleMargin(3);

    End_Angle_R1 = SlopeAngle{2}(1) + Para.MaxAngleAzi / 2;
    End_Angle_R2 = SlopeAngle{end}(2) + Para.MaxAngleAzi / 2;
    End_Angle_R3 = (SlopeAngle{1}(3) + SlopeAngle{end}(3)) / 2 + AngleMargin(1);
    End_Angle_R4 = (SlopeAngle{1}(4) + SlopeAngle{end}(4)) / 2 + AngleMargin(2);
    End_Angle_R5 = (SlopeAngle{1}(5) + SlopeAngle{end}(5)) / 2 + AngleMargin(3);

    GridSlopeAngle = atan((CR_MeshY - ParticleN(:, 2)) ./ (CR_MeshX - ParticleN(:, 1)));% 计算网格点与雷达连线的倾斜角
    GridSlopeAngle(GridSlopeAngle < 0) = GridSlopeAngle(GridSlopeAngle < 0) + pi;% 将atan返回值范围移动到0~pi上

    Max_CoveredNum = 0;% 雷达覆盖最多的网格点数量

    for A1 = Start_Angle_R1:3*dAngle:End_Angle_R1
        for A2 = Start_Angle_R2:3*dAngle:End_Angle_R2
            for A3 = Start_Angle_R3:dAngle:End_Angle_R3
                for A4 = Start_Angle_R4:dAngle:End_Angle_R4
                    for A5 = Start_Angle_R5:dAngle:End_Angle_R5
                        ParticleN(:, 3) = [A1; A2; A3; A4; A5];
                        Angle = abs(GridSlopeAngle - ParticleN(:, 3));% 计算网格点与雷达指向线的夹角
                        CoverageSituation = sum(Angle <= Para.MaxAngleAzi/2);% 计算网格点各有多少雷达覆盖
                        if Max_CoveredNum < sum(CoverageSituation >= 4)
                            Max_CoveredNum = sum(CoverageSituation >= 4);
                            Particle = ParticleN;
                        end
                    end
                end
            end
        end
    end
end