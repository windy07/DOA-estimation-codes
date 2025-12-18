%% ------------------------------------函数说明-------------------------------------
%% 功能：根据雷达测向信息获取关键子区坐标范围的粗估计
%% 输入：
% Theta：主雷达测向角度，范围：-90~90，单位：度
% dtheta：主雷达波束宽度，单位：度
% Range：目标到坐标原点距离的粗估计，单位：m
% dr：目标可能出现位置的范围，单位：m
%% 输出：
% Boundary = [x_LowerBound, x_UpperBound, y_LowerBound, y_UpperBound]
% x_LowerBound：KS横坐标下界
% x_UpperBound：KS横坐标上界
% y_LowerBound：KS纵坐标下界
% y_UpperBound：KS纵坐标上界
%% 函数主体
function Boundary = KS_Capture(Theta, dtheta, Range, dr)

	NearPoint = (Range - dr) * [sin(Theta/180*pi), cos(Theta/180*pi)];% 梯形近点坐标，[x, y]
	FarPoint = (Range + dr) * [sin(Theta/180*pi), cos(Theta/180*pi)];% 梯形远点坐标
	ShortEdge_Length = (Range - dr) * dtheta;% 梯形短边长度
	LongEdge_Length = (Range + dr) * dtheta;% 梯形长边长度

	if Theta >= 0
		x_LowerBound = NearPoint(1) - cos(Theta/180*pi)*ShortEdge_Length/2;
		y_LowerBound = NearPoint(2) - abs(sin(Theta/180*pi))*ShortEdge_Length/2;
		x_UpperBound = FarPoint(1) + cos(Theta/180*pi)*LongEdge_Length/2;
		y_UpperBound = FarPoint(2) + abs(sin(Theta/180*pi))*LongEdge_Length/2;
	else
		x_LowerBound = FarPoint(1) - cos(Theta/180*pi)*ShortEdge_Length/2;
		y_LowerBound = NearPoint(2) - abs(sin(Theta/180*pi))*ShortEdge_Length/2;
		x_UpperBound = NearPoint(1) + cos(Theta/180*pi)*LongEdge_Length/2;
		y_UpperBound = FarPoint(2) + abs(sin(Theta/180*pi))*LongEdge_Length/2;
	end

	Boundary = [x_LowerBound, x_UpperBound, y_LowerBound, y_UpperBound];
end