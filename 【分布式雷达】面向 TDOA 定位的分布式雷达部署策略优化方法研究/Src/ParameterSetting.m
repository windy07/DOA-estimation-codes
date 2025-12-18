%% ------------------------------------函数说明-------------------------------------
%% 功能：系统参数设置
%% 输入：
%% 输出：
% Para：参数结构体
function Para = ParameterSetting()
	% ------------------------------------参数构造---------------------------------------
    Para.c = 3e8;% 光速
	% 雷达参数
	Para.RadarNum = 5;% 雷达数量
	% Para.TransNum = 1;% 发射机数量
	Para.RecevNum = 5;% 接收机数量

	% Para.Pt = 1e8;% 雷达发射功率，单位：W
	% Para.TransGain = 30;% 雷达发射增益，单位：dB
	Para.RecevGain = 30;% 雷达接收增益，单位：dB
	Para.RecevBandwidth = 5e6;% 雷达接收机带宽，单位：Hz
	Para.SampleRate = 5e6;% 采样率
	% Para.TDOA_EstimatedTime = 60e-6;% TDOA估计时长
	Para.IntegrationTime = 2e-6;% 辐射源信号积累时间，单位：s
	Para.TransPatternFactor = 1;% 接收机方向图传播因子
	Para.RecevPatternFactor = 1;% 发射机方向图传播因子
	Para.SystemLoss = 10;% 系统损耗，单位：dB
	Para.NoiseFactor = 5;% 雷达接收机噪声系数，单位：dB
	Para.MaxAngleAzi = 2 * pi / 5;% 雷达方位向最大接收角度，单位：弧度

	% % 检测参数
	% Para.ExpectedDetectionProb = 0.8;% 期望检测概率
	% Para.Threshold = 34;% 恒虚警检测门限，线性值，即34倍的噪声功率
	% Para.FalseAlarmProb = exp(-Para.Threshold) * (1 + Para.Threshold + (Para.Threshold^2)/2 + (Para.Threshold^3)/6 + ... 
	% 							(Para.Threshold^4)/24 + (Para.Threshold^5)/120 + (Para.Threshold^6)/720 + ...
	% 							(Para.Threshold^7)/5040 + (Para.Threshold^8)/4032 + (Para.Threshold^9)/362880);% 虚警概率
	% Para.TransRecevRCS = 2*ones(Para.RecevNum);% 目标双基地RCS

	% 粒子群优化参数（部分）
	Para.Iterations = 2;% 迭代次数
	Para.ParticleNum = 100;% 粒子数量
	Para.c1 = 1.4;% 个体学习因子
	Para.c2 = 1.0;% 全局学习因子
	Para.RadarOptDim = 3;% 雷达优化维度
	Para.w_vmax = 0.9;% 最大惯性系数
	Para.w_vmin = 0.4;% 最小惯性系数
	Para.w_v = Para.w_vmax;% 惯性系数
	Para.VelocityLimitMax = 12e3;% 粒子速度最大限制
	Para.VelocityLimitMin = 3e3;% 粒子速度最小限制
	Para.VelocityLimit = Para.VelocityLimitMax;% 雷达速度限制
	Para.AngularVelocityLimit = pi / 50;% 雷达方位角角速度限制，单位：弧度

	% 评价指标相关参数
	Para.CRLB_Threshold = 1.5e3;% 定位性能入选门限
	Para.CRLB_NormBound = 920;
	Para.CR_NormBound = 0.4;

	% % 辐射源参数
	Para.RadiationPower = 50;% 辐射源功率，单位：W
	Para.RadiationBandwidth = 5e6;% 辐射源信号带宽
	% Para.RadiationAzi = abs(90 - [104.7; 13.9]);% 主雷达测得的辐射机方位角，单位：度
	Para.RadiationNum = 2;% 辐射源数量
	Para.RadiationHeight = 10e3;% 辐射源高度，单位：m
	% Para.RadiationDistance = 240e3;% 辐射源可能距离，单位：m
	% Para.RadiationDisRange = 20e3;% 辐射源在其方向上可能的分布范围，单位：m
	% Para.RadiationCoordinate = [zeros(length(Para.RadiationAzi), 2), 10e3*ones(length(Para.RadiationAzi), 1)];% 辐射源坐标
	% for i = 1:length(Para.RadiationAzi)
	% 	Para.RadiationCoordinate(i, 1) = sqrt(Para.RadiationDistance^2 - 10e3^2) * sind(Para.RadiationAzi(i));
	% 	Para.RadiationCoordinate(i, 2) = sqrt(Para.RadiationDistance^2 - 10e3^2) * cosd(Para.RadiationAzi(i));
	% end

	% 误差参数
	Para.LocationErr = 1;% 雷达站址误差标准差，单位：m
	Para.TimeMeasurementErr = 8e-9 ;% TDOA时间测量误差标准差，单位：s
	Para.MainArrayAziErr = 0.15 * pi / 180;% 主雷达方位测角误差标准差，单位：弧度
	Para.MainArrayEleErr = 0.3 * pi / 180;% 主雷达俯仰测角误差标准差，单位：弧度
	Para.AuxiliaryArrayAziErr = 0.5;% 辅助雷达方位测角误差标准差，单位：弧度

	% 信号参数
	Para.TransFreq = 3e9;% 载频，单位：Hz
	Para.Bandwidth = 5e6;% 信号带宽，单位：Hz
	Para.lambda = Para.c / Para.TransFreq;% 波长，单位：m

	% 其他参数
	Para.BoltzmannConst = 1.38e-23;% 玻尔兹曼常数
	Para.Temperature = 290;% 温度，单位：K
end