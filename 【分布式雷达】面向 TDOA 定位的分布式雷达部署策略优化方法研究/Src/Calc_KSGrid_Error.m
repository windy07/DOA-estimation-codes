%% ------------------------------------函数说明------------------------------------- 注：此函数已停用
%% 功能：计算KS网格点的测量误差，该测量误差包含仪器测量误差和信噪比相关测量误差
%% 输入：
% Pj：辐射源发射功率
% XGrid：KS内横坐标点
% YGrid：KS内纵坐标点
% MeasurementSD：仪器误差
% SwarmLoc：粒子位置，即雷达站的坐标矩阵，大小N*3
%% 输出：
% TotalError：总噪声功率（总测量误差方差）
% CorrelatedNoise：SNR相关噪声项
%% 函数主体
function [TotalError, CorrelatedNoise] = Calc_KSGrid_Error(Pj, XGrid, YGrid, MeasurementSD, SwarmLoc, Para)
	[SNR_MeshX, SNR_MeshY] = meshgrid(XGrid, YGrid);
	SNR_MeshX = reshape(SNR_MeshX, [], 1);% 按列重整
	SNR_MeshY = reshape(SNR_MeshY, [], 1);
	SNR_MeshGridCoordinates = [SNR_MeshX, SNR_MeshY, Para.RadiationHeight*ones(length(SNR_MeshX), 1)];

	R_Recev = pdist2(SwarmLoc, SNR_MeshGridCoordinates);% 雷达站点距离KS网格点的距离，大小5*A，A为网格点数量
	SNR_Ind = (Pj * (10.^(Para.RecevGain/10)) * (Para.lambda^2) * (Para.RecevPatternFactor^2)) ... 
    		./ (((4*pi)^2) * (10^(Para.NoiseFactor/10))*Para.BoltzmannConst*Para.Temperature*Para.RecevBandwidth .* (R_Recev.^2) * (10^(Para.SystemLoss/10)));% 独立SNR
    
    SNR_Cor = zeros(size(SNR_Ind));% 相对于主雷达的SNR
    CorrelatedNoise = zeros(Para.RadarNum-1, length(XGrid)*length(YGrid));% 相关噪声
    
    % 取最后一个节点作为主雷达
    for i = 1:Para.RadarNum-1
    	SNR_Cor(i, :) = 2 * SNR_Ind(Para.RadarNum, :) .* SNR_Ind(i, :) ./ (SNR_Ind(Para.RadarNum, :) + SNR_Ind(i, :) + 1);
    	CorrelatedNoise(i, :) = (0.55 * Para.c / Para.RadiationBandwidth)^2 / Para.RecevBandwidth / Para.IntegrationTime ... 
    								.* (SNR_Ind(Para.RadarNum, :) + SNR_Ind(i, :) + 1) ./ (2 * SNR_Ind(Para.RadarNum, :) .* SNR_Ind(i, :));% 噪声功率计算
    end
%     SNR_Cor(Para.RadarNum, :) = SNR_Ind(Para.RadarNum, :);

    TotalError = CorrelatedNoise + MeasurementSD .^ 2;% 计算整体误差
    TotalError = reshape(TotalError', length(YGrid), length(XGrid), Para.RadarNum-1);% 按列整回
end