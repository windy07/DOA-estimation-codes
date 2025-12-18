%% ------------------------------------函数说明-------------------------------------
%% 功能：计算KS各网格点的CRLB矩阵的迹，并返回其中的最大值
%% 输入：
% IterationFlag：迭代指示变量，1表示迭代，0表示非迭代
% XGrid：关键子区网格点横坐标
% YGrid：关键子区网格点纵坐标
% SwarmLoc：粒子位置，即雷达站的坐标矩阵，大小N*3
% Z：观测高度
% TotalError：由测量误差和信噪比引起的整体误差功率
%% 输出：
% CRLB_Max：CRLB矩阵迹的最大值
% CRLB：关键子区CRLB矩阵的迹
%% 函数主体
function [CRLB_Max, CRLB] = Calc_KS_CRLBTrace(IterationFlag, XGrid, YGrid, SwarmLoc, Z, TotalError)
	if IterationFlag == 0
		CRLB = zeros(length(YGrid), length(XGrid));
		for j = 1:length(YGrid)
			for k = 1:length(XGrid)
				CRLB(j, k) = Calc_SqrtCRLB_A(SwarmLoc, [XGrid(k), YGrid(j), Z], TotalError);
			end
		end
		CRLB_Max = max(CRLB, [], 'all');
	else
		% 获取边界点的索引
		EdgeIndex = [1, 				1; 
					 1, 				length(YGrid); 
					 length(XGrid), 	1; 
					 length(XGrid), 	length(YGrid)];

		CRLB = zeros(size(EdgeIndex, 1), 1);
		for i = 1:size(EdgeIndex, 1)
			CRLB(i) = Calc_SqrtCRLB_A(SwarmLoc, [XGrid(EdgeIndex(i, 1)), YGrid(EdgeIndex(i, 2)), Z], TotalError);
		end
		CRLB_Max = max(abs(CRLB));
	end
end