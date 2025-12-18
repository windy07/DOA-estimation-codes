%% ------------------------------------函数说明-------------------------------------
%% 功能：读取雷达-KS分配策略
% --------输入--------
% FilePath：文件路径
% --------输出--------
% PairStrategy：雷达-KS分配策略，大小（KS数量）*（雷达数量）*（策略数量），类型为logic
%% 函数主体
function PairStrategy = Load_PairStrategy(FilePath)
	Data = load(FilePath);
	Fields = fieldnames(Data);
	PairStrategy = logical(Data.(Fields{1}));
	PairStrategy = PairStrategy(2:end-1, :, :);
	RefRadar_Pair = true(size(PairStrategy, 1), 1, size(PairStrategy, 3));% 参考雷达配对策略（全1）
	PairStrategy = cat(2, PairStrategy, RefRadar_Pair);% 拼接
end
