%% ------------------------------------函数说明-------------------------------------
%% 功能：基于粒子的适应度值更新外部档案，种群数量为2，优化目标为有向天线覆盖率和关键子区CRLB
% --------输入--------
% ExternalArchives：外部档案，细胞数组
% SwarmN：种群结构体
% ExternalArchivesSizeLimit：外部档案包含的最大粒子数量
% --------输出--------
% UpdatedExtArchives：更新后的外部档案
%% 函数主体
function UpdatedExtArchives = UpdateExternalArchives(ExternalArchives, SwarmN, ExternalArchivesSizeLimit)
	UpdatedExtArchives = ExternalArchives;
	ExtArcSize = numel(UpdatedExtArchives);% 外部档案大小
	N = size(SwarmN.IndividualOpt, 1);% 粒子数量
    for i = 1:N 		% 遍历粒子
        if ExtArcSize == 0 		% 当外部档案为空时，向其中加入首个粒子
			UpdatedExtArchives(1).Particle = SwarmN.IndividualOpt(1, :, :);
			UpdatedExtArchives(1).CRLB_HistIndividualOptFitness = SwarmN.CRLB_HistIndividualOptFitness(1);
			UpdatedExtArchives(1).CR_HistIndividualOptFitness = SwarmN.CR_HistIndividualOptFitness(1);
			ExtArcSize = ExtArcSize + 1;
			continue;
		else 		% 外部档案非空
			AddFlag = 1;% 决定是否将当前粒子加入外部档案，1：加入，0：不加入
			DeleteFlag = 0;% 决定外部档案的粒子是否删除，1：删除，0：不删除
			DeleteNum = [];% 记录需要删除的外部档案粒子的序号
			for j = 1:ExtArcSize 		% 遍历外部档案
				if (SwarmN.CRLB_HistIndividualOptFitness(i) >= UpdatedExtArchives(j).CRLB_HistIndividualOptFitness && ... % 两个适应度都更差
					SwarmN.CR_HistIndividualOptFitness(i) >= UpdatedExtArchives(j).CR_HistIndividualOptFitness)
					AddFlag = 0;
					break;
				elseif (SwarmN.CRLB_HistIndividualOptFitness(i) >= UpdatedExtArchives(j).CRLB_HistIndividualOptFitness && ... % 其中一个适应度更差
						SwarmN.CR_HistIndividualOptFitness(i) < UpdatedExtArchives(j).CR_HistIndividualOptFitness) || ... 
						(SwarmN.CRLB_HistIndividualOptFitness(i) < UpdatedExtArchives(j).CRLB_HistIndividualOptFitness && ... 
						SwarmN.CR_HistIndividualOptFitness(i) >= UpdatedExtArchives(j).CR_HistIndividualOptFitness)
					continue;
				elseif (SwarmN.CRLB_HistIndividualOptFitness(i) < UpdatedExtArchives(j).CRLB_HistIndividualOptFitness && ... % 两个适应度都更好，需要将外部档案中该粒子删除
						SwarmN.CR_HistIndividualOptFitness(i) < UpdatedExtArchives(j).CR_HistIndividualOptFitness)
					DeleteNum = [DeleteNum, j];
					DeleteFlag = 1;
					continue;
				end
			end
        end

        if DeleteFlag == 1
        	LogicIndices  = true(size(UpdatedExtArchives));% 创建逻辑向量，用于删除外部档案中的粒子
        	LogicIndices(DeleteNum) = false;% 获取被删除位置
        	UpdatedExtArchives = UpdatedExtArchives(LogicIndices);% 删除粒子
        	ExtArcSize = ExtArcSize - length(DeleteNum);
        end

		if AddFlag == 0
			continue;
		else 		% 添加粒子
			if ExtArcSize < ExternalArchivesSizeLimit  		% 档案未满，直接添加粒子
				UpdatedExtArchives(ExtArcSize+1).Particle = SwarmN.IndividualOpt(i, :, :);
				UpdatedExtArchives(ExtArcSize+1).CRLB_HistIndividualOptFitness = SwarmN.CRLB_HistIndividualOptFitness(i);
				UpdatedExtArchives(ExtArcSize+1).CR_HistIndividualOptFitness = SwarmN.CR_HistIndividualOptFitness(i);
				ExtArcSize = ExtArcSize + 1;
			else 		% 外部档案已满，进行粒子的删除与增加，需要计算稀疏程度
				% 对外部档案进行排序
				DataToBeSorted = arrayfun(@(x) x.CRLB_HistIndividualOptFitness, UpdatedExtArchives);% 提取排序数据
        		[~, SortedIdx] = sort(DataToBeSorted);% 获取排序后的索引
        		UpdatedExtArchives = UpdatedExtArchives(SortedIdx);% 外部档案排序

				% 分布在最密集处的粒子将被替换
				UpdatedExtArchives(1).Distance = inf;% 由于只涉及到替换中间的粒子，因此将两端粒子的Distance置为inf便于计算
				UpdatedExtArchives(ExtArcSize).Distance = inf;
				CRLB_Distance = abs(UpdatedExtArchives(1).CRLB_HistIndividualOptFitness - UpdatedExtArchives(ExtArcSize).CRLB_HistIndividualOptFitness);% CRLB适应度值跨度
				CR_Distance = abs(UpdatedExtArchives(1).CR_HistIndividualOptFitness - UpdatedExtArchives(ExtArcSize).CR_HistIndividualOptFitness);% CR适应度值跨度
				for j = 2:ExtArcSize-1  		% 计算稀疏程度
					UpdatedExtArchives(j).Distance = abs(UpdatedExtArchives(j-1).CRLB_HistIndividualOptFitness - UpdatedExtArchives(j+1).CRLB_HistIndividualOptFitness) / CRLB_Distance + ... 
														abs(UpdatedExtArchives(j-1).CR_HistIndividualOptFitness - UpdatedExtArchives(j+1).CR_HistIndividualOptFitness) / CR_Distance;
				end
				[~, idx] = min(arrayfun(@(x) x.Distance, UpdatedExtArchives));% 获取需要替换的粒子的索引
				UpdatedExtArchives(idx).Particle = SwarmN.IndividualOpt(i, :, :);% 替换
				UpdatedExtArchives(idx).CRLB_HistIndividualOptFitness = SwarmN.CRLB_HistIndividualOptFitness(i);
				UpdatedExtArchives(idx).CR_HistIndividualOptFitness = SwarmN.CR_HistIndividualOptFitness(i);
			end
		end
    end

    % 外部档案排序
    DataToBeSorted = arrayfun(@(x) x.CRLB_HistIndividualOptFitness, UpdatedExtArchives);% 提取排序数据
	[~, SortedIdx] = sort(DataToBeSorted);% 获取排序后的索引
	UpdatedExtArchives = UpdatedExtArchives(SortedIdx);% 外部档案排序

    % 计算稀疏程度
	if ExtArcSize == 1  		% 处理特殊情况
		UpdatedExtArchives(1).Distance = 1;
	elseif ExtArcSize == 2  		% 处理特殊情况
		UpdatedExtArchives(1).Distance = 1;
		UpdatedExtArchives(2).Distance = 1;
	else
		UpdatedExtArchives(1).Distance = inf;
		UpdatedExtArchives(ExtArcSize).Distance = inf;
		CRLB_Distance = abs(UpdatedExtArchives(1).CRLB_HistIndividualOptFitness - UpdatedExtArchives(ExtArcSize).CRLB_HistIndividualOptFitness);% CRLB适应度值跨度
		CR_Distance = abs(UpdatedExtArchives(1).CR_HistIndividualOptFitness - UpdatedExtArchives(ExtArcSize).CR_HistIndividualOptFitness);% CR适应度值跨度
		for j = 2:ExtArcSize-1  		% 计算稀疏程度
			UpdatedExtArchives(j).Distance = abs(UpdatedExtArchives(j-1).CRLB_HistIndividualOptFitness - UpdatedExtArchives(j+1).CRLB_HistIndividualOptFitness) / CRLB_Distance + ... 
												abs(UpdatedExtArchives(j-1).CR_HistIndividualOptFitness - UpdatedExtArchives(j+1).CR_HistIndividualOptFitness) / CR_Distance;
		end
	end
end