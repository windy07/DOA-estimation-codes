%% ------------------------------------函数说明-------------------------------------
%% 功能：基于粒子的适应度值更新外部档案，种群数量为2，优化目标为有向天线覆盖率和关键子区CRLB
% --------输入：--------
% GlobalArchive: 全局档案结构体，包含多个配对策略下的外部档案
% --------输出：--------
% MasterArchive： 从全局档案中筛选出的互相不具有支配关系粒子的主控档案
%% 函数主体
function MasterArchive = CreateMasterArchive(GlobalArchive)
	MasterArchive = GlobalArchive(1).ExternalArchive;
	MasterArch_Size = numel(GlobalArchive(1).ExternalArchive);% 主控档案大小

	for i = 1:MasterArch_Size		% 记录配对策略的序号
		MasterArchive(i).PSNumber = 1;
	end

	PairStrategyNum = numel(GlobalArchive);
	for i = 2:PairStrategyNum		% 遍历所有配对策略下的全局档案
		for j = 1:numel(GlobalArchive(i).ExternalArchive)		% 遍历当前配对策略下全局档案的粒子
			AddFlag = 1;% 决定是否将当前粒子加入主控档案，1：加入，0：不加入
			DeleteFlag = 0;% 决定主控档案的粒子是否删除，1：删除，0：不删除
			DeleteNum = [];% 记录需要删除的主控档案粒子的序号

			for k = 1:MasterArch_Size		% 遍历主控档案
				if (GlobalArchive(i).ExternalArchive(j).CRLB_HistIndividualOptFitness >= MasterArchive(k).CRLB_HistIndividualOptFitness && ... % 两个适应度都更差
					GlobalArchive(i).ExternalArchive(j).CR_HistIndividualOptFitness >= MasterArchive(k).CR_HistIndividualOptFitness)
					AddFlag = 0;
					break;
				elseif (GlobalArchive(i).ExternalArchive(j).CRLB_HistIndividualOptFitness >= MasterArchive(k).CRLB_HistIndividualOptFitness && ... % 其中一个适应度更差
						GlobalArchive(i).ExternalArchive(j).CR_HistIndividualOptFitness < MasterArchive(k).CR_HistIndividualOptFitness) || ... 
					   (GlobalArchive(i).ExternalArchive(j).CRLB_HistIndividualOptFitness < MasterArchive(k).CRLB_HistIndividualOptFitness && ...
						GlobalArchive(i).ExternalArchive(j).CR_HistIndividualOptFitness >= MasterArchive(k).CR_HistIndividualOptFitness)
					continue;
				elseif (GlobalArchive(i).ExternalArchive(j).CRLB_HistIndividualOptFitness < MasterArchive(k).CRLB_HistIndividualOptFitness && ... % 两个适应度都更好，需要将主控档案中该粒子删除
						GlobalArchive(i).ExternalArchive(j).CR_HistIndividualOptFitness < MasterArchive(k).CR_HistIndividualOptFitness)
					DeleteNum = [DeleteNum, k];
					DeleteFlag = 1;
					continue;
				end
			end

			if DeleteFlag == 1
				LogicIndices = true(size(MasterArchive));% 创建逻辑向量，用于删除主控档案中的粒子
				LogicIndices(DeleteNum) = false;% 获取被删除位置
				MasterArchive = MasterArchive(LogicIndices);% 删除粒子
				MasterArch_Size = MasterArch_Size - length(DeleteNum);
			end

			if AddFlag == 0
				continue;
			else 		% 直接添加粒子
				MasterArchive(MasterArch_Size + 1).Particle = GlobalArchive(i).ExternalArchive(j).Particle;
				MasterArchive(MasterArch_Size + 1).CRLB_HistIndividualOptFitness = GlobalArchive(i).ExternalArchive(j).CRLB_HistIndividualOptFitness;
				MasterArchive(MasterArch_Size + 1).CR_HistIndividualOptFitness = GlobalArchive(i).ExternalArchive(j).CR_HistIndividualOptFitness;
				MasterArchive(MasterArch_Size + 1).PSNumber = i;
				MasterArch_Size = MasterArch_Size + 1;
			end
		end
	end

    % 主控档案排序
    DataToBeSorted = arrayfun(@(x) x.CRLB_HistIndividualOptFitness, MasterArchive);% 根据此数据进行排序
	[~, SortedIdx] = sort(DataToBeSorted);% 获取排序后的索引
	MasterArchive = MasterArchive(SortedIdx);% 外部档案排序

	MasterArchive = rmfield(MasterArchive, 'Distance');
end