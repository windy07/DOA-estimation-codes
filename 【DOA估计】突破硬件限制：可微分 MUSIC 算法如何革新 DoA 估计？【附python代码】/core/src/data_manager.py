#Load sources
import os
import sys

src_dir = os.path.dirname(os.path.realpath(__file__))
core_dir = os.path.dirname(src_dir)
diff_dir = os.path.dirname(core_dir).replace("\\", "/")

sys.path.append(diff_dir)

from core.src.system_model import SystemModel

import numpy as np
import torch
from torch.utils.data import DataLoader, TensorDataset

class DataManager():
    def __init__(self,
                 split_ratio:float,
                 batch_size:int,
                 fp_dir:str='C:/Users/bchateli/PhD/PhD_code_folder/diff_MUSIC/experiments/data_generation/data',
                 fn:str=None,
                 seed:int=0
                 ):
        #Dataset parameters
        self.split_ratio = split_ratio
        self.batch_size = batch_size
        self.fp_dir = fp_dir
        self.fn = fn

        self.seed = seed

    def load_data(self):
        #Set seed
        np.random.seed(self.seed)
        torch.manual_seed(self.seed)
        torch.cuda.manual_seed(self.seed)

        #Load data
        data = np.load(f'{self.fp_dir}/{self.fn}.npz',allow_pickle=True)

        X = data['X']
        # S = data['S']
        DoA = data['true_DoA']
        
        self.system_model = SystemModel(data['params'].item(),data['physical_array'],data['nominal_array'],data['array_gains_nominal'],data['array_gains_physical'])

        #Shuffle
        perm = np.random.permutation(X.shape[0])
        X = X[perm,...]
        # S = S[perm,...]
        DoA = DoA[perm,:]

        #Split
        nb_train = int(self.split_ratio*X.shape[0])
        
        X_train = X[:nb_train,...]
        X_test = X[nb_train:,...]
        # S_train = S[:nb_train,...]
        # S_test = S[nb_train:,...]
        DoA_train = DoA[:nb_train,:]
        DoA_test = DoA[nb_train:,:]

        #Define data loaders
        self.train_loader = DataLoader(
            TensorDataset(torch.tensor(X_train),torch.tensor(DoA_train)),
            batch_size=self.batch_size,
            shuffle=True
        )

        self.test_loader = DataLoader(
            TensorDataset(torch.tensor(X_test),torch.tensor(DoA_test)),
            batch_size=300,
            shuffle=False
        )

