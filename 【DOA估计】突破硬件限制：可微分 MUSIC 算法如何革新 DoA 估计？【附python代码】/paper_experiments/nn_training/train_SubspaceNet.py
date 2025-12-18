#%%
#Load modules
import os
import sys

training_dir = os.path.dirname(os.path.realpath(__file__))
exp_dir = os.path.dirname(training_dir)
diff_dir = os.path.dirname(exp_dir).replace("\\", "/")

sys.path.append(diff_dir)

from core.src.data_manager import DataManager
from core.src import learning_methods

save_dir = f'{diff_dir}/paper_experiments/.save_dir/'

from tqdm import tqdm
import copy

# %load_ext autoreload
# %autoreload 2
#%%
#Define training parameters
# lr = 1e-3
lr = 1e-4

epochs = 30
# epochs = 150

batch_size = 500

str_nn = 'SubspaceNet'
plot_str_nn = 'SubspaceNet'

model_params = {
    'tau':8
}

#%%
# Load data

# sig_type = 'coherent'
sig_type = 'non_coherent'

fn = 'samples_N_16_M_5_T_100_snr_30_dB_uniform_ant_imperf_0.50_gain_imperf_0.36'

split_ratio = 0.7

data_manager = DataManager(split_ratio=split_ratio,
                            batch_size=batch_size,
                            fp_dir=f'{diff_dir}/paper_experiments/data_generation/data/{sig_type}',
                            fn=fn,
                            seed=0)

data_manager.load_data()

#%%
#Define model
training_params = {
    'lr':lr,
    'epochs':epochs,
    'batch_size':batch_size,
    'model_params':model_params,
    'str_nn':str_nn,
    'plot_str_nn':plot_str_nn,
    'log_int':100,
    'exp_name':os.path.basename(__file__)[:-3],
    'proj_name':'diff_MUSIC',
    'save_dir':save_dir
}

model = learning_methods.Training(training_params=training_params,
                                  datamanager=data_manager)

#%%
#Train
model.train_supervised()

#%%
model.post_proc_SubspaceNet()

# %%
