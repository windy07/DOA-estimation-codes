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

#%%
#%%
#Define training parameters
lr_SL_a = 1e-3
lr_SL_p = 1e-4
lr_UL = 1e-4

epochs_SL_a = 20
epochs_SL_p = 40
epochs_UL = 40

batch_size = 100

split_ratio = 0.7
sig_type = 'non_coherent'

window_size_SL = 200
window_size_UL = {
    1:8500,
    # 5:200,
    5:8500, #It can be shown empirically that a larger window provides better results
}

str_nn = 'diffMUSIC'
plot_str_nn = 'diffMUSIC'

str_nn_peaks = 'diffMUSIC_supervised_peaks'
plot_str_nn_peaks = 'diffMUSIC_supervised_peaks'

str_nn_UL = 'diffMUSIC_unsupervised_cv'
plot_str_nn_UL = 'diffMUSIC_unsupervised_cv'

model_params = {
    'window_size':window_size_SL,
}

#%%
#Get fn vals
exp_dict = {}
fn_base = 'samples_N_16_M_5_T_100_snr_10_dB_uniform_ant_imperf_0.50_gain_imperf_0.36'

#%%
#Load datamanager                              
data_manager = DataManager(split_ratio=split_ratio,
                            batch_size=batch_size,
                            fp_dir=f'{diff_dir}/paper_experiments/data_generation/data/{sig_type}',
                            fn=fn_base,
                            seed=0)

data_manager.load_data()

#Define model
training_params_SL_a = {
    'lr':lr_SL_a,
    'epochs':epochs_SL_a,
    'batch_size':batch_size,
    'model_params':model_params,
    'str_nn':str_nn,
    'plot_str_nn':plot_str_nn,
    'log_int':100,
    'exp_name':os.path.basename(__file__)[:-3],
    'proj_name':'diff_MUSIC',
    'save_dir':save_dir
}

training_params_SL_p = copy.deepcopy(training_params_SL_a)
training_params_SL_p['str_nn'] = str_nn_peaks
training_params_SL_p['plot_str_nn'] = plot_str_nn_peaks
training_params_SL_p['lr'] = lr_SL_p
training_params_SL_p['epochs'] = epochs_SL_p

training_params_UL = copy.deepcopy(training_params_SL_a)
training_params_UL['str_nn'] = str_nn_UL
training_params_UL['plot_str_nn'] = plot_str_nn_UL
training_params_UL['model_params'] = {
    'window_size':window_size_UL[5],
    'window_size_inference':window_size_SL,
}
training_params_UL['lr'] = lr_UL
training_params_UL['epochs'] = epochs_UL


#Train model
model = learning_methods.Training(training_params=training_params_SL_a,
                                    datamanager=data_manager)
model.train_supervised()
model.combined_params_plot()
model.save(save_dir=training_dir+'/.pt_dir',opt_name=f'SL_a/M_5')

del model

model_peaks = learning_methods.Training(training_params=training_params_SL_p,
                                    datamanager=data_manager)
model_peaks.train_supervised_peaks()
model_peaks.combined_params_plot()
model_peaks.save(save_dir=training_dir+'/.pt_dir',opt_name=f'SL_p/M_5')

del model_peaks

model_UL = learning_methods.Training(training_params=training_params_UL,
                                    datamanager=data_manager)
model_UL.train_unsupervised_cv()
model_UL.combined_params_plot()
model_UL.save(save_dir=training_dir+'/.pt_dir',opt_name=f'UL/M_5')

del model_UL

#%%