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
#Define training parameters
lr_sl_a = 1e-3
lr_sl_p = 1e-4
lr_ul = 1e-4

epochs_sl_a = 20
epochs_sl_p = 40
epochs_ul = 40

batch_size = 100

split_ratio = 0.7
sig_type = 'non_coherent'

window_size = 200
window_size_UL = 8500
window_size_inference = 200

str_nn = 'diffMUSIC'
plot_str_nn = 'diffMUSIC'

str_nn_peaks = 'diffMUSIC_supervised_peaks'
plot_str_nn_peaks = 'diffMUSIC_supervised_peaks'

str_nn_ul = 'diffMUSIC_unsupervised_cv'
plot_str_nn_ul = 'diffMUSIC_unsupervised_cv'

model_params = {
    'window_size':window_size
}

#%%
#Define experiment dictionary
# T_list = [1, 10, 20, 30, 50, 100]
T_list = [10, 20, 30, 50, 100]

exp_dict = {}
fn_base = 'samples_N_16_M_5_T_100_snr_30_dB_uniform_ant_imperf_0.50_gain_imperf_0.36'

for i in range(len(T_list)):
    #Get correct data
    fn = fn_base.replace('T_100', 'T_'+str(T_list[i]))

    exp_dict[i] = {
        'fn':fn,
    }


#%%
#Main loop
for i in tqdm(range(len(T_list))):
    #Load datamanager                              
    data_manager = DataManager(split_ratio=split_ratio,
                                batch_size=batch_size,
                                fp_dir=f'{diff_dir}/paper_experiments/data_generation/data/{sig_type}',
                                fn=exp_dict[i]['fn'],
                                seed=0)

    data_manager.load_data()

    #Define model
    training_params_SL_a = {
        'lr':lr_sl_a,
        'epochs':epochs_sl_a,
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
    training_params_SL_p['lr'] = lr_sl_p
    training_params_SL_p['epochs'] = epochs_sl_p
    training_params_SL_p['str_nn'] = str_nn_peaks
    training_params_SL_p['plot_str_nn'] = plot_str_nn_peaks

    training_params_UL = copy.deepcopy(training_params_SL_a)
    training_params_UL['lr'] = lr_ul
    training_params_UL['epochs'] = epochs_ul
    training_params_UL['str_nn'] = str_nn_ul
    training_params_UL['plot_str_nn'] = plot_str_nn_ul
    training_params_UL['model_params'] = {
        'window_size':window_size_UL,
        'window_size_inference':window_size_inference,
    }


    model_SL_a = learning_methods.Training(training_params=training_params_SL_a,
                                            datamanager=data_manager)
    model_SL_a.train_supervised()
    model_SL_a.save(save_dir=training_dir+'/.pt_dir',opt_name=f'SL_a/T_{T_list[i]}')

    del model_SL_a

    model_SL_p = learning_methods.Training(training_params=training_params_SL_p,
                                            datamanager=data_manager)
    model_SL_p.train_supervised_peaks()
    model_SL_p.save(save_dir=training_dir+'/.pt_dir',opt_name=f'SL_p/T_{T_list[i]}')

    del model_SL_p

    model_UL = learning_methods.Training(training_params=training_params_UL,
                                            datamanager=data_manager)
    model_UL.train_unsupervised_cv()
    model_UL.save(save_dir=training_dir+'/.pt_dir',opt_name=f'UL/T_{T_list[i]}')

    del model_UL
#%%