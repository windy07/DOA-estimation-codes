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
from core.utils.colors import generate_cmap

import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from mpl_toolkits.axes_grid1.inset_locator import inset_axes

plt.rcParams.update({
    'text.usetex': True,
    "font.family": "sans-serif",
    "font.sans-serif": "Computer Modern Roman",
})

from tqdm import tqdm
import pickle
import numpy as np

save_dir = diff_dir+'/paper_experiments/.save_dir/'


#%%
#Load data
pt_dir_loc = diff_dir+'/paper_experiments/post_training_viz/.post_training/diffMUSIC_with_SNR/'
# pt_dir_loc = diff_dir+'/paper_experiments/post_training_viz/.post_training/seed_42/diffMUSIC_with_SNR/'

#List all subdirs
subdirs_SL_a = [f.path+'/' for f in os.scandir(pt_dir_loc+'/SL_a/') if f.is_dir()]
subdirs_SL_p = [f.path+'/' for f in os.scandir(pt_dir_loc+'/SL_p/') if f.is_dir()]
subdirs_UL = [f.path+'/' for f in os.scandir(pt_dir_loc+'/UL/') if f.is_dir()]

#Order by snr order
subdirs_SL_a = sorted(subdirs_SL_a, key=lambda x: int(x.split('_')[-1].replace('/', '')))
subdirs_SL_p = sorted(subdirs_SL_p, key=lambda x: int(x.split('_')[-1].replace('/', '')))
subdirs_UL = sorted(subdirs_UL, key=lambda x: int(x.split('_')[-1].replace('/', '')))

#Get snr values
snr_list = [int(f.split('_')[-1].replace('/', '')) for f in subdirs_SL_a]
# %%
#Loop over data
res_dict = {
    'RMSPE_MUSIC_nominal': {},
    'RMSPE_MUSIC_physical': {},
    'RMSPE_diffMUSIC_physical': {},
    'RMSPE_diffMUSIC_learned_SL_a': {},
    'RMSPE_MUSIC_learned_SL_a': {},
    'RMSPE_diffMUSIC_learned_SL_p': {},
    'RMSPE_MUSIC_learned_SL_p': {},
    'RMSPE_diffMUSIC_learned_UL': {},
    'RMSPE_MUSIC_learned_UL': {}
}

for i in tqdm(range(len(snr_list))):
    f_SL_a = subdirs_SL_a[i]
    f_SL_p = subdirs_SL_p[i]
    f_UL = subdirs_UL[i]

    #Get saved params
    with open(f_SL_a+'data_manager.pkl', 'rb') as fh:
        data_manager_SL_a = pickle.load(fh)

    with open(f_SL_a+'training_params.pkl','rb') as fh:
        training_params_SL_a = pickle.load(fh)

    with open(f_SL_p+'data_manager.pkl', 'rb') as fh:
        data_manager_SL_p = pickle.load(fh)
    
    with open(f_SL_p+'training_params.pkl','rb') as fh:
        training_params_SL_p = pickle.load(fh)

    with open(f_UL+'data_manager.pkl', 'rb') as fh:
        data_manager_UL = pickle.load(fh)
    
    with open(f_UL+'training_params.pkl','rb') as fh:
        training_params_UL = pickle.load(fh)

    #Load nn
    nn_obj_SL_a = learning_methods.Training(training_params_SL_a, data_manager_SL_a, f_SL_a)
    nn_obj_SL_p = learning_methods.Training(training_params_SL_p, data_manager_SL_p, f_SL_p)
    nn_obj_UL = learning_methods.Training(training_params_UL, data_manager_UL, f_UL)

    #Post proc
    gt_doa, est_doa_diffMUSIC_learned_SL_a, est_doa_MUSIC_nominal, est_doa_MUSIC_physical, est_doa_MUSIC_learned_SL_a, est_doa_diffMUSIC_physical = nn_obj_SL_a.get_doas_post_training_viz()

    _, est_doa_diffMUSIC_learned_SL_p, _, _, est_doa_MUSIC_learned_SL_p, _ = nn_obj_SL_p.get_doas_post_training_viz()

    _, est_doa_diffMUSIC_learned_UL, _, _, est_doa_MUSIC_learned_UL, _ = nn_obj_UL.get_doas_post_training_viz()

    #Compute RMSPE: baselines
    RMSPE_MUSIC_nominal = (1/gt_doa.shape[0])*nn_obj_SL_a.loss_fn_inference(est_doa_MUSIC_nominal,gt_doa)
    RMSPE_MUSIC_physical = (1/gt_doa.shape[0])*nn_obj_SL_a.loss_fn_inference(est_doa_MUSIC_physical,gt_doa)

    RMSPE_diffMUSIC_physical = (1/gt_doa.shape[0])*nn_obj_SL_a.loss_fn_inference(est_doa_diffMUSIC_physical,gt_doa)

    #Compute RMSPE: learned
    RMSPE_diffMUSIC_learned_SL_a = (1/gt_doa.shape[0])*nn_obj_SL_a.loss_fn_inference(est_doa_diffMUSIC_learned_SL_a,gt_doa)
    RMSPE_MUSIC_learned_SL_a = (1/gt_doa.shape[0])*nn_obj_SL_a.loss_fn_inference(est_doa_MUSIC_learned_SL_a,gt_doa)

    RMSPE_diffMUSIC_learned_SL_p = (1/gt_doa.shape[0])*nn_obj_SL_p.loss_fn_inference(est_doa_diffMUSIC_learned_SL_p,gt_doa)
    RMSPE_MUSIC_learned_SL_p = (1/gt_doa.shape[0])*nn_obj_SL_p.loss_fn_inference(est_doa_MUSIC_learned_SL_p,gt_doa)

    RMSPE_diffMUSIC_learned_UL = (1/gt_doa.shape[0])*nn_obj_UL.loss_fn_inference(est_doa_diffMUSIC_learned_UL,gt_doa)
    RMSPE_MUSIC_learned_UL = (1/gt_doa.shape[0])*nn_obj_UL.loss_fn_inference(est_doa_MUSIC_learned_UL,gt_doa)

    #Save to res dict
    res_dict['RMSPE_MUSIC_nominal'][i] = RMSPE_MUSIC_nominal.detach().cpu().numpy()*180/np.pi
    res_dict['RMSPE_MUSIC_physical'][i] = RMSPE_MUSIC_physical.detach().cpu().numpy()*180/np.pi
    res_dict['RMSPE_diffMUSIC_physical'][i] = RMSPE_diffMUSIC_physical.detach().cpu().numpy()*180/np.pi
    res_dict['RMSPE_diffMUSIC_learned_SL_a'][i] = RMSPE_diffMUSIC_learned_SL_a.detach().cpu().numpy()*180/np.pi
    res_dict['RMSPE_MUSIC_learned_SL_a'][i] = RMSPE_MUSIC_learned_SL_a.detach().cpu().numpy()*180/np.pi
    res_dict['RMSPE_diffMUSIC_learned_SL_p'][i] = RMSPE_diffMUSIC_learned_SL_p.detach().cpu().numpy()*180/np.pi
    res_dict['RMSPE_MUSIC_learned_SL_p'][i] = RMSPE_MUSIC_learned_SL_p.detach().cpu().numpy()*180/np.pi
    res_dict['RMSPE_diffMUSIC_learned_UL'][i] = RMSPE_diffMUSIC_learned_UL.detach().cpu().numpy()*180/np.pi
    res_dict['RMSPE_MUSIC_learned_UL'][i] = RMSPE_MUSIC_learned_UL.detach().cpu().numpy()*180/np.pi


#%%
#Generate colors
# nb_plots = len(res_dict)
nb_plots = 5
cmap_sampled = generate_cmap(nb_plots)

# %%
#Plot
kept_figs = {
    'RMSPE_MUSIC_nominal': {
        'label':r'$\texttt{M}$ nominal',
        'linestyle':'--',
        'marker':'v'
        },
    # 'RMSPE_MUSIC_physical': {
    #     'label':r'$\texttt{M}$ physical',
    #     'linestyle':'--',
    #     'marker':'v'
    #     },
    'RMSPE_diffMUSIC_physical': {
        'label':r'$\texttt{dM}$ physical',
        'linestyle':'--',
        'marker':'v'
        },
    'RMSPE_diffMUSIC_learned_SL_a': {
        'label':r'$\texttt{dM}$ $\mathcal{L}_{\mathrm{SL},\theta}$',
        'linestyle':'-',
        'marker':'x'
        },
    'RMSPE_diffMUSIC_learned_SL_p': {
        'label':r'$\texttt{dM}$ $\mathcal{L}_{\mathrm{SL},P}$',
        'linestyle':'-',
        'marker':'x'
        },
    'RMSPE_diffMUSIC_learned_UL': {
        'label':r'$\texttt{dM}$ $\mathcal{L}_{\mathrm{UL}}$',
        'linestyle':'-',
        'marker':'x'
        }
}

t_size = 12 
m_size = 7

#Create figure
fig, ax = plt.subplots()

cnt = 0
for key in res_dict.keys():
    if key in kept_figs:
        ax.plot(snr_list, [res_dict[key][j] for j in range(len(snr_list))], color=cmap_sampled[cnt], label=kept_figs[key]['label'], linestyle=kept_figs[key]['linestyle'], marker=kept_figs[key]['marker'],markersize=m_size)

        cnt+=1

ax.set_xlabel(r'SNR (dB)',fontsize = t_size)
ax.set_ylabel(r'RMSPE ($^\circ$)',fontsize = t_size)
ax.grid()
ax.legend(fontsize=t_size)

fig.savefig(save_dir+'RMSPE_vs_SNR.pdf',dpi=800,bbox_inches='tight',transparent=True)

#%%