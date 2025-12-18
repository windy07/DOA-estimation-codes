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
from mpl_toolkits.axes_grid1.inset_locator import inset_axes, mark_inset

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
pt_dir_loc = diff_dir+'/paper_experiments/post_training_viz/.post_training/diffMUSIC_spectrums/'

#List all subdirs
subdirs_SL_a = [f.path+'/' for f in os.scandir(pt_dir_loc+'/SL_a/') if f.is_dir()]
subdirs_SL_p = [f.path+'/' for f in os.scandir(pt_dir_loc+'/SL_p/') if f.is_dir()]
subdirs_UL = [f.path+'/' for f in os.scandir(pt_dir_loc+'/UL/') if f.is_dir()]

#Order by M order
subdirs_SL_a = sorted(subdirs_SL_a, key=lambda x: int(x.split('_')[-1].replace('/', '')))
subdirs_SL_p = sorted(subdirs_SL_p, key=lambda x: int(x.split('_')[-1].replace('/', '')))
subdirs_UL = sorted(subdirs_UL, key=lambda x: int(x.split('_')[-1].replace('/', '')))

#Get M values
M_list = [int(f.split('_')[-1].replace('/', '')) for f in subdirs_SL_a]

#%%
#Loop over data
res_dict = {}

#Get models
f_SL_a = subdirs_SL_a[0]
f_SL_p = subdirs_SL_p[0]
f_UL = subdirs_UL[0]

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

#Compute RMPSE: baselines
RMPSE_MUSIC_nominal = (1/gt_doa.shape[0])*nn_obj_SL_a.loss_fn_inference(est_doa_MUSIC_nominal,gt_doa)
RMPSE_MUSIC_physical = (1/gt_doa.shape[0])*nn_obj_SL_a.loss_fn_inference(est_doa_MUSIC_physical,gt_doa)

RMPSE_diffMUSIC_physical = (1/gt_doa.shape[0])*nn_obj_SL_a.loss_fn_inference(est_doa_diffMUSIC_physical,gt_doa)

#Compute RMPSE: learned
RMPSE_diffMUSIC_learned_SL_a = (1/gt_doa.shape[0])*nn_obj_SL_a.loss_fn_inference(est_doa_diffMUSIC_learned_SL_a,gt_doa)
RMPSE_MUSIC_learned_SL_a = (1/gt_doa.shape[0])*nn_obj_SL_a.loss_fn_inference(est_doa_MUSIC_learned_SL_a,gt_doa)

RMPSE_diffMUSIC_learned_SL_p = (1/gt_doa.shape[0])*nn_obj_SL_p.loss_fn_inference(est_doa_diffMUSIC_learned_SL_p,gt_doa)
RMPSE_MUSIC_learned_SL_p = (1/gt_doa.shape[0])*nn_obj_SL_p.loss_fn_inference(est_doa_MUSIC_learned_SL_p,gt_doa)

RMPSE_diffMUSIC_learned_UL = (1/gt_doa.shape[0])*nn_obj_UL.loss_fn_inference(est_doa_diffMUSIC_learned_UL,gt_doa)
RMPSE_MUSIC_learned_UL = (1/gt_doa.shape[0])*nn_obj_UL.loss_fn_inference(est_doa_MUSIC_learned_UL,gt_doa)

#Save to res dict
res_dict = {
    'RMPSE_MUSIC_nominal':RMPSE_MUSIC_nominal.detach().cpu().numpy()*180/np.pi,
    'RMPSE_MUSIC_physical':RMPSE_MUSIC_physical.detach().cpu().numpy()*180/np.pi,
    'RMPSE_diffMUSIC_physical':RMPSE_diffMUSIC_physical.detach().cpu().numpy()*180/np.pi,
    'RMPSE_diffMUSIC_learned_SL_a':RMPSE_diffMUSIC_learned_SL_a.detach().cpu().numpy()*180/np.pi,
    'RMPSE_MUSIC_learned_SL_a':RMPSE_MUSIC_learned_SL_a.detach().cpu().numpy()*180/np.pi,
    'RMPSE_diffMUSIC_learned_SL_p':RMPSE_diffMUSIC_learned_SL_p.detach().cpu().numpy()*180/np.pi,
    'RMPSE_MUSIC_learned_SL_p':RMPSE_MUSIC_learned_SL_p.detach().cpu().numpy()*180/np.pi,
    'RMPSE_diffMUSIC_learned_UL':RMPSE_diffMUSIC_learned_UL.detach().cpu().numpy()*180/np.pi,
    'RMPSE_MUSIC_learned_UL':RMPSE_MUSIC_learned_UL.detach().cpu().numpy()*180/np.pi,
}
#%%
#Plot spectrums
#For M=5
id = 30

text_size = 12

angles, true_DoA, spectrum_nominal, spectrum_physical, spectrum_learned_SL_a = nn_obj_SL_a.get_spectrum(id)
_, _, _, _, spectrum_learned_SL_p = nn_obj_SL_p.get_spectrum(id)
_, _, _, _, spectrum_learned_UL = nn_obj_UL.get_spectrum(id)

rmpse_nominal, rmpse_physical, rmpse_learned_SL_a = nn_obj_SL_a.get_rmpse(id)
_, _, rmpse_learned_SL_p = nn_obj_SL_p.get_rmpse(id)
_, _, rmpse_learned_UL = nn_obj_UL.get_rmpse(id)

#Generate colors
nb_plots = 5
cmap_sampled = generate_cmap(nb_plots)

green_DoA = [0.17254902, 0.62745098, 0.17254902, 1.        ]

fig, ax = plt.subplots()
axins = inset_axes(ax,width='50%', height='50%', loc='upper right')

#Add true DoAs
for i in range(true_DoA.shape[0]):
    ax.scatter(true_DoA[i],0,marker='x',color=green_DoA,label='True DoA' if i==0 else None)
    axins.scatter(true_DoA[i],0,marker='x',color=green_DoA,label='True DoA' if i==0 else None)
    # ax.vlines(true_DoA[i],0,np.max([np.max(spectrum_physical),np.max(spectrum_nominal),np.max(spectrum_learned_SL_p),np.max(spectrum_learned_SL_p)]),linestyles='dashed',colors=cmap_sampled[0],label='True DoA' if i==0 else None)
    axins.vlines(true_DoA[i],0,np.max([np.max(spectrum_physical),np.max(spectrum_nominal),np.max(spectrum_learned_SL_p),np.max(spectrum_learned_SL_p)]),linestyles='dashed',colors=green_DoA,label='True DoA' if i==0 else None)

ax.plot(angles, spectrum_physical, label='Physical', color=cmap_sampled[1],ls='--',lw=3)
# ax.plot(angles, spectrum_nominal, label=f'Nominal, RMPSE: {rmpse_nominal:.2f}°', color=cmap_sampled[1])
# ax.plot(angles, spectrum_learned_SL_a, label=r'$\mathcal{L}_{\mathrm{SL},\theta}$,'+f' RMPSE: {rmpse_learned_SL_a:.2f}°', color=cmap_sampled[2])
# ax.plot(angles, spectrum_learned_SL_p, label=r'$\mathcal{L}_{\mathrm{SL},P}$,'+f' RMPSE: {rmpse_learned_SL_p:.2f}°', color=cmap_sampled[3])
# ax.plot(angles, spectrum_learned_UL, label=r'$\mathcal{L}_{\mathrm{UL}}$,'f' RMPSE: {rmpse_learned_UL:.2f}°', color=cmap_sampled[4])
ax.plot(angles, spectrum_nominal, label='Nominal', color=cmap_sampled[0])
ax.plot(angles, spectrum_learned_SL_a, label=r'$\mathcal{L}_{\mathrm{SL},\theta}$', color=cmap_sampled[2])
ax.plot(angles, spectrum_learned_SL_p, label=r'$\mathcal{L}_{\mathrm{SL},P}$', color=cmap_sampled[3])
ax.plot(angles, spectrum_learned_UL, label=r'$\mathcal{L}_{\mathrm{UL}}$', color=cmap_sampled[4])

axins.plot(angles, spectrum_physical, label='Physical', color=cmap_sampled[1],ls='--',lw=3)
axins.plot(angles, spectrum_nominal, label='Nominal', color=cmap_sampled[0])
axins.plot(angles, spectrum_learned_SL_a, label=r'$\mathcal{L}_{\mathrm{SL},\theta}$', color=cmap_sampled[2])
axins.plot(angles, spectrum_learned_SL_p, label=r'$\mathcal{L}_{\mathrm{SL},P}$', color=cmap_sampled[3])
axins.plot(angles, spectrum_learned_UL, label=r'$\mathcal{L}_{\mathrm{UL}}$', color=cmap_sampled[4])

axins.set_xticklabels([])
axins.set_yticklabels([])
axins.xaxis.set_ticks_position('none')
axins.yaxis.set_ticks_position('none')

axins.grid()

axins.set_xlim(-68, -60.5)
axins.set_ylim(-0.1,2.9)

mark_inset(ax, axins, loc1=2, loc2=4, fc="none", ec="0.3")

ax.grid()
ax.set_xlabel(r'$\theta (^\circ)$',fontsize=text_size)
ax.set_ylabel(r'MUSIC spectrum',fontsize=text_size)

ax.set_xlim(-110,110)
ax.set_xticks(np.arange(-90, 91, 30))

ax.legend(fontsize=text_size,loc='upper left')

fig.savefig(save_dir+f'/spectrum_comparison_10_dB_id_{id}.pdf',dpi=800,bbox_inches='tight')
#%%