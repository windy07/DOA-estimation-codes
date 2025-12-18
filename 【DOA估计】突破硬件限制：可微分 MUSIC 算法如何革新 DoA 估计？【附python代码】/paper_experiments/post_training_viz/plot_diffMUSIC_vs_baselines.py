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
#%%
#Load data
pt_dir_loc = diff_dir+'/paper_experiments/post_training_viz/.post_training/diffMUSIC_vs_baselines/'

#List all subdirs
subdirs_SL_a = [f.path+'/' for f in os.scandir(pt_dir_loc+'/SL_a/') if f.is_dir()]
subdirs_SL_p = [f.path+'/' for f in os.scandir(pt_dir_loc+'/SL_p/') if f.is_dir()]
subdirs_UL = [f.path+'/' for f in os.scandir(pt_dir_loc+'/UL/') if f.is_dir()]
subdirs_subspacenet = [f.path+'/' for f in os.scandir(pt_dir_loc+'/SubspaceNet/') if f.is_dir()]

#Order by M order
subdirs_SL_a = sorted(subdirs_SL_a, key=lambda x: int(x.split('_')[-1].replace('/', '')))
subdirs_SL_p = sorted(subdirs_SL_p, key=lambda x: int(x.split('_')[-1].replace('/', '')))
subdirs_UL = sorted(subdirs_UL, key=lambda x: int(x.split('_')[-1].replace('/', '')))
subdirs_subspacenet = sorted(subdirs_subspacenet, key=lambda x: int(x.split('_')[-1].replace('/', '')))

#Get M values
M_list = [int(f.split('_')[-1].replace('/', '')) for f in subdirs_SL_a]

#%%
#Loop over data
res_dict = {}

for i in range(len(M_list)):
    #Get models
    f_SL_a = subdirs_SL_a[i]
    f_SL_p = subdirs_SL_p[i]
    f_UL = subdirs_UL[i]
    f_subspacenet = subdirs_subspacenet[i]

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

    with open(f_subspacenet+'data_manager.pkl', 'rb') as fh:
        data_manager_subspacenet = pickle.load(fh)
    
    with open(f_subspacenet+'training_params.pkl','rb') as fh:
        training_params_subspacenet = pickle.load(fh)

    #Load nn
    nn_obj_SL_a = learning_methods.Training(training_params_SL_a, data_manager_SL_a, f_SL_a)
    nn_obj_SL_p = learning_methods.Training(training_params_SL_p, data_manager_SL_p, f_SL_p)
    nn_obj_UL = learning_methods.Training(training_params_UL, data_manager_UL, f_UL)
    nn_obj_subspacenet = learning_methods.Training(training_params_subspacenet, data_manager_subspacenet, f_subspacenet)

    #Post proc
    gt_doa, est_doa_diffMUSIC_learned_SL_a, est_doa_MUSIC_nominal, est_doa_MUSIC_physical, est_doa_MUSIC_learned_SL_a, est_doa_diffMUSIC_physical = nn_obj_SL_a.get_doas_post_training_viz()

    _, est_doa_diffMUSIC_learned_SL_p, _, _, est_doa_MUSIC_learned_SL_p, _ = nn_obj_SL_p.get_doas_post_training_viz()

    _, est_doa_diffMUSIC_learned_UL, _, _, est_doa_MUSIC_learned_UL, _ = nn_obj_UL.get_doas_post_training_viz()

    gt_doa_snet, est_doa_subspacenet_rootMUSIC, est_doa_subspacenet_MUSIC = nn_obj_subspacenet.get_doas_SubspaceNet()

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

    RMPSE_subspacenet_rootMUSIC = (1/gt_doa_snet.shape[0])*nn_obj_subspacenet.loss_fn_inference(est_doa_subspacenet_rootMUSIC,gt_doa_snet)
    RMPSE_subspacenet_MUSIC = (1/gt_doa_snet.shape[0])*nn_obj_subspacenet.loss_fn_inference(est_doa_subspacenet_MUSIC,gt_doa_snet)

    #Save to res dict
    res_dict[i] = {
        'RMPSE_MUSIC_nominal':RMPSE_MUSIC_nominal.detach().cpu().numpy()*180/np.pi,
        'RMPSE_MUSIC_physical':RMPSE_MUSIC_physical.detach().cpu().numpy()*180/np.pi,
        'RMPSE_diffMUSIC_physical':RMPSE_diffMUSIC_physical.detach().cpu().numpy()*180/np.pi,
        'RMPSE_diffMUSIC_learned_SL_a':RMPSE_diffMUSIC_learned_SL_a.detach().cpu().numpy()*180/np.pi,
        'RMPSE_MUSIC_learned_SL_a':RMPSE_MUSIC_learned_SL_a.detach().cpu().numpy()*180/np.pi,
        'RMPSE_diffMUSIC_learned_SL_p':RMPSE_diffMUSIC_learned_SL_p.detach().cpu().numpy()*180/np.pi,
        'RMPSE_MUSIC_learned_SL_p':RMPSE_MUSIC_learned_SL_p.detach().cpu().numpy()*180/np.pi,
        'RMPSE_diffMUSIC_learned_UL':RMPSE_diffMUSIC_learned_UL.detach().cpu().numpy()*180/np.pi,
        'RMPSE_MUSIC_learned_UL':RMPSE_MUSIC_learned_UL.detach().cpu().numpy()*180/np.pi,
        'RMPSE_subspacenet_rootMUSIC':RMPSE_subspacenet_rootMUSIC.detach().cpu().numpy()*180/np.pi,
        'RMPSE_subspacenet_MUSIC':RMPSE_subspacenet_MUSIC.detach().cpu().numpy()*180/np.pi
    }

#%%
#Show results
for i in range(len(M_list)):
    print(f'#### M:{M_list[i]} ####')
    print('#### Baselines ####')
    print(f'RMPSE -> MUSIC_nominal:{res_dict[i]["RMPSE_MUSIC_nominal"]}')
    print(f'RMPSE -> MUSIC_physical: {res_dict[i]["RMPSE_MUSIC_physical"]}')
    print(f'RMPSE -> diffMUSIC_physical: {res_dict[i]["RMPSE_diffMUSIC_physical"]}')
    print('#### Learned ####')
    print(f'RMPSE -> diffMUSIC_learned_SL_a: {res_dict[i]["RMPSE_diffMUSIC_learned_SL_a"]}')
    print(f'RMPSE -> MUSIC_learned_SL_a: {res_dict[i]["RMPSE_MUSIC_learned_SL_a"]}')
    print(f'RMPSE -> diffMUSIC_learned_SL_p: {res_dict[i]["RMPSE_diffMUSIC_learned_SL_p"]}')
    print(f'RMPSE -> MUSIC_learned_SL_p: {res_dict[i]["RMPSE_MUSIC_learned_SL_p"]}')
    print(f'RMPSE -> diffMUSIC_learned_UL: {res_dict[i]["RMPSE_diffMUSIC_learned_UL"]}')
    print(f'RMPSE -> MUSIC_learned_UL: {res_dict[i]["RMPSE_MUSIC_learned_UL"]}')
    print(f'RMPSE -> subspacenet_rootMUSIC: {res_dict[i]["RMPSE_subspacenet_rootMUSIC"]}')
    print(f'RMPSE -> subspacenet_MUSIC: {res_dict[i]["RMPSE_subspacenet_MUSIC"]}')
    print('\n')
#%%
#Plot spectrums
#For M=5
id = 64

text_size = 12

angles, true_DoA, spectrum_nominal, spectrum_physical, spectrum_learned_SL_a = nn_obj_SL_a.get_spectrum(id)
_, _, _, _, spectrum_learned_SL_p = nn_obj_SL_p.get_spectrum(id)
_, _, _, _, spectrum_learned_UL = nn_obj_UL.get_spectrum(id)

#Generate colors
nb_plots = 5
cmap_sampled = generate_cmap(nb_plots)

fig, ax = plt.subplots()

ax.plot(angles, spectrum_physical, label='Physical array', color=cmap_sampled[0],ls='--')
ax.plot(angles, spectrum_nominal, label='Nominal array', color=cmap_sampled[1])
ax.plot(angles, spectrum_learned_SL_a, label=r'Learned array $\mathcal{L}_{\mathrm{SL},\theta}$', color=cmap_sampled[2])
ax.plot(angles, spectrum_learned_SL_p, label=r'Learned array $\mathcal{L}_{\mathrm{SL},P}$', color=cmap_sampled[3])
ax.plot(angles, spectrum_learned_UL, label=r'Learned array $\mathcal{L}_{\mathrm{UL}}$', color=cmap_sampled[4])

#Add true DoAs
for i in range(true_DoA.shape[0]):
    ax.scatter(true_DoA[i],0,marker='x',color=cmap_sampled[4],label='True DoA' if i==0 else None)
    # ax.vlines(true_DoA[i],0,np.max([np.max(spectrum_physical),np.max(spectrum_nominal),np.max(spectrum_learned_SL_p),np.max(spectrum_learned_SL_p)]),linestyles='dashed',colors=cmap_sampled[4],label='True DoA' if i==0 else None)

ax.grid()
ax.set_xlabel(r'$\theta (^\circ)$', fontsize=text_size)
ax.set_ylabel(r'MUSIC spectrum',fontsize=text_size)

ax.legend(fontsize=text_size)

fig.savefig(save_dir+f'/spectrum_comparison_id_{id}.pdf',dpi=800,bbox_inches='tight',transparent=True)

#%%
#Plot learned params
nb_plots = 5
cmap_sampled = generate_cmap(nb_plots)

lambda_freq = (3e8/nn_obj_SL_a.system_model.freq)

nominal_array = nn_obj_SL_a.system_model.array_nominal[:,1]*(2/lambda_freq)
physical_array = nn_obj_SL_a.system_model.array_physical[:,1]*(2/lambda_freq)
learned_array_SL_a = nn_obj_SL_a.net.array_locs[:,1].detach().cpu().numpy()*(2/lambda_freq)
learned_array_SL_p = nn_obj_SL_p.net.array_locs[:,1].detach().cpu().numpy()*(2/lambda_freq)
learned_array_UL = nn_obj_UL.net.array_locs[:,1].detach().cpu().numpy()*(2/lambda_freq)

nominal_gains = nn_obj_SL_a.system_model.array_gains_nominal
phase_nominal_gains = np.angle(nominal_gains)

physical_gains = nn_obj_SL_a.system_model.array_gains_physical
phase_physical_gains = np.angle(physical_gains)

learned_gains_SL_a = nn_obj_SL_a.net.array_gains.detach().cpu().numpy()
phase_learned_gains_SL_a = np.angle(learned_gains_SL_a)

learned_gains_SL_p = nn_obj_SL_p.net.array_gains.detach().cpu().numpy()
phase_learned_gains_SL_p = np.angle(learned_gains_SL_p)

learned_gains_UL = nn_obj_UL.net.array_gains.detach().cpu().numpy()
phase_learned_gains_UL = np.angle(learned_gains_UL)

radius_factor = 1.5

y_spacing = 2
# y_spacing = 3

fig, ax = plt.subplots()

for i in range(nominal_gains.shape[0]):
    circle_nominal = plt.Circle((nominal_array[i],0),radius_factor*np.abs(nominal_gains[i]),fill=False,edgecolor=cmap_sampled[0],linestyle='-')
    circle_physical = plt.Circle((physical_array[i],y_spacing),radius_factor*np.abs(physical_gains[i]),fill=False,edgecolor=cmap_sampled[1],linestyle='-')

    circle_learned_SL_a = plt.Circle((learned_array_SL_a[i],2*y_spacing),radius_factor*np.abs(learned_gains_SL_a[i]),fill=False,edgecolor=cmap_sampled[2],linestyle='-')
    circle_learned_SL_p = plt.Circle((learned_array_SL_p[i],3*y_spacing),radius_factor*np.abs(learned_gains_SL_p[i]),fill=False,edgecolor=cmap_sampled[3],linestyle='-')
    circle_learned_UL = plt.Circle((learned_array_UL[i],4*y_spacing),radius_factor*np.abs(learned_gains_UL[i]),fill=False,edgecolor=cmap_sampled[4],linestyle='-')
    
    ax.scatter(nominal_array[i],0,marker='.',s=5,color=cmap_sampled[0])
    ax.scatter(physical_array[i],y_spacing,marker='.',s=5,color=cmap_sampled[1])
    ax.scatter(learned_array_SL_a[i],2*y_spacing,marker='.',s=5,color=cmap_sampled[2])
    ax.scatter(learned_array_SL_p[i],3*y_spacing,marker='.',s=5,color=cmap_sampled[3])
    ax.scatter(learned_array_UL[i],4*y_spacing,marker='.',s=5,color=cmap_sampled[4])

    #Add line for angle
    ax.plot([nominal_array[i],nominal_array[i]+radius_factor*np.abs(nominal_gains[i])*np.cos(phase_nominal_gains[i])],[0,radius_factor*np.abs(nominal_gains[i])*np.sin(phase_nominal_gains[i])],color=cmap_sampled[0],label=r'Nominal' if i == 0 else None)
    ax.plot([physical_array[i],physical_array[i]+radius_factor*np.abs(physical_gains[i])*np.cos(phase_physical_gains[i])],[y_spacing,y_spacing+radius_factor*np.abs(physical_gains[i])*np.sin(phase_physical_gains[i])],color=cmap_sampled[1],label=r'Physical' if i == 0 else None)

    ax.plot([learned_array_SL_a[i],learned_array_SL_a[i]+radius_factor*np.abs(learned_gains_SL_a[i])*np.cos(phase_learned_gains_SL_a[i])],[2*y_spacing,2*y_spacing+radius_factor*np.abs(learned_gains_SL_a[i])*np.sin(phase_learned_gains_SL_a[i])],color=cmap_sampled[2],label=r'$\mathcal{L}_{\mathrm{SL},\theta}$' if i == 0 else None)
    ax.plot([learned_array_SL_p[i],learned_array_SL_p[i]+radius_factor*np.abs(learned_gains_SL_p[i])*np.cos(phase_learned_gains_SL_p[i])],[3*y_spacing,3*y_spacing+radius_factor*np.abs(learned_gains_SL_p[i])*np.sin(phase_learned_gains_SL_p[i])],color=cmap_sampled[3],label=r'$\mathcal{L}_{\mathrm{SL},P}$' if i == 0 else None)
    ax.plot([learned_array_UL[i],learned_array_UL[i]+radius_factor*np.abs(learned_gains_UL[i])*np.cos(phase_learned_gains_UL[i])],[4*y_spacing,4*y_spacing+radius_factor*np.abs(learned_gains_UL[i])*np.sin(phase_learned_gains_UL[i])],color=cmap_sampled[4],label=r'$\mathcal{L}_{\mathrm{UL}}$' if i == 0 else None)

    ax.add_patch(circle_nominal)
    ax.add_patch(circle_physical)
    ax.add_patch(circle_learned_SL_a)
    ax.add_patch(circle_learned_SL_p)
    ax.add_patch(circle_learned_UL)

# ax.grid()
ax.set_xlabel(r'x [$\lambda/2$]', fontsize=text_size)

#Remove yticks
ax.set_yticks([])

ax.legend(loc='upper center',ncols=3,fontsize=text_size)
ax.set_ylim(-1,4*y_spacing+3)

ax.set_aspect('equal')

fig.savefig(f'{save_dir}/combined_params_comparison.pdf',dpi=800,bbox_inches='tight',transparent=True)
# %%
