#%%
#Load modules
import os
import sys

training_dir = os.path.dirname(os.path.realpath(__file__))
exp_dir = os.path.dirname(training_dir)
diff_dir = os.path.dirname(exp_dir).replace("\\", "/")

sys.path.append(diff_dir)

from core.src.data_manager import DataManager
import core.models.classicals as models_sp
from core.utils.colors import generate_cmap

import matplotlib.pyplot as plt
from mpl_toolkits.axes_grid1.inset_locator import inset_axes, mark_inset

plt.rcParams.update({
    'text.usetex': True,
    "font.family": "sans-serif",
    "font.sans-serif": "Computer Modern Roman",
})

import numpy as np
import torch
device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

save_dir = f'{diff_dir}/paper_experiments/.save_dir/'

#%%
#Load data
id = 30

fn = 'samples_N_16_M_5_T_100_snr_10_dB_uniform_ant_imperf_0.03_gain_imperf_0.09'

data_manager = DataManager(split_ratio=0.7,
                            batch_size=100,
                            fp_dir=f'{diff_dir}/paper_experiments/data_generation/data/non_coherent/',
                            fn=fn,
                            seed=0)

data_manager.load_data()

#Get MUSIC_handler
MUSIC = models_sp.MUSIC_tensor(data_manager.system_model)

#Get first batch
X, true_DoA = next(iter(data_manager.test_loader))

X = X[id,...].unsqueeze(0).to(device)
true_DoA = true_DoA[id,...].unsqueeze(0).to(device)
true_DoA = (true_DoA.cpu().numpy()*180/np.pi)[0,:]

#%%
#Get data
spectrum_nominal, angles = MUSIC.get_spectrum(X,array_type='nominal')
spectrum_physical, _ = MUSIC.get_spectrum(X,array_type='physical')

#Get estimated DoAs
doa_est_nominal = MUSIC.get_doa(X,array_type='nominal').cpu().numpy()[0]*180/np.pi
doa_est_physical = MUSIC.get_doa(X,array_type='physical').cpu().numpy()[0]*180/np.pi

#Convert cpu degrees
spectrum_nominal = spectrum_nominal.cpu().numpy()[0,:]
spectrum_physical = spectrum_physical.cpu().numpy()[0,:]

angles = angles.cpu().numpy()*180/np.pi

#%%
#Plot
nb_plots = 4
cmap_sampled = generate_cmap(nb_plots)

lwidth = 1.5
lwidth_true = 1.5

fsz = 12

fig, ax = plt.subplots()
#Plot zoom
axins = inset_axes(ax,width='50%', height='50%', loc='upper right')
for i in range(true_DoA.shape[0]):
    ax.scatter(true_DoA[i],0,marker='x',color=cmap_sampled[1],label='True DoA' if i==0 else None)

    # axins.scatter(true_DoA[i],0,marker='x',color=cmap_sampled[0],label='True DoA' if i==0 else None)
    axins.vlines(true_DoA[i],0,np.max(spectrum_physical),linestyles='dashed',lw=lwidth_true,colors=cmap_sampled[1],label='True DoA' if i==0 else None)

    # ax.scatter(doa_est_nominal[i],0,marker='p',color=cmap_sampled[2],label='Estimated DoA Nominal' if i==0 else None)
    axins.vlines(doa_est_nominal[i],0,np.max(spectrum_physical),linestyles='dashed',lw=lwidth,colors=cmap_sampled[0],label='Est. DoA nominal' if i==0 else None)

    # ax.scatter(doa_est_physical[i],0,marker='x',color=cmap_sampled[3],label='Estimated DoA Physical' if i==0 else None)
    axins.vlines(doa_est_physical[i],0,np.max(spectrum_physical),linestyles='dashed',lw=lwidth,colors=cmap_sampled[3],label='Est. DoA physical' if i==0 else None)


ax.plot(angles, spectrum_nominal,label='Nominal',color=cmap_sampled[0])
ax.plot(angles, spectrum_physical,label='Physical',color=cmap_sampled[3])

axins.plot(angles, spectrum_nominal,color=cmap_sampled[0])
axins.plot(angles, spectrum_physical,color=cmap_sampled[3])

axins.grid()
axins.set_xlim(-68, -60.5)
axins.set_ylim(-0.1,2.9)

axins.set_xticklabels([])
axins.set_yticklabels([])
axins.xaxis.set_ticks_position('none')
axins.yaxis.set_ticks_position('none')
axins.legend(loc='lower right',fontsize=8)

mark_inset(ax, axins, loc1=2, loc2=4, fc="none", ec="0.3")

ax.set_xlabel('Angle (°)',fontsize=fsz)
ax.set_ylabel('MUSIC Spectrum',fontsize=fsz)
ax.set_xlim(-110,110)
ax.set_xticks(np.arange(-90, 91, 30))

ax.grid()
ax.legend(loc='upper left',fontsize=fsz)

fig.savefig(f'{save_dir}/MUSIC_hardware_impairments.pdf',bbox_inches='tight',dpi=800)
# %%