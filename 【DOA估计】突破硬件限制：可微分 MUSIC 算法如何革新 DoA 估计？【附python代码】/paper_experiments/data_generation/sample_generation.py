#%%
import numpy as np

#Set seed for impairment realization
np.random.seed(0)
# np.random.seed(42)

from tqdm import tqdm

#Load sources
import os
import sys

data_dir = os.path.dirname(os.path.realpath(__file__))
exp_dir = os.path.dirname(data_dir)
diff_dir = os.path.dirname(exp_dir).replace("\\", "/")
sys.path.append(diff_dir)

from core.src.data_generator import Samples

import matplotlib.pyplot as plt

#%%
#Define system parameters
params = {
    'N': 16,
    # 'M': 1,
    'M': 5,
    'f': 2.4e9,

    # 'T': 1,
    # 'T': 10,
    # 'T': 20,
    # 'T': 30,
    # 'T': 50,
    'T': 100,

    # 'snr': 0,
    # 'snr': 5,
    # 'snr': 10,
    # 'snr': 20,
    'snr': 30,
    
    'array_type_computations': 'nominal',

    'array_spacing_imperf_type': 'uniform',

    'array_gain_imperf_type': 'gaussian',

    'eta': 1/2,
    'sigma2_g': 0.36,

    'signal_type': 'non_coherent',
    }

# Create samples object
samples = Samples(params)

nb_samples = int(10e3)

#%%
#Generate samples
delta = 10

X_arr = np.zeros((nb_samples, samples.nb_ant, samples.snapshots), dtype=np.complex64)
S_arr = np.zeros((nb_samples, samples.nb_src, samples.snapshots), dtype=np.complex64)
doa_arr = np.zeros((nb_samples, samples.nb_src))

if params['signal_type'] == 'coherent':
    generator_handler = lambda: samples.generate_samples_coherent()
else:
    generator_handler = lambda: samples.generate_samples()

#Generation loop
for i in tqdm(range(nb_samples)):
    doa = np.random.uniform(-90+delta,90-delta,samples.nb_src)
    samples.set_doa(doa)
    X_i, S_i, _, _ = generator_handler()

    X_arr[i,...] = X_i
    S_arr[i,...] = S_i
    doa_arr[i,...] = doa*np.pi/180

#%%
#Plot arrays
nominal_array = samples.array_nominal[:,1]
physical_array = samples.array_physical[:,1]

fig, ax = plt.subplots(figsize=(10,4))

msize = 100

ax.scatter(nominal_array,np.zeros(len(nominal_array)),s=msize,label='Nominal array')
ax.scatter(physical_array,np.zeros(len(physical_array)),marker='x',s=msize,label='Physical array')

ax.set_aspect('auto')
ax.set_ylim(-.2,.2)
ax.legend()

# fig.savefig('array_comparison.pdf',dpi=800,bbox_inches='tight')

# %%
#Save samples
save_dict = {
    'params': params,
    'X': X_arr,
    'S': S_arr,
    'true_DoA': doa_arr,
    'physical_array': samples.array_physical,
    'nominal_array': samples.array_nominal,
    'array_gains_nominal': samples.array_gains_nominal,
    'array_gains_physical': samples.array_gains_physical
}
snr = params['snr']
N = params['N']
M = params['M']
T = params['T']
imperf_type = params['array_spacing_imperf_type']
imperf_type_gain = params['array_gain_imperf_type']

sig_type = params['signal_type']

if imperf_type == 'nominal':
    add_imperf_str = ''
elif imperf_type == 'uniform':
    add_imperf_str = f'_ant_imperf_{params["eta"]:.2f}'
elif imperf_type == 'cumulative':
    add_imperf_str = f'_ant_imperf_{params["sigma2_a"]:.2f}'

if imperf_type_gain == 'gaussian':
    add_imperf_str += f'_gain_imperf_{params["sigma2_g"]:.2f}'

np.savez(f'data/{sig_type}/samples_N_{N}_M_{M}_T_{T}_snr_{snr}_dB_{imperf_type}'+add_imperf_str+'.npz', **save_dict)
# %%
