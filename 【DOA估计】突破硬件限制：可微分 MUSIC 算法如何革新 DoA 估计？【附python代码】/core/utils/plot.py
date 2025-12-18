#Load sources
import os
import sys

import matplotlib.figure

src_dir = os.path.dirname(os.path.realpath(__file__))
core_dir = os.path.dirname(src_dir)
diff_dir = os.path.dirname(core_dir).replace("\\", "/")

sys.path.append(diff_dir)

import core.models.classicals as models_sp

import torch
device = torch.device('cuda' if torch.cuda.is_available() else 'cpu')

import numpy as np
from typing import Optional

import matplotlib
import matplotlib.pyplot as plt

plt.rcParams.update({
    'text.usetex': True,
    "font.family": "sans-serif",
    "font.sans-serif": "Computer Modern Roman",
    'text.latex.preamble': r'\usepackage{amsfonts}'
})

def plot_MUSIC_spectrum(MUSIC:models_sp.MUSIC_tensor, X:torch.Tensor, true_DoA:torch.Tensor,array_type:str, array_locs:Optional[torch.Tensor]=None, array_gains:Optional[torch.Tensor]=None):

    #Get spectrum and angles
    if array_type not in ['nominal','physical']:
        spectrum, angles = MUSIC.get_spectrum(X,array_type=array_type,array_locs=array_locs,array_gains=array_gains)
    else:
        spectrum, angles = MUSIC.get_spectrum(X,array_type=array_type)

    #Plot
    spectrum = spectrum.cpu().numpy()[0,:]
    angles = angles.cpu().numpy()*180/np.pi
    true_DoA = (true_DoA.cpu().numpy()*180/np.pi)[0,:]

    fig, ax = plt.subplots()

    ax.plot(angles,spectrum,'b',label='MUSIC Spectrum')

    for i in range(true_DoA.shape[0]):
        ax.axvline(true_DoA[i],linestyle='--',color='r',label='True DoA' if i==0 else None)

    ax.set_xlabel('Angle (°)')
    ax.set_ylabel('MUSIC Spectrum')
    ax.set_title(f'{array_type} array')
    ax.grid()
    ax.legend(loc='upper left')

def plot_AF_gains(ant_locs_nominal:torch.Tensor,
                  ant_locs_physical:torch.Tensor,
                  ant_locs_learned:torch.Tensor,
                  gains_nominal:torch.Tensor,
                  gains_physical:torch.Tensor,
                  gains_learned:torch.Tensor,
                  f0:float,
                  save_dir:str):
    
    theta_base = torch.linspace(-torch.pi/2,torch.pi/2,10000)
    lambda_freq = 3e8/f0

    unit_dir = torch.stack([torch.cos(theta_base),torch.sin(theta_base)]).to(device).T.to(torch.float64)

    dot_prod_nominal = torch.matmul(unit_dir,ant_locs_nominal.T)
    dot_prod_physical = torch.matmul(unit_dir,ant_locs_physical.T)
    dot_prod_learned = torch.matmul(unit_dir,ant_locs_learned.T)

    AF_nominal = torch.abs(torch.sum(gains_nominal*torch.exp(-2*(1j/lambda_freq)*torch.pi*dot_prod_nominal),dim=1)).cpu().numpy()
    AF_physical = torch.abs(torch.sum(gains_physical*torch.exp(-2*(1j/lambda_freq)*torch.pi*dot_prod_physical),dim=1)).cpu().numpy()
    AF_learned = torch.abs(torch.sum(gains_learned*torch.exp(-2*(1j/lambda_freq)*torch.pi*dot_prod_learned),dim=1)).cpu().numpy()

    theta_base_plot = theta_base.cpu().numpy()

    fig, ax = plt.subplots()

    ax.plot(theta_base_plot,AF_nominal,label='Nominal')
    ax.plot(theta_base_plot,AF_physical,label='Physical')
    ax.plot(theta_base_plot,AF_learned,label='Learned')

    ax.set_xlabel(r'$\theta$')
    ax.set_ylabel('Array Factor')
    ax.grid()

    ax.legend()

    fig.savefig(f'{save_dir}/AF_gains.pdf',bbox_inches='tight',dpi=800,transparent=True)

    fig, ax = plt.subplots(subplot_kw={'projection': 'polar'})

    ax.plot(theta_base_plot,AF_nominal,label='Nominal')
    ax.plot(theta_base_plot,AF_physical,label='Physical')
    ax.plot(theta_base_plot,AF_learned,label='Learned')

    ax.legend()

    fig.savefig(f'{save_dir}/AF_gains_polar.pdf',bbox_inches='tight',dpi=800,transparent=True)


def plot_AF_steered(ant_locs_physical:torch.Tensor,
                    gains_physical:torch.Tensor,
                    angle_steering:float,
                    f0:float,
                    save_dir:str):
    
    theta_base = torch.linspace(-torch.pi/2,torch.pi/2,10000)
    lambda_freq = 3e8/f0

    angle_steering = torch.tensor(angle_steering,device=device)

    unit_dir = torch.stack([torch.cos(theta_base),torch.sin(theta_base)]).to(device).T.to(torch.float64)
    unit_dir_steering = torch.stack([torch.cos(angle_steering*torch.pi/180),torch.sin(angle_steering*torch.pi/180)]).to(device).T.to(torch.float64)

    dot_prod_physical = torch.matmul(unit_dir,ant_locs_physical.T)
    dot_prod_steering = torch.matmul(unit_dir_steering,ant_locs_physical.T)

    AF_physical = torch.abs(torch.sum(gains_physical*torch.exp(-2*(1j/lambda_freq)*torch.pi*dot_prod_physical)*torch.exp(-2*(1j/lambda_freq)*torch.pi*dot_prod_steering),dim=1)).cpu().numpy()

    theta_base_plot = theta_base.cpu().numpy()

    fig, ax = plt.subplots()

    ax.plot(theta_base_plot,AF_physical,label='Physical')

    ax.set_xlabel(r'$\theta$')
    ax.set_ylabel('Array Factor')
    ax.grid()

    ax.legend()

    fig.savefig(f'{save_dir}/AF_gains_steered_{angle_steering}.pdf',bbox_inches='tight',dpi=800,transparent=True)

    fig, ax = plt.subplots(subplot_kw={'projection': 'polar'})

    ax.plot(theta_base_plot,AF_physical,label='Physical')

    ax.legend()

    fig.savefig(f'{save_dir}/AF_gains_polar_steered_{angle_steering}.pdf',bbox_inches='tight',dpi=800,transparent=True)

def plot_box_plot(angle_error:list,caption:list,save_dir:str,str_title:str):

    fig, ax = plt.subplots()

    ax.boxplot(angle_error,
               showfliers=False,
               showmeans=False,)

    ax.set_ylabel('Angle error (°)')
    ax.set_xticklabels(caption)

    ax.grid()
    fig.autofmt_xdate(rotation=30)

    fig.savefig(f'{save_dir}/angle_error_boxplot_{str_title}.pdf',bbox_inches='tight',dpi=800,transparent=True)

def plot_cdf(angle_error:list,caption:list,save_dir:str):
    cumul = np.linspace(0,1,angle_error[0].shape[0])

    fig, ax = plt.subplots()

    for i in range(len(angle_error)):
        sorted_error = np.sort(angle_error[i])

        ax.plot(sorted_error,cumul,label=caption[i])

    ax.grid()
    ax.set_xlabel('Angle error (°)')
    ax.set_ylabel(r'$\mathbb{P}\left\{e\leq x\right\}$')

    ax.legend()

    fig.savefig(f'{save_dir}/angle_error_cdf.pdf',bbox_inches='tight',dpi=800,transparent=True)
