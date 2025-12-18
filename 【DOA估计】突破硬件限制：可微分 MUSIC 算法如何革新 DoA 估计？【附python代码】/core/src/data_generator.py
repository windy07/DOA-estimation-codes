import numpy as np

import os
import sys

src_dir = os.path.dirname(os.path.realpath(__file__))
core_dir = os.path.dirname(src_dir)
diff_dir = os.path.dirname(core_dir).replace("\\", "/")
sys.path.append(diff_dir)

from core.src.system_model import SystemModel

class Samples(SystemModel):
    def __init__(self,params_dict:dict):
        super().__init__(params_dict)
        self.snr = params_dict['snr']
        self.signal_type = params_dict['signal_type']

    def set_doa(self,doa):
        if len(doa) != self.nb_src:
            raise ValueError("Number of DOA angles must be equal to the number of sources")
        
        if not isinstance(doa,np.ndarray):
            doa = np.array(doa)
        self.doa = doa*np.pi/180

    def generate_samples(self,
                         mu_n:float=0,
                         mu_s:float=0,
                         sigma2_n:float=1):

        #Generate noise
        noise = np.sqrt(sigma2_n)*(np.sqrt(2)/2)*(np.random.randn(self.nb_ant,self.snapshots)+1j*np.random.randn(self.nb_ant,self.snapshots))+mu_n

        #Generate non_coherent signals
        sigma2_s = 10**(self.snr/10)*sigma2_n
        signal = np.sqrt(sigma2_s)*(np.sqrt(2)/2)*(np.random.randn(self.nb_src,self.snapshots)+1j*np.random.randn(self.nb_src,self.snapshots))+mu_s

        #Generate steering matrix
        A = np.array([self.get_steering_vec(theta,self.array_type_generation) for theta in self.doa]).T
        samples = A@signal + noise

        return samples, signal, noise, A
    
    # def generate_samples_coherent(self,
    #                               mu_n:float=0,
    #                               mu_s:float=0,
    #                               sigma2_n:float=1):
        
    #     #Generate noise
    #     noise = np.sqrt(sigma2_n)*(np.sqrt(2)/2)*(np.random.randn(self.nb_ant,self.snapshots)+1j*np.random.randn(self.nb_ant,self.snapshots))+mu_n

    #     #Generate non_coherent signals
    #     sigma2_s = 10**(self.snr/10)*sigma2_n
    #     signal = np.sqrt(sigma2_s)*(np.sqrt(2)/2)*(np.random.randn(1,self.snapshots)+1j*np.random.randn(1,self.snapshots))+mu_s

    #     signal = np.repeat(signal,self.nb_src,axis=0)

    #     #Generate steering matrix
    #     A = np.array([self.get_steering_vec(theta,self.array_type_generation) for theta in self.doa]).T
    #     samples = A@signal + noise

    #     return samples, signal, noise, A