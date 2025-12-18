import torch
import numpy as np
import scipy

from tqdm import tqdm
from typing import Optional

#Load sources
import os
import sys
import warnings

models_dir = os.path.dirname(os.path.realpath(__file__))
core_dir = os.path.dirname(models_dir)
diff_dir = os.path.dirname(core_dir).replace("\\", "/")

sys.path.append(diff_dir)

from core.src.system_model import SystemModel
from core.utils.matrix_operations import sum_of_diags_torch, find_roots_torch, sum_of_diags_batch_torch, find_roots_batch_torch, process_roots_batch_torch

device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

#Base class
class SubspaceMethod():
    def __init__(self, system_model:SystemModel):
        self.system_model = system_model

    def subspace_separation(self, X:torch.Tensor):
        #Compute covariance matrix
        Rx = torch.cov(X)

        #Compute the eigendecomposition
        eigenvals, eigenvecs = torch.linalg.eig(Rx)

        #Sort the eigenvectors
        sorted_idx = torch.argsort(torch.real(eigenvals),descending=True)
        eigenvecs = eigenvecs[:,sorted_idx]

        #Compute the noise subspace
        noise_subspace = eigenvecs[:,self.system_model.nb_src:]

        return noise_subspace
    
    def subspace_separation_batch(self, X:torch.Tensor):
        #Compute covariance
        X_centered = X - X.mean(dim=2,keepdim=True)
        Rx = torch.einsum('bnt,bmt->bnm',X_centered,X_centered.conj())/(X.shape[2]-1)

        #Compute the eigendecomposition
        eigenvals, eigenvecs = torch.linalg.eig(Rx)

        #Sort the eigenvectors
        sorted_idx = torch.argsort(torch.real(eigenvals),descending=True)
        sorted_eigenvecs = torch.gather(eigenvecs, 2,sorted_idx.unsqueeze(-1).expand(-1, -1, Rx.shape[-1]).transpose(1, 2))

        #Compute the noise subspace
        noise_subspace = sorted_eigenvecs[..., self.system_model.nb_src:]

        return noise_subspace

    def subspace_separation_batch_from_cov(self, Rx:torch.Tensor):

        #Compute the eigendecomposition
        eigenvals, eigenvecs = torch.linalg.eig(Rx)

        #Sort the eigenvectors
        sorted_idx = torch.argsort(torch.real(eigenvals),descending=True)
        sorted_eigenvecs = torch.gather(eigenvecs, 2,sorted_idx.unsqueeze(-1).expand(-1, -1, Rx.shape[-1]).transpose(1, 2))

        #Compute the noise subspace
        noise_subspace = sorted_eigenvecs[..., self.system_model.nb_src:]

        return noise_subspace

#MUSIC
class MUSIC(SubspaceMethod):
    def __init__(self,system_model:SystemModel):
        super().__init__(system_model)
        #Set angle resolution for MUSIC spectrum
        self.angle_range = np.linspace(-1 * np.pi / 2, np.pi / 2, 18000)

        # angles_cos = np.linspace(-1, 1, 18000)
        # self.angle_range = np.flipud(np.arccos(angles_cos)-np.pi/2)

    def compute_spectrum(self,X:torch.Tensor):

        if not isinstance(X,torch.Tensor):
            X = torch.tensor(X, device=device)

        #Subspace separation
        Un = self.subspace_separation(X).to(torch.cfloat)

        core_equation = []

        #Test all angles
        for theta in tqdm(self.angle_range):
            #Compute the steering vector
            a = torch.tensor(self.system_model.get_steering_vec(theta,self.system_model.array_type_computations),device=device).to(torch.cfloat)

            #Compute the MUSIC spectrum
            core_equation.append(torch.conj(a).T @ Un @ torch.conj(Un).T @ a)
        
        core_equation = torch.abs(torch.tensor(core_equation))

        spectrum = 1/core_equation

        # Normalize
        # spectrum = spectrum / torch.max(spectrum)

        return spectrum

    def get_spectrum_peaks(self, spectrum: np.ndarray):
        #Find peaks
        peaks = list(scipy.signal.find_peaks(spectrum)[0])
        #Sort
        peaks.sort(key=lambda x: spectrum[x], reverse=True)

        return peaks
    
    def get_doa(self,X:np.ndarray):
        spectrum = self.compute_spectrum(X)
        peaks = self.get_spectrum_peaks(spectrum)

        doa_est = self.angle_range[peaks][:self.system_model.nb_src]

        return doa_est

class MUSIC_tensor(SubspaceMethod):
    def __init__(self,system_model:SystemModel):
        super().__init__(system_model)
        #Set angle resolution for MUSIC spectrum
        self.angle_range = torch.linspace(-1 * np.pi / 2, np.pi / 2, 18000,device=device)

    def peak_finder(self, spectrum:torch.Tensor):
        batch_size = spectrum.shape[0]

        #Iterate over batches
        peaks = torch.zeros(batch_size, self.system_model.nb_src,device=device)

        for batch in range(batch_size):
            #Pusch to CPU for scipy
            spectrum_batch = spectrum[batch,...].detach().cpu().numpy()

            #Find peaks
            peaks_batch = scipy.signal.find_peaks(spectrum_batch, threshold=0.0)[0]

            if len(peaks_batch) < self.system_model.nb_src:
                warnings.warn(f"Less peaks detected than sources. Detected: {len(peaks_batch)}, sources: {self.system_model.nb_src}")
                #Complete with alternative peaks
                topk_peaks = torch.topk(self.angle_range, self.system_model.nb_src-len(peaks_batch), largest=True).indices.detach().cpu().numpy()
                peaks_batch = np.concatenate((peaks_batch,topk_peaks))

            #Sort peaks by amplitude
            sorted_peaks = peaks_batch[np.argsort(spectrum_batch[peaks_batch])[::-1]]
            peaks[batch] = torch.tensor(sorted_peaks[:self.system_model.nb_src],device=device)

        return peaks

    def get_doa(self, X:Optional[torch.Tensor]=None, Rx:Optional[torch.Tensor]=None, array_type:str=None, array_locs:Optional[torch.Tensor]=None, array_gains:Optional[torch.Tensor]=None):

        if X is None and Rx is None:
            raise ValueError('Provide either input data or covariance matrix')

        #Compute all stering vectors
        lambda_freq = 3e8/self.system_model.freq

        if array_type == 'nominal':
            array = torch.tensor(self.system_model.array_nominal,device=device)
            g = torch.tensor(self.system_model.array_gains_nominal,device=device).to(torch.cfloat)
        elif array_type == 'physical':
            array = torch.tensor(self.system_model.array_physical,device=device)
            g = torch.tensor(self.system_model.array_gains_physical,device=device).to(torch.cfloat)
        elif array_type == 'learned':
            if array_locs is None:
                raise ValueError('Provide array locations')
            if array_gains is None:
                raise ValueError('Provide array gains')
            array = array_locs if array_locs.device == device else array_locs.to(device)
            g = array_gains if array_gains.device == device else array_gains.to(device)
        
        unit_dir = torch.stack((torch.cos(self.angle_range),torch.sin(self.angle_range))).to(device).T.to(torch.float64)
        dot_prod = torch.matmul(unit_dir,array.T)

        steering_vecs = g*torch.exp(-2*(1j/lambda_freq)*torch.pi*dot_prod).to(torch.cfloat) 
        
        #Get noise subspace
        if X is not None:
            Un = self.subspace_separation_batch(X).to(device)
        else:
            Un = self.subspace_separation_batch_from_cov(Rx).to(device)

        #Spectrum computation
        var1 = torch.matmul(torch.conj(Un).transpose(1,2),steering_vecs.T.unsqueeze(0))
        inverse_spectrum = torch.sum(torch.abs(var1),dim=1)

        spectrum = 1/inverse_spectrum

        #Get peaks
        peaks = self.peak_finder(spectrum).to(torch.int)

        #DoA estimations
        doa_est = self.angle_range[peaks][:, :self.system_model.nb_src]

        return doa_est

    def get_spectrum(self, X:Optional[torch.Tensor]=None, Rx:Optional[torch.Tensor]=None, array_type:Optional[str]=None, array_locs:Optional[torch.Tensor]=None, array_gains:Optional[torch.Tensor]=None):

        if array_type is None and array_locs is None:
            raise ValueError('Provide either array type or array locations')
        
        if X is None and Rx is None:
            raise ValueError('Provide either input data or covariance matrix')

        #Compute all stering vectors
        lambda_freq = 3e8/self.system_model.freq

        if array_type == 'nominal':
            array = torch.tensor(self.system_model.array_nominal,device=device)
            g = torch.tensor(self.system_model.array_gains_nominal,device=device).to(torch.cfloat)
        elif array_type == 'physical':
            array = torch.tensor(self.system_model.array_physical,device=device)
            g = torch.tensor(self.system_model.array_gains_physical,device=device).to(torch.cfloat)
        elif array_type == 'learned':
            if array_locs is None:
                raise ValueError('Provide array locations')
            if array_gains is None:
                raise ValueError('Provide array gains')
            array = array_locs
            g = array_gains

        unit_dir = torch.stack((torch.cos(self.angle_range),torch.sin(self.angle_range))).to(device).T.to(torch.float64)
        dot_prod = torch.matmul(unit_dir,array.T)

        steering_vecs = g*torch.exp(-2*(1j/lambda_freq)*torch.pi*dot_prod).to(torch.cfloat) 

        if X is not None:
            #Get noise subspace
            Un = self.subspace_separation_batch(X).to(device)
        else:
            #Get noise subspace
            Un = self.subspace_separation_batch_from_cov(Rx).to(device)

        #Spectrum computation
        var1 = torch.matmul(torch.conj(Un).transpose(1,2),steering_vecs.T.unsqueeze(0))
        inverse_spectrum = torch.sum(torch.abs(var1),dim=1)

        spectrum = 1/inverse_spectrum

        return spectrum, self.angle_range

class RootMusic_tensor(SubspaceMethod):
    def __init__(self, system_model: SystemModel):
        super(RootMusic_tensor, self).__init__(system_model)
    
    def forward(self, Rz: torch.Tensor):
        #Preallocate tensor for doa
        M = self.system_model.nb_src

        # Perform batch-wise eigenvalue decomposition
        eigenvals, eigenvecs = torch.linalg.eig(Rz)

        # Get absolute eigenvalues, sort and pick the noise subspace (batch_size, num_sensors, M)
        sorted_idx = torch.argsort(torch.real(eigenvals),descending=True)
        sorted_eigenvecs = torch.gather(eigenvecs, 2,sorted_idx.unsqueeze(-1).expand(-1, -1, Rz.shape[-1]).transpose(1, 2))
        Un = sorted_eigenvecs[..., M:]

        # Generate hermitian noise subspace matrix
        F = torch.matmul(Un, torch.transpose(torch.conj(Un), -2, -1))

        diag_sums = sum_of_diags_batch_torch(F)
        roots = find_roots_batch_torch(diag_sums,M)
        doa_test = process_roots_batch_torch(roots, M)

        return doa_test