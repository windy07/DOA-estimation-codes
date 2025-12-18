#Load sources
import os
import sys
import warnings

models_dir = os.path.dirname(os.path.realpath(__file__))
core_dir = os.path.dirname(models_dir)
diff_dir = os.path.dirname(core_dir).replace("\\", "/")

sys.path.append(diff_dir)

from core.src.system_model import SystemModel
from core.models.subspaceNet import SubspaceNet_base

import torch
import torch.nn as nn

device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

import numpy as np
import scipy

from typing import Optional

def torch_findpeaks(spectrum:torch.Tensor,nb_source:int):
    batch_size = spectrum.shape[0]
    width = 31

    # Apply max pooling across each batch sequence
    window_maxima = torch.nn.functional.max_pool1d_with_indices(spectrum.view(batch_size, 1, -1), width, 1, padding=width//2)[1]

    # Initialize list to hold results for each batch
    nice_peaks_per_batch = torch.zeros(batch_size, nb_source, dtype=torch.int64, device=device)

    for batch_idx in range(batch_size):
        # Squeeze the window maxima for the current batch
        batch_window_maxima = window_maxima[batch_idx].squeeze()

        # Find unique candidate peaks for the current batch
        candidates = batch_window_maxima.unique()

        # Filter nice peaks where window maxima match the candidates
        nice_peaks = candidates[(batch_window_maxima[candidates] == candidates).nonzero(as_tuple=True)[0]]

        #Order peaks by amplitude
        nice_peaks = nice_peaks[torch.argsort(spectrum[batch_idx,nice_peaks],descending=True)]

        #Get only the needed peaks
        if nice_peaks.shape[0] < nb_source:
            #Add peak
            # print(f'Warning: less peaks detected than sources. Detected: {len(nice_peaks)}, sources: {nb_source}')
            add_peaks = nice_peaks[0].repeat(nb_source-len(nice_peaks))-torch.flipud(torch.linspace(1,nb_source-len(nice_peaks),nb_source-len(nice_peaks),device=device))
            nice_peaks = torch.cat((add_peaks,nice_peaks))
        else:
            nice_peaks = nice_peaks[:nb_source]

        # Append results for the current batch
        nice_peaks_per_batch[batch_idx] = nice_peaks

    return nice_peaks_per_batch

#Base class
class NNSubspaceMethod(nn.Module):
    def __init__(self,system_model:SystemModel):
        super().__init__()
        self.system_model = system_model

        #Set angle resolution for MUSIC spectrum
        self.angles = torch.linspace(-1 * torch.pi / 2, torch.pi / 2, 18000,device=device)

        self.unit_dir = torch.stack((torch.cos(self.angles),torch.sin(self.angles))).to(device).T.to(torch.float64)

    def compute_covariance(self, X:torch.Tensor):
        X_centered = X - X.mean(dim=2,keepdim=True)
        Rx = torch.einsum('bnt,bmt->bnm',X_centered,X_centered.conj())/(X.shape[2]-1)

        return Rx

    def subspace_separation(self, cov_mat:torch.Tensor):

        #Compute the eigendecomposition
        eigenvals, eigenvecs = torch.linalg.eig(cov_mat)

        #Sort the eigenvectors
        sorted_idx = torch.argsort(torch.real(eigenvals),descending=True)
        sorted_eigenvecs = torch.gather(eigenvecs, 2,sorted_idx.unsqueeze(-1).expand(-1, -1, cov_mat.shape[-1]).transpose(1, 2))

        #Compute the noise subspace
        noise_subspace = sorted_eigenvecs[..., self.system_model.nb_src:]

        return noise_subspace
    
    def spatial_covariance_smoothing(self, X:torch.Tensor):
        N = X.shape[1]

        #Center data
        X = X - X.mean(dim=0,keepdim=True)

        #Define the sub-arrays size
        sub_array_size = int(N / 2) + 1

        #Define the number of sub-arrays
        number_of_sub_arrays = N - sub_array_size + 1

        #Initialize covariance matrix	
        cov_mat = torch.zeros((X.shape[0],sub_array_size, sub_array_size), dtype=torch.complex128,device=device)

        for j in range(number_of_sub_arrays):
            #Run over all sub-arrays
            x_sub = X[:,j: j + sub_array_size, :]

            #Calculate sample covariance matrix for each sub-array
            sub_covariance = torch.einsum('bnt,bmt->bnm',x_sub,x_sub.conj())/(x_sub.shape[2]-1)

            #Aggregate sub-arrays covariances
            cov_mat += sub_covariance / number_of_sub_arrays

        return cov_mat
    
    def _set_search_grid(self,array:torch.Tensor,gains:torch.Tensor=None):
        #Define the search grid in the steering vector subspace
        lambda_freq = 3e8/self.system_model.freq

        dot_prod = torch.matmul(self.unit_dir,array.T)

        self.search_grid = gains*torch.exp(-2*(1j/lambda_freq)*torch.pi*dot_prod).to(torch.cfloat)

    def _set_search_grid_angles(self,array:torch.Tensor,gains:torch.Tensor=None,angles:torch.Tensor=None):
        #Define the search grid in the steering vector subspace
        lambda_freq = 3e8/self.system_model.freq

        unit_dir = (torch.stack((torch.cos(angles),torch.sin(angles))).permute((1,2,0))).to(torch.float64)

        dot_prod = torch.matmul(unit_dir,array.T)

        self.search_grid = (gains*torch.exp(-2*(1j/lambda_freq)*torch.pi*dot_prod).to(torch.cfloat)).permute((0,2,1))

class diffMUSIC(NNSubspaceMethod):
    def __init__(self,system_model:SystemModel,model_params:dict):
        super().__init__(system_model)

        self.model_params = model_params
        self.window_size = self.model_params['window_size']
        #Init array params
        if self.system_model.array_spacing_imperf_type != 'nominal':
            self.array_locs = nn.Parameter(torch.tensor(self.system_model.array_nominal,device=device))
        else:
            self.array_locs = torch.tensor(self.system_model.array_nominal,device=device)

        if self.system_model.array_gain_imperf_type != 'nominal':
            self.array_gains = nn.Parameter(torch.tensor(self.system_model.array_gains_nominal,device=device).to(torch.cfloat))
        else:
            self.array_gains = torch.tensor(self.system_model.array_gains_nominal,device=device).to(torch.cfloat)

    def forward(self,X:torch.Tensor):

        #Location reset: ULA only
        with torch.no_grad():
            self.array_locs[:,0] *= 0

        #Update search grid
        self._set_search_grid(self.array_locs,self.array_gains)

        #Subspace separation
        Rx = self.compute_covariance(X).to(torch.cfloat)
        Un = self.subspace_separation(Rx)
        
        #Spectrum computation
        var1 = torch.matmul(torch.conj(Un).transpose(1,2),self.search_grid.T.unsqueeze(0))
        inverse_spectrum = torch.sum(torch.abs(var1),dim=1)

        spectrum = 1/inverse_spectrum

        #Peak detection
        peaks = self.peak_finder(spectrum)

        #Masking + softmax
        est_theta = self.soft_maskpeak(peaks, spectrum, X.shape[0])

        return est_theta
    
    def peak_finder(self, spectrum:torch.Tensor):
        # batch_size = spectrum.shape[0]

        # # Iterate over batches
        # peaks = torch.zeros(batch_size, self.system_model.nb_src,device=device)

        # for batch in range(batch_size):
        #     #Pusch to CPU for scipy
        #     spectrum_batch = spectrum[batch,...].detach().cpu().numpy()

        #     #Find peaks
        #     peaks_batch = scipy.signal.find_peaks(spectrum_batch, threshold=0.0)[0]

        #     if len(peaks_batch) < self.system_model.nb_src:
        #         warnings.warn(f"Less peaks detected than sources. Detected: {len(peaks_batch)}, sources: {self.system_model.nb_src}")
        #         #Complete with alternative peaks
        #         # topk_peaks = torch.topk(torch.abs(self.search_grid), self.system_model.nb_src-peaks_batch.shape[0], largest=True).indices.detach().cpu().numpy()
        #         random_peaks = np.random.randint(0, self.search_grid.shape[0], (self.system_model.nb_src-peaks_batch.shape[0],))
        #         peaks_batch = np.concatenate((peaks_batch,random_peaks))

        #     #Sort peaks by amplitude
        #     sorted_peaks = peaks_batch[np.argsort(spectrum_batch[peaks_batch])[::-1]]
        #     peaks[batch] = torch.tensor(sorted_peaks[:self.system_model.nb_src],device=device)

        peaks = torch_findpeaks(spectrum,self.system_model.nb_src)

        return peaks

    def soft_maskpeak(self, peaks_idxs:torch.Tensor, spectrum: torch.Tensor, batch_size:int):
        soft_decision = torch.zeros(batch_size, self.system_model.nb_src, device=device)

        peak_prox_size = int(self.window_size)

        for source in range(self.system_model.nb_src):
            # Compute the mask: null all entries except the top peak and its surroundings
            top_index = peaks_idxs[:, source].unsqueeze(-1)

            peak_prox = (top_index - peak_prox_size + torch.arange(2*peak_prox_size+1,device=device)).to(torch.int64)

            #To deal with out of bounds
            peak_prox %= spectrum.shape[1]
            peak_prox = peak_prox.reshape(batch_size,-1,1)

            # masked_spectrum = torch.gather(spectrum, 1, peak_prox).requires_grad_(True)
            masked_spectrum = torch.gather(spectrum.unsqueeze(-1).expand(-1, -1, peak_prox.size(-1)), 1,peak_prox).requires_grad_(True)

            # soft_decision[:, source] = torch.sum(self.angles[peak_prox]*torch.nn.functional.softmax(masked_spectrum,dim=1),dim=1)
            soft_decision[:, source] = torch.einsum("bms, bms -> bs", self.angles[peak_prox], torch.softmax(masked_spectrum,dim=1)).squeeze()

        return soft_decision
    
    def forward_inference(self,X:torch.Tensor):
        return self.forward(X)

class diffMUSIC_supervised_peaks(diffMUSIC):
    def __init__(self,system_model:SystemModel,model_params:dict):
        super().__init__(system_model,model_params)

    def forward(self,X:torch.Tensor,trueDoA:torch.Tensor):
        #Location reset: ULA only
        with torch.no_grad():
            self.array_locs[:,0] *= 0

        #Update search grid
        self._set_search_grid_angles(self.array_locs,self.array_gains,trueDoA)

        #Subspace separation
        Rx = self.compute_covariance(X).to(torch.cfloat)
        Un = self.subspace_separation(Rx)
        
        #Spectrum computation
        var1 = torch.matmul(torch.conj(Un).transpose(1,2),self.search_grid)
        inverse_spectrum = torch.sum(torch.abs(var1),dim=1)

        spectrum = 1/inverse_spectrum

        return spectrum

    def forward_inference(self,X:torch.Tensor):
        return super().forward(X)

class diffMUSIC_unsupervised_cv(diffMUSIC):
    def __init__(self,system_model:SystemModel,model_params:dict):
        super().__init__(system_model,model_params)

    def forward(self,X:torch.Tensor):

        #Location reset: ULA only
        with torch.no_grad():
            self.array_locs[:,0] *= 0

        #Update search grid
        self._set_search_grid(self.array_locs,self.array_gains)

        #Subspace separation
        Rx = self.compute_covariance(X).to(torch.cfloat)
        Un = self.subspace_separation(Rx)
        
        #Spectrum computation
        var1 = torch.matmul(torch.conj(Un).transpose(1,2),self.search_grid.T.unsqueeze(0))
        inverse_spectrum = torch.sum(torch.abs(var1),dim=1)

        spectrum = 1/inverse_spectrum

        # #Normalize
        # spectrum = spectrum / torch.max(spectrum)

        #Peak detection
        peaks = self.peak_finder(spectrum)

        #Masking
        masked_peaks, masked_spectrum = self.maskpeak(peaks, spectrum, X.shape[0])

        return masked_spectrum, masked_peaks

    def maskpeak(self, peaks_idxs:torch.Tensor, spectrum: torch.Tensor, batch_size:int):
        
        peak_prox_size = self.window_size//2

        masked_spectrum = torch.zeros(batch_size, 2*peak_prox_size+1, self.system_model.nb_src, device=device)
        peak_prox = torch.zeros(batch_size, 2*peak_prox_size+1, self.system_model.nb_src, device=device)

        for source in range(self.system_model.nb_src):
            # Compute the mask: null all entries except the top peak and its surroundings
            top_index = peaks_idxs[:, source].unsqueeze(-1)

            peak_prox_source = (top_index - peak_prox_size + torch.arange(2*peak_prox_size+1,device=device)).to(torch.int64)

            #To deal with out of bounds
            peak_prox_source %= spectrum.shape[1]

            masked_spectrum_source = torch.gather(spectrum, 1, peak_prox_source).requires_grad_(True)

            masked_spectrum[..., source] = masked_spectrum_source
            peak_prox[..., source] = peak_prox_source

        return peak_prox, masked_spectrum

    def forward_inference(self,X:torch.Tensor):
        self.window_size = self.model_params['window_size_inference']
        return super().forward(X)

class diffMUSIC_unsupervised_peaks(diffMUSIC):
    def __init__(self,system_model:SystemModel,model_params:dict):
        super().__init__(system_model,model_params)

    def forward(self,X:torch.Tensor):

        #Location reset: ULA only
        with torch.no_grad():
            self.array_locs[:,0] *= 0

        #Update search grid
        self._set_search_grid(self.array_locs,self.array_gains)

        #Subspace separation
        Rx = self.compute_covariance(X).to(torch.cfloat)
        Un = self.subspace_separation(Rx)
        
        #Spectrum computation
        var1 = torch.matmul(torch.conj(Un).transpose(1,2),self.search_grid.T.unsqueeze(0))
        inverse_spectrum = torch.sum(torch.abs(var1),dim=1)

        spectrum = 1/inverse_spectrum

        # #Normalize
        # spectrum = spectrum / torch.max(spectrum)

        #Peak detection
        peaks = self.peak_finder(spectrum)

        spectrum_peaks = torch.gather(spectrum,1,peaks)

        return spectrum_peaks

    def forward_inference(self,X:torch.Tensor):
        self.window_size = self.model_params['window_size_inference']
        return super().forward(X)

#Workaround to avoid file overloading
class SubspaceNet(SubspaceNet_base):
    def __init__(self,system_model:SystemModel,model_params:dict):
        super().__init__(system_model=system_model,tau=model_params['tau'])

    def forward(self,X:torch.Tensor):
        return super().forward(X)

    def forward_inference(self,X:torch.Tensor):
        return super().forward(X)