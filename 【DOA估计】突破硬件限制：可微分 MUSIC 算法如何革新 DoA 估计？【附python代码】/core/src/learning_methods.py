#Load sources
import os
import sys

src_dir = os.path.dirname(os.path.realpath(__file__))
core_dir = os.path.dirname(src_dir)
diff_dir = os.path.dirname(core_dir).replace("\\", "/")

sys.path.append(diff_dir)

from core.src.data_manager import DataManager
from core.utils import generic_latex_table
from core.utils.plot import plot_MUSIC_spectrum, plot_AF_gains, plot_AF_steered, plot_box_plot, plot_cdf

import core.models.nn as models
import core.models.classicals as models_sp

import numpy as np
import torch
import torch.nn as nn
from torch.utils.tensorboard import SummaryWriter

device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

from typing import Optional
import datetime
import time
import copy
from itertools import permutations

import matplotlib.pyplot as plt
import tikzplotlib

import pickle

def tikzplotlib_fix_ncols(obj):
    """
    workaround for matplotlib 3.6 renamed legend's _ncol to _ncols, which breaks tikzplotlib
    """
    if hasattr(obj, "_ncols"):
        obj._ncol = obj._ncols
    for child in obj.get_children():
        tikzplotlib_fix_ncols(child)

def permute_prediction(prediction: torch.Tensor):
    """
    Generates all the available permutations of the given prediction tensor.

    Args:
        prediction (torch.Tensor): The input tensor for which permutations are generated.

    Returns:
        torch.Tensor: A tensor containing all the permutations of the input tensor.

    Examples:
        >>> prediction = torch.tensor([1, 2, 3])
        >>>> permute_prediction(prediction)
            torch.tensor([[1, 2, 3],
                          [1, 3, 2],
                          [2, 1, 3],
                          [2, 3, 1],
                          [3, 1, 2],
                          [3, 2, 1]])
        
    """
    torch_perm_list = []
    prediction = torch.atleast_1d(prediction)
    for p in list(permutations(range(prediction.shape[0]), prediction.shape[0])):
        torch_perm_list.append(prediction.index_select(0, torch.tensor(list(p), dtype=torch.int64).to(device)))
    predictions = torch.stack(torch_perm_list, dim=0)
    return predictions

class RMSPELoss(nn.Module):
    """Root Mean Square Periodic Error (RMSPE) loss function.
    This loss function calculates the RMSPE between the predicted values and the target values.
    The predicted values and target values are expected to be in radians.

    Args:
        None

    Attributes:
        None

    Methods:
        forward(doa_predictions: torch.Tensor, doa: torch.Tensor) -> torch.Tensor:
            Computes the RMSPE loss between the predictions and target values.

    Example:
        criterion = RMSPELoss()
        predictions = torch.tensor([0.5, 1.2, 2.0])
        targets = torch.tensor([0.8, 1.5, 1.9])
        loss = criterion(predictions, targets)
    """

    def __init__(self):
        super(RMSPELoss, self).__init__()

    def forward(self, doa_predictions: torch.Tensor, doa: torch.Tensor):
        """
        Compute the RMSPE loss between the predictions and target values.
        The forward method takes two input tensors: doa_predictions and doa,
        and possibly distance_predictions and distance.
        The predicted values and target values are expected to be in radians for the DOA values.
        The method iterates over the batch dimension and calculates the RMSPE loss for each sample in the batch.
        It utilizes the permute_prediction function to generate all possible permutations of the predicted values
        to consider all possible alignments. For each permutation, it calculates the error between the prediction
        and target values, applies modulo pi to ensure the error is within the range [-pi/2, pi/2], and then calculates the RMSE.
        The minimum RMSE value among all permutations is selected for each sample,
         including the RMSE for the distance values with the same permutation.
        Finally, the method averged the RMSE values for all samples in the batch and returns the result as the computed loss.

        Args:
            doa_predictions (torch.Tensor): Predicted values tensor of shape (batch_size, num_predictions).
            doa (torch.Tensor): Target values tensor of shape (batch_size, num_targets).
            distance_predictions (torch.Tensor): Predicted values tensor of shape (batch_size, num_predictions).
            The default value is None.
            distance (torch.Tensor): Target values tensor of shape (batch_size, num_targets).The default value is None.


        Returns:
            torch.Tensor: The computed RMSPE loss.

        Raises:
            None
        """
        # Calculate RMSPE loss for only DOA
        num_sources = doa_predictions.shape[1]
        perm = list(permutations(range(num_sources), num_sources))
        num_of_perm = len(perm)

        err_angle = (doa_predictions[:, perm] - torch.tile(doa[:, None, :], (1, num_of_perm, 1)).to(torch.float32))
        # Calculate error with modulo pi in the range [-pi/2, pi/2]
        err_angle += torch.pi / 2
        err_angle %= torch.pi
        err_angle -= torch.pi / 2
        rmspe_angle = np.sqrt(1 / num_sources) * torch.linalg.norm(err_angle, dim=-1)

        rmspe, _ = torch.min(rmspe_angle, dim=-1)
        result = torch.sum(rmspe)
        # result = torch.mean(rmspe)

        return result

    def inference_unsumed(self, doa_predictions: torch.Tensor, doa: torch.Tensor):
        """
        Compute the RMSPE loss between the predictions and target values.
        The forward method takes two input tensors: doa_predictions and doa,
        and possibly distance_predictions and distance.
        The predicted values and target values are expected to be in radians for the DOA values.
        The method iterates over the batch dimension and calculates the RMSPE loss for each sample in the batch.
        It utilizes the permute_prediction function to generate all possible permutations of the predicted values
        to consider all possible alignments. For each permutation, it calculates the error between the prediction
        and target values, applies modulo pi to ensure the error is within the range [-pi/2, pi/2], and then calculates the RMSE.
        The minimum RMSE value among all permutations is selected for each sample,
         including the RMSE for the distance values with the same permutation.
        Finally, the method averged the RMSE values for all samples in the batch and returns the result as the computed loss.

        Args:
            doa_predictions (torch.Tensor): Predicted values tensor of shape (batch_size, num_predictions).
            doa (torch.Tensor): Target values tensor of shape (batch_size, num_targets).
            distance_predictions (torch.Tensor): Predicted values tensor of shape (batch_size, num_predictions).
            The default value is None.
            distance (torch.Tensor): Target values tensor of shape (batch_size, num_targets).The default value is None.


        Returns:
            torch.Tensor: The computed RMSPE loss.

        Raises:
            None
        """
        # Calculate RMSPE loss for only DOA
        num_sources = doa_predictions.shape[1]
        perm = list(permutations(range(num_sources), num_sources))
        num_of_perm = len(perm)

        err_angle = (doa_predictions[:, perm] - torch.tile(doa[:, None, :], (1, num_of_perm, 1)).to(torch.float32))
        # Calculate error with modulo pi in the range [-pi/2, pi/2]
        err_angle += torch.pi / 2
        err_angle %= torch.pi
        err_angle -= torch.pi / 2
        rmspe_angle = np.sqrt(1 / num_sources) * torch.linalg.norm(err_angle, dim=-1)

        rmspe, _ = torch.min(rmspe_angle, dim=-1)

        return rmspe
    
def nanstd(x, dim=None, keepdim=False):
    # Calculate the mean ignoring NaNs
    mean = torch.nanmean(x, dim=dim, keepdim=True)
    
    # Calculate squared deviations
    squared_deviations = (x - mean) ** 2
    
    # Replace NaNs with zeros in squared deviations
    squared_deviations = torch.where(torch.isnan(squared_deviations), 
                                     torch.zeros_like(squared_deviations), 
                                     squared_deviations)
    
    # Count non-NaN elements
    n = torch.sum(~torch.isnan(x), dim=dim, keepdim=True)
    
    # Calculate variance
    variance = torch.sum(squared_deviations, dim=dim, keepdim=keepdim) / (n - 1)
    
    # Return standard deviation
    return torch.sqrt(variance)
    
class CVLoss(nn.Module): #not really CV but JI in reality
    def __init__(self):
        super(CVLoss, self).__init__()
    
    def forward(self,masked_spectrum):
        #Compute cv on each source nanmean and nanstd for the preprocessing
        cv = torch.std(masked_spectrum,dim=1)/torch.mean(masked_spectrum,dim=1)
        # cv = nanstd(masked_spectrum,dim=1)/torch.nanmean(masked_spectrum,dim=1)

        jain_index = (1/(1+cv**2))

        return torch.mean(torch.sum(jain_index,dim=1))
        # return torch.mean(torch.nansum(jain_index,dim=1))

class preprocess_masked_data_center(nn.Module):
    def __init__(self,nb_ang_vals:int):
        super(preprocess_masked_data_center, self).__init__()

        self.nb_ang_vals = nb_ang_vals

    def forward(self, masked_peaks:torch.Tensor, masked_spectrum:torch.Tensor):
        #Check if the peaks are in the center
        keep_low = self.nb_ang_vals//2-self.nb_ang_vals//3
        keep_high = self.nb_ang_vals//2+self.nb_ang_vals//3

        keep_idx = (masked_peaks >= keep_low) & (masked_peaks <= keep_high)
        proc_masked_spectrum = torch.where(keep_idx, masked_spectrum, torch.tensor(float('nan')))

        return proc_masked_spectrum

class PeakMaximizer(nn.Module):
    def __init__(self):
        super(PeakMaximizer, self).__init__()

    def forward(self, peaks:torch.Tensor):
        #Sum the peaks
        peaks_sum = torch.sum(peaks.to(torch.float),dim=1)

        #Mean
        peaks_mean = torch.mean(peaks_sum)

        #Maximize the peaks
        return -peaks_mean

class Training():
    def __init__(self,
                 training_params:dict,
                 datamanager:DataManager,
                 pt_dir:Optional[str] = None,
                 seed:Optional[int] = 0):
        
        self.training_params = training_params
        self.datamanager = datamanager

        #Fix the seeds
        np.random.seed(seed)
        torch.manual_seed(seed)
        torch.cuda.manual_seed(seed)
        torch.backends.cudnn.deterministic = True
        torch.backends.cudnn.benchmark = False

        #Model
        self.str_nn = training_params['str_nn']
        self.plot_str_nn = training_params['plot_str_nn']
        self.model_params = training_params['model_params']

        self.loss_fn_inference = RMSPELoss()

        #Create save folders
        self.tb = True
        self.exp_name = training_params['exp_name']
        self.proj_name = training_params['proj_name']
        self.pt_dir = pt_dir

        if self.pt_dir is None:
            if self.tb:
                self.datetime = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
                self.tb_dir = f"{diff_dir}/paper_experiments/nn_training/.tb_dir/{self.exp_name}/{self.datetime}"

                #Create save directory
                os.makedirs(self.tb_dir, exist_ok=True)
                self.net_writer = SummaryWriter(log_dir=self.tb_dir+'/')

        self.save_dir = training_params['save_dir']
        os.makedirs(self.save_dir, exist_ok=True)

        #Load dataloaders
        self.train_loader = self.datamanager.train_loader
        self.test_loader = self.datamanager.test_loader

        #Get useful values
        self.epochs = training_params['epochs']
        self.batch_size = training_params['batch_size']
        self.lr = training_params['lr']
        self.log_int = training_params['log_int']

        self.system_model = self.datamanager.system_model

        #Load model
        self.net = getattr(models,self.str_nn)(self.system_model,self.model_params).to(device)

        if self.pt_dir is not None:
            self.net.load_state_dict(torch.load(self.pt_dir+f'{self.plot_str_nn}.pt'))

        #Count parameters
        print(f'{self.plot_str_nn}: {sum((p.numel()*2 if p.requires_grad and p.is_complex() else p.numel() if p.requires_grad and p.isreal else 0) for p in self.net.parameters())} params')

        self.optimizer = torch.optim.Adam(self.net.parameters(), lr=self.lr)

    def train_supervised(self,verbose:Optional[bool]=True):

        if self.plot_str_nn.endswith('_unsupervised'):
            raise ValueError('Model is not supervised')
        
        self.loss_fn = RMSPELoss()

        print(f'Train net: {self.plot_str_nn}')

        self.loss_test_list = []
        self.loss_train_list = []

        log_int = self.log_int

        #Epoch loop
        for epoch in range(self.epochs):
            #Batch loop
            for batch_idx, (X_train,doa_train) in enumerate(self.train_loader):
                # #First inference
                if batch_idx == 0 and epoch == 0:
                    with torch.no_grad():
                        #Create tensors to store results
                        gt_doa = torch.zeros(len(self.test_loader.dataset),self.system_model.nb_src,device=device)
                        est_doa = torch.zeros(len(self.test_loader.dataset),self.system_model.nb_src,device=device)
                        
                        #Loop over test data
                        for batch_test_idx, (X_test, doa_test) in enumerate(self.test_loader):
                            #Push to GPU
                            X_test, doa_test = X_test.to(device), doa_test.to(device)

                            #Inference
                            est_doa_test = self.net(X_test)

                            #Store results
                            if (batch_test_idx+1)*self.test_loader.batch_size < len(self.test_loader.dataset):
                                gt_doa[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size] = doa_test
                                est_doa[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size] = est_doa_test
                            else:
                                gt_doa[batch_test_idx*self.test_loader.batch_size:] = doa_test
                                est_doa[batch_test_idx*self.test_loader.batch_size:] = est_doa_test

                        #Test loss
                        loss_test = self.loss_fn(est_doa,gt_doa)
                        self.loss_test_list.append(loss_test.item())

                        #Tensorboard
                        self.net_writer.add_scalar('Loss/test',loss_test,0)

                        # self.net_writer.add_graph(self.net, X_test)
                        # self.net_writer.close()

                        if verbose:
                            print(f'Epoch: {epoch}, Test loss: {loss_test.item()}')

                else:
                    #Push to GPU
                    X_train, doa_train = X_train.to(device), doa_train.to(device)

                    #Gradient reset
                    self.optimizer.zero_grad()

                    #Forward
                    est_doa_train = self.net(X_train)

                    #Loss
                    loss_train = self.loss_fn(est_doa_train,doa_train)
                    self.loss_train_list.append(loss_train.item())

                    #Backward
                    loss_train.backward()
                    # loss_train.backward(retain_graph=True)

                    #Update
                    self.optimizer.step()

                    #Normalize gains
                    if self.plot_str_nn != 'SubspaceNet':
                        self.net.array_gains.data = self.net.array_gains/torch.sqrt(torch.sum(torch.abs(self.net.array_gains)**2,dim=0))

                    #Write to tensorboard
                    self.net_writer.add_scalar('Loss/train',loss_train,epoch*len(self.train_loader)+batch_idx)

                if batch_idx % log_int == 0 and (not(epoch == 0) or not(batch_idx == 0)):
                    #Inference
                    with torch.no_grad():
                        #Create tensors to store results
                        gt_doa = torch.zeros(len(self.test_loader.dataset),self.system_model.nb_src,device=device)
                        est_doa = torch.zeros(len(self.test_loader.dataset),self.system_model.nb_src,device=device)

                        #Loop over test data
                        for batch_test_idx, (X_test, doa_test) in enumerate(self.test_loader):
                            #Push to GPU
                            X_test, doa_test = X_test.to(device), doa_test.to(device)

                            #Inference
                            est_doa_test = self.net(X_test)

                            #Store results
                            if (batch_test_idx+1)*self.test_loader.batch_size < len(self.test_loader.dataset):
                                gt_doa[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size] = doa_test
                                est_doa[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size] = est_doa_test
                            else:
                                gt_doa[batch_test_idx*self.test_loader.batch_size:] = doa_test
                                est_doa[batch_test_idx*self.test_loader.batch_size:] = est_doa_test

                        #Test loss
                        loss_test = self.loss_fn(est_doa,gt_doa)
                        self.loss_test_list.append(loss_test.item())

                        #Tensorboard
                        self.net_writer.add_scalar('Loss/test',loss_test,epoch*len(self.train_loader)+batch_idx)

                        if verbose:
                            print(f'Epoch: {epoch}, Test loss: {loss_test.item()}')

        if self.plot_str_nn != 'SubspaceNet':
            #Normalize learned gains
            self.net.array_gains.data = self.net.array_gains/torch.sqrt(torch.sum(torch.abs(self.net.array_gains)**2,dim=0))

    def train_supervised_peaks(self,verbose:Optional[bool]=True):
        
        if self.plot_str_nn != 'diffMUSIC_supervised_peaks':
            raise ValueError('Wrong model')
        
        self.loss_fn = PeakMaximizer()

        print(f'Train net: {self.plot_str_nn}')

        self.loss_test_list = []
        self.loss_train_list = []

        log_int = self.log_int

        #Epoch loop
        for epoch in range(self.epochs):
            #Batch loop
            for batch_idx, (X_train,doa_train) in enumerate(self.train_loader):
                # #First inference
                if batch_idx == 0 and epoch == 0:
                    with torch.no_grad():
                        #Create tensors to store results
                        est_peaks = torch.zeros(len(self.test_loader.dataset),self.system_model.nb_src,device=device)
                        
                        #Loop over test data
                        for batch_test_idx, (X_test, doa_test) in enumerate(self.test_loader):
                            #Push to GPU
                            X_test, doa_test = X_test.to(device), doa_test.to(device)

                            #Inference
                            est_peaks_test = self.net(X_test,doa_test)

                            #Store results
                            if (batch_test_idx+1)*self.test_loader.batch_size < len(self.test_loader.dataset):
                                est_peaks[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size] = est_peaks_test
                            else:
                                est_peaks[batch_test_idx*self.test_loader.batch_size:] = est_peaks_test

                        #Test loss
                        loss_test = self.loss_fn(est_peaks_test)
                        self.loss_test_list.append(loss_test.item())

                        #Tensorboard
                        self.net_writer.add_scalar('Loss/test',loss_test,0)

                        # self.net_writer.add_graph(self.net, X_test)
                        # self.net_writer.close()

                        if verbose:
                            print(f'Epoch: {epoch}, Test loss: {loss_test.item()}')

                else:
                    #Push to GPU
                    X_train, doa_train = X_train.to(device), doa_train.to(device)

                    #Gradient reset
                    self.optimizer.zero_grad()

                    #Forward
                    est_peaks_train = self.net(X_train,doa_train)

                    #Loss
                    loss_train = self.loss_fn(est_peaks_train)
                    self.loss_train_list.append(loss_train.item())

                    #Backward
                    loss_train.backward()
                    # loss_train.backward(retain_graph=True)

                    #Update
                    self.optimizer.step()

                    #Normalize gains
                    self.net.array_gains.data = self.net.array_gains/torch.sqrt(torch.sum(torch.abs(self.net.array_gains)**2,dim=0))

                    #Write to tensorboard
                    self.net_writer.add_scalar('Loss/train',loss_train,epoch*len(self.train_loader)+batch_idx)

                if batch_idx % log_int == 0 and (not(epoch == 0) or not(batch_idx == 0)):
                    #Inference
                    with torch.no_grad():
                        #Create tensors to store results
                        est_peaks = torch.zeros(len(self.test_loader.dataset),self.system_model.nb_src,device=device)

                        #Loop over test data
                        for batch_test_idx, (X_test, doa_test) in enumerate(self.test_loader):
                            #Push to GPU
                            X_test, doa_test = X_test.to(device), doa_test.to(device)

                            #Inference
                            est_peaks_test = self.net(X_test,doa_test)

                            #Store results
                            if (batch_test_idx+1)*self.test_loader.batch_size < len(self.test_loader.dataset):
                                est_peaks[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size] = est_peaks_test
                            else:
                                est_peaks[batch_test_idx*self.test_loader.batch_size:] = est_peaks_test

                        #Test loss
                        loss_test = self.loss_fn(est_peaks)
                        self.loss_test_list.append(loss_test.item())

                        #Tensorboard
                        self.net_writer.add_scalar('Loss/test',loss_test,epoch*len(self.train_loader)+batch_idx)

                        if verbose:
                            print(f'Epoch: {epoch}, Test loss: {loss_test.item()}')

        if self.plot_str_nn != 'SubspaceNet':
            #Normalize learned gains
            self.net.array_gains.data = self.net.array_gains/torch.sqrt(torch.sum(torch.abs(self.net.array_gains)**2,dim=0))

        #Define classical diffMUSIC for inference
        learned_gains = self.net.array_gains
        learned_locs = self.net.array_locs

        del self.net

        self.net = models.diffMUSIC(self.system_model,self.model_params).to(device)
        #Update learned gains and locs
        self.net.array_gains.data = learned_gains
        self.net.array_locs.data = learned_locs


    def train_unsupervised_cv(self,verbose:Optional[bool]=True):

        self.loss_fn = CVLoss()
        self.peak_proc = preprocess_masked_data_center(self.net.angles.shape[0])

        if not self.plot_str_nn.endswith('_unsupervised_cv'):
            raise ValueError('Wrong model')

        print(f'Train net: {self.plot_str_nn}')

        self.loss_test_list = []
        self.loss_train_list = []

        log_int = self.log_int

        #Epoch loop
        for epoch in range(self.epochs):
            #Batch loop
            for batch_idx, (X_train, _) in enumerate(self.train_loader):
                # #First inference
                if batch_idx == 0 and epoch == 0:
                    with torch.no_grad():
                        #Create tensors to store results
                        masked_spectrum_test = torch.zeros(len(self.test_loader.dataset),self.model_params['window_size']+1,self.system_model.nb_src,device=device)
                        #Loop over test data
                        for batch_test_idx, (X_test, _) in enumerate(self.test_loader):
                            #Push to GPU
                            X_test = X_test.to(device)

                            #Inference
                            masked_spectrum_test_batch, masked_peaks_test_batch = self.net(X_test)
                            # masked_spectrum_test_batch = self.peak_proc(masked_peaks_test_batch,masked_spectrum_test_batch)

                            #Store results
                            if (batch_test_idx+1)*self.test_loader.batch_size < len(self.test_loader.dataset):
                                masked_spectrum_test[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size,...] = masked_spectrum_test_batch
                            else:
                                masked_spectrum_test[batch_test_idx*self.test_loader.batch_size:,...] = masked_spectrum_test_batch

                        #Test loss
                        loss_test = self.loss_fn(masked_spectrum_test)
                        self.loss_test_list.append(loss_test.item())

                        #Tensorboard
                        self.net_writer.add_scalar('Loss/test',(loss_test),0)

                        # self.net_writer.add_graph(self.net, X_test)
                        # self.net_writer.close()

                        if verbose:
                            print(f'Epoch: {epoch}, Test loss: {loss_test.item()}')

                else:
                    #Push to GPU
                    X_train = X_train.to(device)

                    #Gradient reset
                    self.optimizer.zero_grad()

                    #Forward
                    masked_spectrum, masked_peaks = self.net(X_train)
                    # masked_spectrum = self.peak_proc(masked_peaks,masked_spectrum)

                    #Loss
                    loss_train = self.loss_fn(masked_spectrum)
                    self.loss_train_list.append(loss_train.item())

                    #Backward
                    loss_train.backward()
                    # loss_train.backward(retain_graph=True)

                    if self.plot_str_nn != 'SubspaceNet':
                        #Normalize learned gains
                        self.net.array_gains.data = self.net.array_gains/torch.sqrt(torch.sum(torch.abs(self.net.array_gains)**2,dim=0))

                    #Update
                    self.optimizer.step()

                    #Write to tensorboard
                    self.net_writer.add_scalar('Loss/train',loss_train,epoch*len(self.train_loader)+batch_idx)

                if batch_idx % log_int == 0 and (not(epoch == 0) or not(batch_idx == 0)):
                    #Inference
                    with torch.no_grad():
                        #Create tensors to store results
                        masked_spectrum_test = torch.zeros(len(self.test_loader.dataset),self.model_params['window_size']+1,self.system_model.nb_src,device=device)

                        #Loop over test data
                        for batch_test_idx, (X_test, _) in enumerate(self.test_loader):
                            #Push to GPU
                            X_test = X_test.to(device)

                            #Inference
                            masked_spectrum_test_batch, masked_peaks_test_batch = self.net(X_test)
                            # masked_spectrum_test_batch = self.peak_proc(masked_peaks_test_batch,masked_spectrum_test_batch)

                            #Store results
                            if (batch_test_idx+1)*self.test_loader.batch_size < len(self.test_loader.dataset):
                                masked_spectrum_test[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size,...] = masked_spectrum_test_batch
                            else:
                                masked_spectrum_test[batch_test_idx*self.test_loader.batch_size:,...] = masked_spectrum_test_batch

                        #Test loss
                        loss_test = self.loss_fn(masked_spectrum_test)
                        self.loss_test_list.append(loss_test.item())

                        #Tensorboard
                        self.net_writer.add_scalar('Loss/test',loss_test,epoch*len(self.train_loader)+batch_idx)

                        if verbose:
                            print(f'Epoch: {epoch}, Test loss: {loss_test.item()}')

        if self.plot_str_nn != 'SubspaceNet':
            #Normalize learned gains
            self.net.array_gains.data = self.net.array_gains/torch.sqrt(torch.sum(torch.abs(self.net.array_gains)**2,dim=0))
            

    def train_unsupervised_peaks(self,verbose:Optional[bool]=True):

        self.loss_fn = PeakMaximizer()

        if not self.plot_str_nn.endswith('_unsupervised_peaks'):
            raise ValueError('Wrong model')

        print(f'Train net: {self.plot_str_nn}')

        self.loss_test_list = []
        self.loss_train_list = []

        log_int = self.log_int

        #Epoch loop
        for epoch in range(self.epochs):
            #Batch loop
            for batch_idx, (X_train, _) in enumerate(self.train_loader):
                # #First inference
                if batch_idx == 0 and epoch == 0:
                    with torch.no_grad():
                        #Create tensors to store results
                        peaks_test = torch.zeros(len(self.test_loader.dataset),self.system_model.nb_src,device=device)
                        #Loop over test data
                        for batch_test_idx, (X_test, _) in enumerate(self.test_loader):
                            #Push to GPU
                            X_test = X_test.to(device)

                            #Inference
                            peaks_test_batch = self.net(X_test)

                            #Store results
                            if (batch_test_idx+1)*self.test_loader.batch_size < len(self.test_loader.dataset):
                                peaks_test[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size,...] = peaks_test_batch
                            else:
                                peaks_test[batch_test_idx*self.test_loader.batch_size:,...] = peaks_test_batch

                        #Test loss
                        loss_test = self.loss_fn(peaks_test)
                        self.loss_test_list.append(loss_test.item())

                        #Tensorboard
                        self.net_writer.add_scalar('Loss/test',(loss_test),0)

                        # self.net_writer.add_graph(self.net, X_test)
                        # self.net_writer.close()

                        if verbose:
                            print(f'Epoch: {epoch}, Test loss: {loss_test.item()}')

                else:
                    #Push to GPU
                    X_train = X_train.to(device)

                    #Gradient reset
                    self.optimizer.zero_grad()

                    #Forward
                    peaks = self.net(X_train)
                    # masked_spectrum = self.peak_proc(masked_peaks,masked_spectrum)

                    #Loss
                    loss_train = self.loss_fn(peaks)
                    self.loss_train_list.append(loss_train.item())

                    #Backward
                    loss_train.backward()
                    # loss_train.backward(retain_graph=True)

                    if self.plot_str_nn != 'SubspaceNet':
                        #Normalize learned gains
                        self.net.array_gains.data = self.net.array_gains/torch.sqrt(torch.sum(torch.abs(self.net.array_gains)**2,dim=0))

                    #Update
                    self.optimizer.step()

                    #Write to tensorboard
                    self.net_writer.add_scalar('Loss/train',loss_train,epoch*len(self.train_loader)+batch_idx)

                if batch_idx % log_int == 0 and (not(epoch == 0) or not(batch_idx == 0)):
                    #Inference
                    with torch.no_grad():
                        #Create tensors to store results
                        peaks_test = torch.zeros(len(self.test_loader.dataset),self.system_model.nb_src,device=device)

                        #Loop over test data
                        for batch_test_idx, (X_test, _) in enumerate(self.test_loader):
                            #Push to GPU
                            X_test = X_test.to(device)

                            #Inference
                            peaks_test_batch = self.net(X_test)
                            # masked_spectrum_test_batch = self.peak_proc(masked_peaks_test_batch,masked_spectrum_test_batch)

                            #Store results
                            if (batch_test_idx+1)*self.test_loader.batch_size < len(self.test_loader.dataset):
                                peaks_test[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size,...] = peaks_test_batch
                            else:
                                peaks_test[batch_test_idx*self.test_loader.batch_size:,...] = peaks_test_batch

                        #Test loss
                        loss_test = self.loss_fn(peaks_test)
                        self.loss_test_list.append(loss_test.item())

                        #Tensorboard
                        self.net_writer.add_scalar('Loss/test',loss_test,epoch*len(self.train_loader)+batch_idx)

                        if verbose:
                            print(f'Epoch: {epoch}, Test loss: {loss_test.item()}')
        
        if self.plot_str_nn != 'SubspaceNet':
            #Normalize learned gains
            self.net.array_gains.data = self.net.array_gains/torch.sqrt(torch.sum(torch.abs(self.net.array_gains)**2,dim=0))

    def post_proc(self):
        
        #Compute gain error
        nmse_gain_learned = np.mean(np.abs(self.net.array_gains.detach().cpu().numpy()-self.system_model.array_gains_physical)**2)/np.mean(np.abs(self.system_model.array_gains_physical)**2)

        #Compute location error
        nmse_loc_learned = np.mean(np.abs(self.net.array_locs.detach().cpu().numpy()[:,1]-self.system_model.array_physical[:,1])**2)/np.mean(np.abs(self.system_model.array_physical)**2)

        print(f'### Learned gains ### -> NMSE: {nmse_gain_learned:.3f}')
        print(f'### Learned locs ### -> NMSE: {nmse_loc_learned:.3f}')

        print('####### Inference with trained model + MUSIC (nominal + physical) #######')
        #Inference over all test data
        with torch.no_grad():
            #Create tensors to store results
            gt_doa = torch.zeros(len(self.test_loader.dataset),self.system_model.nb_src,device=device)
            est_doa = torch.zeros(len(self.test_loader.dataset),self.system_model.nb_src,device=device)

            est_doa_MUSIC_nominal = torch.zeros(len(self.test_loader.dataset),self.system_model.nb_src,device=device)
            est_doa_MUSIC_physical = torch.zeros(len(self.test_loader.dataset),self.system_model.nb_src,device=device)
            est_doa_MUSIC_learned = torch.zeros(len(self.test_loader.dataset),self.system_model.nb_src,device=device)
            est_doa_diffMUSIC_physical = torch.zeros(len(self.test_loader.dataset),self.system_model.nb_src,device=device)

            MUSIC = models_sp.MUSIC_tensor(self.system_model)

            #diff MUSIC for convex combination with physical array
            mod_system_model = copy.deepcopy(self.system_model)
            mod_system_model.array_spacing_imperf_type = 'nominal'
            mod_system_model.array_gain_imperf_type = 'nominal'

            diffMUSIC_physical = models.diffMUSIC(mod_system_model,self.model_params)
            diffMUSIC_physical.array_locs.data = torch.tensor(self.system_model.array_physical,device=device)
            diffMUSIC_physical.array_gains.data = torch.tensor(self.system_model.array_gains_physical,device=device).to(torch.cfloat)
            
            if 'unsupervised' in self.str_nn:
                diffMUSIC_physical.window_size = self.model_params['window_size_inference']

            #Loop over test data
            for batch_test_idx, (X_test, doa_test) in enumerate(self.test_loader):
                #Push to GPU
                X_test, doa_test = X_test.to(device), doa_test.to(device)

                #Inference
                est_doa_test = self.net.forward_inference(X_test)
                est_doa_diff_MUSIC_physical_test = diffMUSIC_physical.forward_inference(X_test)

                #MUSIC
                est_doa_MUSIC_nominal_batch = MUSIC.get_doa(X_test.to(torch.cfloat),array_type='nominal')
                est_doa_MUSIC_physical_batch = MUSIC.get_doa(X_test.to(torch.cfloat),array_type='physical')
                est_doa_MUSIC_learned_batch = MUSIC.get_doa(X_test.to(torch.cfloat),array_type='learned',array_locs=self.net.array_locs,array_gains=self.net.array_gains)

                #Store results
                if (batch_test_idx+1)*self.test_loader.batch_size < len(self.test_loader.dataset):
                    gt_doa[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size] = doa_test
                    est_doa[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size] = est_doa_test
                    est_doa_diffMUSIC_physical[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size] = est_doa_diff_MUSIC_physical_test
                    est_doa_MUSIC_nominal[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size] = est_doa_MUSIC_nominal_batch
                    est_doa_MUSIC_physical[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size] = est_doa_MUSIC_physical_batch
                    est_doa_MUSIC_learned[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size] = est_doa_MUSIC_learned_batch
                else:
                    gt_doa[batch_test_idx*self.test_loader.batch_size:] = doa_test
                    est_doa[batch_test_idx*self.test_loader.batch_size:] = est_doa_test
                    est_doa_diffMUSIC_physical[batch_test_idx*self.test_loader.batch_size:] = est_doa_diff_MUSIC_physical_test
                    est_doa_MUSIC_nominal[batch_test_idx*self.test_loader.batch_size:] = est_doa_MUSIC_nominal_batch
                    est_doa_MUSIC_physical[batch_test_idx*self.test_loader.batch_size:] = est_doa_MUSIC_physical_batch
                    est_doa_MUSIC_learned[batch_test_idx*self.test_loader.batch_size:] = est_doa_MUSIC_learned_batch

            #Test loss
            loss_test = self.loss_fn_inference(est_doa,gt_doa)
            rmpse = (1/gt_doa.shape[0])*loss_test

            loss_test_diffMUSIC_physical = self.loss_fn_inference(est_doa_diffMUSIC_physical,gt_doa)
            rmpse_diffMUSIC_physical = (1/gt_doa.shape[0])*loss_test_diffMUSIC_physical

            loss_test_MUSIC_nominal = self.loss_fn_inference(est_doa_MUSIC_nominal,gt_doa)
            rmpse_MUSIC_nominal = (1/gt_doa.shape[0])*loss_test_MUSIC_nominal

            loss_test_MUSIC_physical = self.loss_fn_inference(est_doa_MUSIC_physical,gt_doa)
            rmpse_MUSIC_physical = (1/gt_doa.shape[0])*loss_test_MUSIC_physical

            loss_test_MUSIC_learned = self.loss_fn_inference(est_doa_MUSIC_learned,gt_doa)
            rmpse_MUSIC_learned = (1/gt_doa.shape[0])*loss_test_MUSIC_learned

            print(f'### MUSIC (nominal) ### -> RMSPE: {rmpse_MUSIC_nominal*180/np.pi:.5f} degs, {rmpse_MUSIC_nominal:.5f} rads')
            print(f'### MUSIC (physical) ### -> RMSPE: {rmpse_MUSIC_physical*180/np.pi:.5f} degs, {rmpse_MUSIC_physical:.5f} rads')
            print(f'### MUSIC (learned) ### -> RMSPE: {rmpse_MUSIC_learned*180/np.pi:.5f} degs, {rmpse_MUSIC_learned:.5f} rads')
            print(f'### diffMUSIC (learned) ### -> RMSPE: {rmpse*180/np.pi:.5f} degs, {rmpse:.5f} rads')
            print(f'### diffMUSIC (physical) ### -> RMSPE: {rmpse_diffMUSIC_physical*180/np.pi:.5f} degs, {rmpse_diffMUSIC_physical:.5f} rads')
            
            #Generate latex table
            file_loc = f'{self.save_dir}/results.txt'

            generic_latex_table.generate(metric_name_arr=np.array([r'RMSPE ($^\circ$)']),
                                         net_name_arr=np.array([r'MUSIC (nom.)',r'MUSIC (phys.)',r'MUSIC (learn.)',r'diffMUSIC (phys.)',r'diffMUSIC (learn.)']),
                                         metric_mat=np.array([[rmpse_MUSIC_nominal.cpu().numpy()*180/np.pi],[rmpse_MUSIC_physical.cpu().numpy()*180/np.pi],[rmpse_MUSIC_learned.cpu().numpy()*180/np.pi],[rmpse_diffMUSIC_physical.cpu().numpy()*180/np.pi],[rmpse.cpu().numpy()*180/np.pi]]).T,
                                         file_loc=file_loc,
                                         best_mode='min')

    def get_doas_post_training_viz(self):
        
        #Compute gain error
        nmse_gain_learned = np.mean(np.abs(self.net.array_gains.detach().cpu().numpy()-self.system_model.array_gains_physical)**2)/np.mean(np.abs(self.system_model.array_gains_physical)**2)

        #Compute location error
        nmse_loc_learned = np.mean(np.abs(self.net.array_locs.detach().cpu().numpy()[:,1]-self.system_model.array_physical[:,1])**2)/np.mean(np.abs(self.system_model.array_physical)**2)

        print(f'### Learned gains ### -> NMSE: {nmse_gain_learned:.3f}')
        print(f'### Learned locs ### -> NMSE: {nmse_loc_learned:.3f}')

        print('####### Inference with trained model + MUSIC (nominal + physical) #######')
        #Inference over all test data
        with torch.no_grad():
            #Create tensors to store results
            gt_doa = torch.zeros(len(self.test_loader.dataset),self.system_model.nb_src,device=device)
            est_doa = torch.zeros(len(self.test_loader.dataset),self.system_model.nb_src,device=device)

            est_doa_MUSIC_nominal = torch.zeros(len(self.test_loader.dataset),self.system_model.nb_src,device=device)
            est_doa_MUSIC_physical = torch.zeros(len(self.test_loader.dataset),self.system_model.nb_src,device=device)
            est_doa_MUSIC_learned = torch.zeros(len(self.test_loader.dataset),self.system_model.nb_src,device=device)
            est_doa_diffMUSIC_physical = torch.zeros(len(self.test_loader.dataset),self.system_model.nb_src,device=device)

            MUSIC = models_sp.MUSIC_tensor(self.system_model)

            #diff MUSIC for convex combination with physical array
            mod_system_model = copy.deepcopy(self.system_model)
            mod_system_model.array_spacing_imperf_type = 'nominal'
            mod_system_model.array_gain_imperf_type = 'nominal'

            diffMUSIC_physical = models.diffMUSIC(mod_system_model,self.model_params)
            diffMUSIC_physical.array_locs.data = torch.tensor(self.system_model.array_physical,device=device)
            diffMUSIC_physical.array_gains.data = torch.tensor(self.system_model.array_gains_physical,device=device).to(torch.cfloat)
            
            if 'unsupervised' in self.str_nn:
                diffMUSIC_physical.window_size = self.model_params['window_size_inference']

            #Loop over test data
            for batch_test_idx, (X_test, doa_test) in enumerate(self.test_loader):
                #Push to GPU
                X_test, doa_test = X_test.to(device), doa_test.to(device)

                #Inference
                est_doa_test = self.net.forward_inference(X_test)
                est_doa_diff_MUSIC_physical_test = diffMUSIC_physical.forward_inference(X_test)

                #MUSIC
                est_doa_MUSIC_nominal_batch = MUSIC.get_doa(X_test.to(torch.cfloat),array_type='nominal')
                est_doa_MUSIC_physical_batch = MUSIC.get_doa(X_test.to(torch.cfloat),array_type='physical')
                est_doa_MUSIC_learned_batch = MUSIC.get_doa(X_test.to(torch.cfloat),array_type='learned',array_locs=self.net.array_locs,array_gains=self.net.array_gains)

                #Store results
                if (batch_test_idx+1)*self.test_loader.batch_size < len(self.test_loader.dataset):
                    gt_doa[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size] = doa_test
                    est_doa[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size] = est_doa_test
                    est_doa_diffMUSIC_physical[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size] = est_doa_diff_MUSIC_physical_test
                    est_doa_MUSIC_nominal[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size] = est_doa_MUSIC_nominal_batch
                    est_doa_MUSIC_physical[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size] = est_doa_MUSIC_physical_batch
                    est_doa_MUSIC_learned[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size] = est_doa_MUSIC_learned_batch
                else:
                    gt_doa[batch_test_idx*self.test_loader.batch_size:] = doa_test
                    est_doa[batch_test_idx*self.test_loader.batch_size:] = est_doa_test
                    est_doa_diffMUSIC_physical[batch_test_idx*self.test_loader.batch_size:] = est_doa_diff_MUSIC_physical_test
                    est_doa_MUSIC_nominal[batch_test_idx*self.test_loader.batch_size:] = est_doa_MUSIC_nominal_batch
                    est_doa_MUSIC_physical[batch_test_idx*self.test_loader.batch_size:] = est_doa_MUSIC_physical_batch
                    est_doa_MUSIC_learned[batch_test_idx*self.test_loader.batch_size:] = est_doa_MUSIC_learned_batch

        return gt_doa, est_doa, est_doa_MUSIC_nominal, est_doa_MUSIC_physical, est_doa_MUSIC_learned, est_doa_diffMUSIC_physical

    def post_proc_SubspaceNet(self):

        print('####### Inference with trained model #######')
        #Inference over all test data
        with torch.no_grad():
            #Create tensors to store results
            gt_doa = torch.zeros(len(self.test_loader.dataset),self.system_model.nb_src,device=device)
            est_doa = torch.zeros(len(self.test_loader.dataset),self.system_model.nb_src,device=device)

            est_doa_MUSIC_nominal = torch.zeros(len(self.test_loader.dataset),self.system_model.nb_src,device=device)
            est_doa_MUSIC_physical = torch.zeros(len(self.test_loader.dataset),self.system_model.nb_src,device=device)
            est_doa_MUSIC_surrogate_cov = torch.zeros(len(self.test_loader.dataset),self.system_model.nb_src,device=device)

            MUSIC = models_sp.MUSIC_tensor(self.system_model)

            #Loop over test data
            for batch_test_idx, (X_test, doa_test) in enumerate(self.test_loader):
                #Push to GPU
                X_test, doa_test = X_test.to(device), doa_test.to(device)

                #Inference
                est_doa_test = self.net.forward_inference(X_test)
                surrogate_cov = self.net.get_surrogate_cov(X_test)

                #MUSIC
                est_doa_MUSIC_nominal_batch = MUSIC.get_doa(X=X_test.to(torch.cfloat),array_type='nominal')
                est_doa_MUSIC_physical_batch = MUSIC.get_doa(X=X_test.to(torch.cfloat),array_type='physical')
                est_doa_MUSIC_surrogate_cov_batch = MUSIC.get_doa(Rx=surrogate_cov.to(torch.cfloat),array_type='nominal')

                #Store results
                if (batch_test_idx+1)*self.test_loader.batch_size < len(self.test_loader.dataset):
                    gt_doa[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size] = doa_test
                    est_doa[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size] = est_doa_test
                    est_doa_MUSIC_nominal[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size] = est_doa_MUSIC_nominal_batch
                    est_doa_MUSIC_physical[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size] = est_doa_MUSIC_physical_batch
                    est_doa_MUSIC_surrogate_cov[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size] = est_doa_MUSIC_surrogate_cov_batch
                else:
                    gt_doa[batch_test_idx*self.test_loader.batch_size:] = doa_test
                    est_doa[batch_test_idx*self.test_loader.batch_size:] = est_doa_test
                    est_doa_MUSIC_nominal[batch_test_idx*self.test_loader.batch_size:] = est_doa_MUSIC_nominal_batch
                    est_doa_MUSIC_physical[batch_test_idx*self.test_loader.batch_size:] = est_doa_MUSIC_physical_batch
                    est_doa_MUSIC_surrogate_cov[batch_test_idx*self.test_loader.batch_size:] = est_doa_MUSIC_surrogate_cov_batch

            #Test loss
            loss_test = self.loss_fn_inference(est_doa,gt_doa)
            rmpse = (1/gt_doa.shape[0])*loss_test

            loss_test_MUSIC_nominal = self.loss_fn_inference(est_doa_MUSIC_nominal,gt_doa)
            rmpse_MUSIC_nominal = (1/gt_doa.shape[0])*loss_test_MUSIC_nominal

            loss_test_MUSIC_physical = self.loss_fn_inference(est_doa_MUSIC_physical,gt_doa)
            rmpse_MUSIC_physical = (1/gt_doa.shape[0])*loss_test_MUSIC_physical

            loss_test_MUSIC_surrogate_cov = self.loss_fn_inference(est_doa_MUSIC_surrogate_cov,gt_doa)
            rmpse_MUSIC_surrogate_cov = (1/gt_doa.shape[0])*loss_test_MUSIC_surrogate_cov

            print(f'### MUSIC (nominal) ### -> RMSPE: {rmpse_MUSIC_nominal*180/np.pi:.5f} degs, {rmpse_MUSIC_nominal:.5f} rads')
            print(f'### MUSIC (physical) ### -> RMSPE: {rmpse_MUSIC_physical*180/np.pi:.5f} degs, {rmpse_MUSIC_physical:.5f} rads')
            print(f'### SubspaceNet + RootMUSIC ### -> RMSPE: {rmpse*180/np.pi:.5f} degs, {rmpse:.5f} rads')
            print(f'### SubspaceNet + MUSIC ### -> RMSPE: {rmpse_MUSIC_surrogate_cov*180/np.pi:.5f} degs, {rmpse_MUSIC_surrogate_cov:.5f} rads')

    def get_doas_SubspaceNet(self):

        #Inference over all test data
        with torch.no_grad():
            #Create tensors to store results
            gt_doa = torch.zeros(len(self.test_loader.dataset),self.system_model.nb_src,device=device)
            est_doa = torch.zeros(len(self.test_loader.dataset),self.system_model.nb_src,device=device)

            est_doa_MUSIC_surrogate_cov = torch.zeros(len(self.test_loader.dataset),self.system_model.nb_src,device=device)

            MUSIC = models_sp.MUSIC_tensor(self.system_model)

            #Loop over test data
            for batch_test_idx, (X_test, doa_test) in enumerate(self.test_loader):
                #Push to GPU
                X_test, doa_test = X_test.to(device), doa_test.to(device)

                #Inference
                est_doa_test = self.net.forward_inference(X_test)
                surrogate_cov = self.net.get_surrogate_cov(X_test)

                #MUSIC
                est_doa_MUSIC_surrogate_cov_batch = MUSIC.get_doa(Rx=surrogate_cov.to(torch.cfloat),array_type='nominal')

                #Store results
                if (batch_test_idx+1)*self.test_loader.batch_size < len(self.test_loader.dataset):
                    gt_doa[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size] = doa_test
                    est_doa[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size] = est_doa_test

                    est_doa_MUSIC_surrogate_cov[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size] = est_doa_MUSIC_surrogate_cov_batch
                else:
                    gt_doa[batch_test_idx*self.test_loader.batch_size:] = doa_test
                    est_doa[batch_test_idx*self.test_loader.batch_size:] = est_doa_test
                    est_doa_MUSIC_surrogate_cov[batch_test_idx*self.test_loader.batch_size:] = est_doa_MUSIC_surrogate_cov_batch

        return gt_doa, est_doa, est_doa_MUSIC_surrogate_cov

    def post_proc_from_data(self,data_manager:DataManager):
        #Load data and save current for restoration after inference
        curr_test_loader = copy.deepcopy(self.test_loader)
        curr_nb_src = self.system_model.nb_src

        self.test_loader = data_manager.test_loader
        _,doa = next(iter(self.test_loader))
        self.system_model.nb_src = doa.shape[1]

        #Inference
        self.post_proc()

        self.plot_error_statistics()

        #Plot viz
        self.plot_spectrum(64)
        self.plot_spectrum(20)

        #Restore test loader
        del self.test_loader, self.system_model.nb_src
        self.test_loader = curr_test_loader
        self.system_model.nb_src = curr_nb_src

    def plot_arrays(self):
        nominal_array = self.system_model.array_nominal[:,1]
        physical_array = self.system_model.array_physical[:,1]
        learned_array = self.net.array_locs[:,1].detach().cpu().numpy()

        msize = 100

        fig, ax = plt.subplots(figsize=(10,4))

        for i in range(nominal_array.shape[0]):
            ax.vlines(nominal_array[i],-.1,.1,linestyles='dashed',colors='red',label='Nominal array' if i == 0 else None)
        
        ax.scatter(physical_array,np.zeros(len(physical_array)),s=msize,label='Physical array')
        # ax.scatter(nominal_array,np.zeros(len(nominal_array)),marker='p',s=5,label='Nominal array')
        ax.scatter(learned_array,np.zeros(len(learned_array)),marker='x',color='orange',s=msize,label='Learned array')

        ax.set_aspect('auto')
        ax.set_ylim(-.2,.2)
        ax.legend()

        ax.set_xticklabels([])
        ax.set_yticklabels([])
        ax.set_aspect('equal')
        ax.xaxis.set_ticks_position('none') 
        ax.yaxis.set_ticks_position('none')

        fig.savefig(f'{self.save_dir}/learned_array.pdf',dpi=800,bbox_inches='tight',transparent=True)
    
    def plot_gains(self):
        nominal_gains = self.system_model.array_gains_nominal
        physical_gains = self.system_model.array_gains_physical
        learned_gains = self.net.array_gains.detach().cpu().numpy()

        fig, ax = plt.subplots()
        ax.plot(np.abs(nominal_gains),label='Nominal gains')
        ax.plot(np.abs(physical_gains),'--',label='Physical gains')
        ax.plot(np.abs(learned_gains),label='Learned gains')

        ax.set_title('Gain response: amplitude')
        ax.set_xlabel('Antenna index')
        ax.set_ylabel('Amplitude')

        ax.legend()
        ax.grid()

        fig.savefig(f'{self.save_dir}/learned_gains_amplitude.pdf',dpi=800,bbox_inches='tight',transparent=True)

        fig, ax = plt.subplots()
        ax.plot(np.angle(nominal_gains),label='Nominal gains')
        ax.plot(np.angle(physical_gains),'--',label='Physical gains')
        ax.plot(np.angle(learned_gains),label='Learned gains')

        ax.set_title('Gain response: phase')
        ax.set_xlabel('Antenna index')
        ax.set_ylabel('Phase')

        ax.legend()
        ax.grid()

        fig.savefig(f'{self.save_dir}/learned_gains_phase.pdf',dpi=800,bbox_inches='tight',transparent=True)

        fig, ax = plt.subplots()
        
        ax.scatter(np.abs(nominal_gains),np.angle(nominal_gains),label='Nominal gains')
        ax.scatter(np.abs(physical_gains),np.angle(physical_gains),label='Physical gains')
        ax.scatter(np.abs(learned_gains),np.angle(learned_gains),marker='x',label='Learned gains')

        ax.set_title('Gain response')
        ax.set_xlabel('Real part')
        ax.set_ylabel('Imaginary part')

        ax.legend()
        ax.grid()

        fig.savefig(f'{self.save_dir}/learned_gains_complex.pdf',dpi=800,bbox_inches='tight',transparent=True)

    def combined_params_plot(self):
        lambda_freq = (3e8/self.system_model.freq)

        nominal_array = self.system_model.array_nominal[:,1]*(2/lambda_freq)
        physical_array = self.system_model.array_physical[:,1]*(2/lambda_freq)
        learned_array = self.net.array_locs[:,1].detach().cpu().numpy()*(2/lambda_freq)

        nominal_gains = self.system_model.array_gains_nominal
        phase_nominal_gains = np.angle(nominal_gains)

        physical_gains = self.system_model.array_gains_physical
        phase_physical_gains = np.angle(physical_gains)

        learned_gains = self.net.array_gains.detach().cpu().numpy()
        phase_learned_gains = np.angle(learned_gains)

        radius_factor = 1.5

        y_spacing = 2
        # y_spacing = 3

        fig, ax = plt.subplots()

        for i in range(nominal_gains.shape[0]):
            circle_nominal = plt.Circle((nominal_array[i],0),radius_factor*np.abs(nominal_gains[i]),fill=False,edgecolor='r',linestyle='-')
            circle_physical = plt.Circle((physical_array[i],y_spacing),radius_factor*np.abs(physical_gains[i]),fill=False,edgecolor='b',linestyle='-')
            circle_learned = plt.Circle((learned_array[i],2*y_spacing),radius_factor*np.abs(learned_gains[i]),fill=False,edgecolor='orange',linestyle='-')

            ax.scatter(nominal_array[i],0,marker='.',s=5,color='r')
            ax.scatter(physical_array[i],y_spacing,marker='.',s=5,color='b')
            ax.scatter(learned_array[i],2*y_spacing,marker='.',s=5,color='orange')

            #Add line for angle
            ax.plot([nominal_array[i],nominal_array[i]+radius_factor*np.abs(nominal_gains[i])*np.cos(phase_nominal_gains[i])],[0,radius_factor*np.abs(nominal_gains[i])*np.sin(phase_nominal_gains[i])],color='r',label='Nominal array' if i == 0 else None)
            ax.plot([physical_array[i],physical_array[i]+radius_factor*np.abs(physical_gains[i])*np.cos(phase_physical_gains[i])],[y_spacing,y_spacing+radius_factor*np.abs(physical_gains[i])*np.sin(phase_physical_gains[i])],color='b',label='Physical array' if i == 0 else None)
            ax.plot([learned_array[i],learned_array[i]+radius_factor*np.abs(learned_gains[i])*np.cos(phase_learned_gains[i])],[2*y_spacing,2*y_spacing+radius_factor*np.abs(learned_gains[i])*np.sin(phase_learned_gains[i])],color='orange',label='Learned array' if i == 0 else None)

            ax.add_patch(circle_nominal)
            ax.add_patch(circle_physical)
            ax.add_patch(circle_learned)

        # ax.grid()
        ax.set_xlabel(r'x [$\lambda/2$]')

        #Remove yticks
        ax.set_yticks([])

        # #Legend
        # handles, labels = ax.get_legend_handles_labels()

        # #Ref locations
        # x0 = nominal_array[-1]-3
        
        # y0 = 0
        # y1 = y_spacing
        # y2 = 2*y_spacing

        # y_shift = y_spacing/2

        # first_legend = ax.legend([handles[0]], [labels[0]], bbox_to_anchor = (x0,y0+y_shift), bbox_transform = ax.transData, loc='center')
        # ax.add_artist(first_legend)
        # second_legend = ax.legend([handles[1]], [labels[1]], bbox_to_anchor = (x0,y1+y_shift), bbox_transform = ax.transData, loc='center')
        # ax.add_artist(second_legend)
        # third_legend = ax.legend([handles[2]], [labels[2]], bbox_to_anchor = (x0,y2+y_shift), bbox_transform = ax.transData, loc='center')
        # ax.add_artist(third_legend)
        # ax.set_ylim(-1,2*y_spacing+y_shift+1)

        ax.legend(loc='upper center',ncols=3)
        ax.set_ylim(-1,2*y_spacing+2)

        ax.set_aspect('equal')

        fig.savefig(f'{self.save_dir}/combined_params.pdf',dpi=800,bbox_inches='tight',transparent=True)

    def plot_spectrum(self, id:int):
        with torch.no_grad():
            #Get first batch
            X, true_DoA = next(iter(self.test_loader))

            X = X[id,...].unsqueeze(0).to(device)
            true_DoA = true_DoA[id,...].unsqueeze(0).to(device)
            true_DoA = (true_DoA.cpu().numpy()*180/np.pi)[0,:]

            #Get MUSIC handler
            MUSIC = models_sp.MUSIC_tensor(self.system_model)

            spectrum_nominal, angles = MUSIC.get_spectrum(X,array_type='nominal')
            spectrum_physical, _ = MUSIC.get_spectrum(X,array_type='physical')
            spectrum_learned, _ = MUSIC.get_spectrum(X,array_type='learned',array_locs=self.net.array_locs,array_gains=self.net.array_gains)

            #Convert cpu degrees
            spectrum_nominal = spectrum_nominal.cpu().numpy()[0,:]
            spectrum_physical = spectrum_physical.cpu().numpy()[0,:]
            spectrum_learned = spectrum_learned.cpu().numpy()[0,:]

            angles = angles.cpu().numpy()*180/np.pi

            fig, ax = plt.subplots()

            # for i in range(true_DoA.shape[0]):
            #     ax.axvline(true_DoA[i],linestyle='--',lw=1.2,color='r',label='True DoA' if i==0 else None)

            for i in range(true_DoA.shape[0]):
                ax.scatter(true_DoA[i],0,marker='x',color='r',label='True DoA' if i==0 else None)

            ax.plot(angles, spectrum_nominal,label='Nominal')
            ax.plot(angles, spectrum_physical,label='Physical')
            ax.plot(angles, spectrum_learned,label='Learned')

            ax.set_xlabel('Angle (°)')
            ax.set_ylabel('MUSIC Spectrum')
            ax.grid()
            ax.legend(loc='upper left')

            fig.savefig(self.save_dir+f'/spectrum_{id}.pdf',dpi=800,bbox_inches='tight',transparent=True)

            # tikzplotlib_fix_ncols(fig)
            # tikzplotlib.save(self.save_dir+f'/spectrum_{id}.tex')

    def get_spectrum(self, id:int):
        with torch.no_grad():
            #Get first batch
            X, true_DoA = next(iter(self.test_loader))

            X = X[id,...].unsqueeze(0).to(device)
            true_DoA = true_DoA[id,...].unsqueeze(0).to(device)
            true_DoA = (true_DoA.cpu().numpy()*180/np.pi)[0,:]

            #Get MUSIC handler
            MUSIC = models_sp.MUSIC_tensor(self.system_model)

            spectrum_nominal, angles = MUSIC.get_spectrum(X,array_type='nominal')
            spectrum_physical, _ = MUSIC.get_spectrum(X,array_type='physical')
            spectrum_learned, _ = MUSIC.get_spectrum(X,array_type='learned',array_locs=self.net.array_locs,array_gains=self.net.array_gains)

            #Convert cpu degrees
            spectrum_nominal = spectrum_nominal.cpu().numpy()[0,:]
            spectrum_physical = spectrum_physical.cpu().numpy()[0,:]
            spectrum_learned = spectrum_learned.cpu().numpy()[0,:]

        return angles.cpu().numpy()*180/np.pi, true_DoA, spectrum_nominal, spectrum_physical, spectrum_learned
    
    def get_rmpse(self, id:int):
        with torch.no_grad():
            #Get first batch
            X, true_DoA = next(iter(self.test_loader))

            X = X[id,...].unsqueeze(0).to(device)
            true_DoA = true_DoA[id,...].unsqueeze(0).to(device)
            true_DoA = (true_DoA.cpu().numpy()*180/np.pi)[0,:]

            #Get MUSIC handler
            MUSIC = models_sp.MUSIC_tensor(self.system_model)

            #Gest DoAs
            est_angle_nominal = MUSIC.get_doa(X,array_type='nominal')
            est_angle_physical = MUSIC.get_doa(X,array_type='physical')
            est_angle_learned = MUSIC.get_doa(X,array_type='learned',array_locs=self.net.array_locs,array_gains=self.net.array_gains)

            #Get RMPSE
            true_DoA_tensor = torch.tensor(true_DoA[None,:],device=device)*torch.pi/180
            rmpse_nominal = (1/true_DoA.shape[0])*self.loss_fn_inference(est_angle_nominal,true_DoA_tensor)
            rmpse_physical = (1/true_DoA.shape[0])*self.loss_fn_inference(est_angle_physical,true_DoA_tensor)
            rmpse_learned = (1/true_DoA.shape[0])*self.loss_fn_inference(est_angle_learned,true_DoA_tensor)

        return rmpse_nominal.cpu().numpy()*180/np.pi, rmpse_physical.cpu().numpy()*180/np.pi, rmpse_learned.cpu().numpy()*180/np.pi

    def plot_spectrum_SubspaceNet(self, id:int):
        with torch.no_grad():

            if self.plot_str_nn != 'SubspaceNet':
                raise ValueError('Wrong model')

            #Get first batch
            X, true_DoA = next(iter(self.test_loader))

            X = X[id,...].unsqueeze(0).to(device)
            true_DoA = true_DoA[id,...].unsqueeze(0).to(device)
            true_DoA = (true_DoA.cpu().numpy()*180/np.pi)[0,:]

            #Infer the covariance matrix
            Rx_surrogate = self.net.get_surrogate_cov(X)

            #Get MUSIC handler
            MUSIC = models_sp.MUSIC_tensor(self.system_model)

            spectrum_nominal, angles = MUSIC.get_spectrum(X=X,array_type='nominal')
            spectrum_physical, _ = MUSIC.get_spectrum(X=X,array_type='physical')
            spectrum_subspacenet, _ = MUSIC.get_spectrum(Rx=Rx_surrogate,array_type='physical')

            #Convert cpu degrees
            spectrum_nominal = spectrum_nominal.cpu().numpy()[0,:]
            spectrum_physical = spectrum_physical.cpu().numpy()[0,:]
            spectrum_subspacenet = spectrum_subspacenet.cpu().numpy()[0,:]

            angles = angles.cpu().numpy()*180/np.pi

            fig, ax = plt.subplots()

            # for i in range(true_DoA.shape[0]):
            #     ax.axvline(true_DoA[i],linestyle='--',lw=1.2,color='r',label='True DoA' if i==0 else None)

            for i in range(true_DoA.shape[0]):
                ax.scatter(true_DoA[i],0,marker='x',color='r',label='True DoA' if i==0 else None)

            ax.plot(angles, spectrum_nominal, label='Nominal')
            ax.plot(angles, spectrum_physical, label='Physical')
            ax.plot(angles, spectrum_subspacenet, label='SubspaceNet')

            ax.set_xlabel('Angle (°)')
            ax.set_ylabel('MUSIC Spectrum')
            ax.grid()
            ax.legend(loc='upper left')

            fig.savefig(self.save_dir+f'/spectrum_subspacenet_{id}.pdf',dpi=800,bbox_inches='tight',transparent=True)

    def plot_AF(self):
        with torch.no_grad():
            #Get nominal/physical/learned values
            nominal_array = torch.tensor(self.system_model.array_nominal,device=device)
            physical_array = torch.tensor(self.system_model.array_physical,device=device)
            learned_array = self.net.array_locs

            nominal_gains = torch.tensor(self.system_model.array_gains_nominal,device=device)
            physical_gains = torch.tensor(self.system_model.array_gains_physical,device=device)
            learned_gains = self.net.array_gains

            plot_AF_gains(ant_locs_nominal=nominal_array,
                          ant_locs_physical=physical_array,
                          ant_locs_learned=learned_array,
                          gains_nominal=nominal_gains,
                          gains_physical=physical_gains,
                          gains_learned=learned_gains,
                          f0=self.system_model.freq,
                          save_dir=self.save_dir)

            plot_AF_steered(ant_locs_physical=physical_array,
                            gains_physical=physical_gains,
                            angle_steering=-60,
                            f0=self.system_model.freq,
                            save_dir=self.save_dir)
            
            plot_AF_steered(ant_locs_physical=physical_array,
                            gains_physical=physical_gains,
                            angle_steering=60,
                            f0=self.system_model.freq,
                            save_dir=self.save_dir)
            
    def plot_error_statistics(self):

        if not isinstance(self.loss_fn,RMSPELoss):
            local_loss_handler= RMSPELoss()
        else:
            local_loss_handler = self.loss_fn

        #Inference over all test data
        with torch.no_grad():
            #Create tensors to store results
            gt_doa = torch.zeros(len(self.test_loader.dataset),self.system_model.nb_src,device=device)
            est_doa = torch.zeros(len(self.test_loader.dataset),self.system_model.nb_src,device=device)

            est_doa_MUSIC_nominal = torch.zeros(len(self.test_loader.dataset),self.system_model.nb_src,device=device)
            est_doa_MUSIC_physical = torch.zeros(len(self.test_loader.dataset),self.system_model.nb_src,device=device)
            est_doa_MUSIC_learned = torch.zeros(len(self.test_loader.dataset),self.system_model.nb_src,device=device)
            est_doa_diffMUSIC_physical = torch.zeros(len(self.test_loader.dataset),self.system_model.nb_src,device=device)

            MUSIC = models_sp.MUSIC_tensor(self.system_model)

            #diff MUSIC for convex combination with physical array
            mod_system_model = copy.deepcopy(self.system_model)
            mod_system_model.array_spacing_imperf_type = 'nominal'
            mod_system_model.array_gain_imperf_type = 'nominal'

            diffMUSIC_physical = models.diffMUSIC(mod_system_model,self.model_params)
            diffMUSIC_physical.array_locs = torch.tensor(self.system_model.array_physical,device=device)
            diffMUSIC_physical.array_gains = torch.tensor(self.system_model.array_gains_physical,device=device).to(torch.cfloat)

            if 'unsupervised' in self.str_nn:
                diffMUSIC_physical.window_size = self.model_params['window_size_inference']

            #Loop over test data
            for batch_test_idx, (X_test, doa_test) in enumerate(self.test_loader):
                #Push to GPU
                X_test, doa_test = X_test.to(device), doa_test.to(device)

                #Inference
                est_doa_test = self.net.forward_inference(X_test)
                est_doa_diff_MUSIC_physical_test = diffMUSIC_physical.forward_inference(X_test)

                #MUSIC
                est_doa_MUSIC_nominal_batch = MUSIC.get_doa(X_test.to(torch.cfloat),array_type='nominal')
                est_doa_MUSIC_physical_batch = MUSIC.get_doa(X_test.to(torch.cfloat),array_type='physical')
                est_doa_MUSIC_learned_batch = MUSIC.get_doa(X_test.to(torch.cfloat),array_type='learned',array_locs=self.net.array_locs,array_gains=self.net.array_gains)

                #Store results
                if (batch_test_idx+1)*self.test_loader.batch_size < len(self.test_loader.dataset):
                    gt_doa[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size] = doa_test
                    est_doa[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size] = est_doa_test
                    est_doa_diffMUSIC_physical[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size] = est_doa_diff_MUSIC_physical_test
                    est_doa_MUSIC_nominal[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size] = est_doa_MUSIC_nominal_batch
                    est_doa_MUSIC_physical[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size] = est_doa_MUSIC_physical_batch
                    est_doa_MUSIC_learned[batch_test_idx*self.test_loader.batch_size:(batch_test_idx+1)*self.test_loader.batch_size] = est_doa_MUSIC_learned_batch
                else:
                    gt_doa[batch_test_idx*self.test_loader.batch_size:] = doa_test
                    est_doa[batch_test_idx*self.test_loader.batch_size:] = est_doa_test
                    est_doa_diffMUSIC_physical[batch_test_idx*self.test_loader.batch_size:] = est_doa_diff_MUSIC_physical_test
                    est_doa_MUSIC_nominal[batch_test_idx*self.test_loader.batch_size:] = est_doa_MUSIC_nominal_batch
                    est_doa_MUSIC_physical[batch_test_idx*self.test_loader.batch_size:] = est_doa_MUSIC_physical_batch
                    est_doa_MUSIC_learned[batch_test_idx*self.test_loader.batch_size:] = est_doa_MUSIC_learned_batch

        #Compute angle error
        angle_error_diffMUSIC = local_loss_handler.inference_unsumed(est_doa,gt_doa).detach().cpu().numpy()*180/np.pi
        angle_error_MUSIC_nominal = local_loss_handler.inference_unsumed(est_doa_MUSIC_nominal,gt_doa).detach().cpu().numpy()*180/np.pi
        angle_error_MUSIC_physical = local_loss_handler.inference_unsumed(est_doa_MUSIC_physical,gt_doa).detach().cpu().numpy()*180/np.pi
        angle_error_MUSIC_learned = local_loss_handler.inference_unsumed(est_doa_MUSIC_learned,gt_doa).detach().cpu().numpy()*180/np.pi
        angle_error_diffMUSIC_physical = local_loss_handler.inference_unsumed(est_doa_diffMUSIC_physical,gt_doa).detach().cpu().numpy()*180/np.pi

        error_arr = [angle_error_MUSIC_nominal,angle_error_MUSIC_physical,angle_error_MUSIC_learned,angle_error_diffMUSIC_physical,angle_error_diffMUSIC]
        label_arr = ['MUSIC (nominal)','MUSIC (physical)','MUSIC (learned)','diffMUSIC (physical)','diffMUSIC (learned)']

        #Print statistics
        print('##############################')
        print('### Angle error statistics ###')
        for i in range(len(error_arr)):
            print(f'### {label_arr[i]} ### -> Mean: {np.mean(error_arr[i]):.3f}, Median: {np.median(error_arr[i]):.3f}, Min: {np.min(error_arr[i]):.3f}, Max: {np.max(error_arr[i]):.3f}')
        print('##############################')

        #Generate box plot
        plot_box_plot(angle_error=error_arr,
                      caption=label_arr,
                      save_dir=self.save_dir,
                      str_title='with_nominal')
        
        error_arr = [angle_error_MUSIC_physical,angle_error_MUSIC_learned,angle_error_diffMUSIC_physical,angle_error_diffMUSIC]
        label_arr = ['MUSIC (physical)','MUSIC (learned)','diffMUSIC (physical)','diffMUSIC (learned)']

        #Generate box plot
        plot_box_plot(angle_error=error_arr,
                      caption=label_arr,
                      save_dir=self.save_dir,
                      str_title='wo_nominal')
        
        #Generate CDFs
        plot_cdf(angle_error=error_arr,
                 caption=label_arr,
                 save_dir=self.save_dir)

    def save(self, save_dir:str,opt_name:str):
        pt_dir = save_dir+'/'+self.exp_name+'/'+opt_name+'/'

        os.makedirs(pt_dir,exist_ok=True)

        #Save network
        torch.save(self.net.state_dict(),pt_dir+f'{self.plot_str_nn}.pt') 

        #Save params
        with open(pt_dir+'training_params.pkl','wb') as fh:
            pickle.dump(self.training_params, fh)

        with open(pt_dir+'data_manager.pkl','wb') as fh:
            pickle.dump(self.datamanager, fh)

# class Alternate(Training):
#     def __init__(self,
#                  training_params:dict,
#                  datamanager:DataManager,
#                  pt_dir:Optional[str] = None,
#                  seed:Optional[int] = 0):
        
#         #To avoid repetition in training_params
#         training_params['lr'] = training_params['lr_locs']
#         training_params['model_params']['window_size'] = training_params['model_params']['window_size_locs']
#         training_params['epochs'] = training_params['epochs_locs']

#         super(Alternate, self).__init__(training_params,datamanager,pt_dir,seed)

#         self.lr_locs = training_params['lr_locs']
#         self.lr_gains = training_params['lr_gains']

#         self.epoch_locs = training_params['epochs_locs']
#         self.epoch_gains = training_params['epochs_gains']

#     def alternate_train_supervised(self,train_type:str):

#         if train_type == 'loc_first':
#             #Set epoch number 
#             self.epochs = self.epoch_locs

#             #Freeze gains
#             self.net.array_gains.requires_grad_(False)
#             #Update lr
#             for g in self.optimizer.param_groups:
#                 g['lr'] = self.lr_locs
#             #Update window size
#             self.net.window_size = self.model_params['window_size_locs']

#             self.train_supervised()

#             #Set epoch number
#             self.epochs = self.epoch_gains

#             #Unfreeze gains
#             self.net.array_gains.requires_grad_(True)        
#             #Freeze locations
#             self.net.array_locs.requires_grad_(False)
#             #Update lr
#             for g in self.optimizer.param_groups:
#                 g['lr'] = self.lr_gains
#             #Update window size
#             self.net.window_size = self.model_params['window_size_gains']

#             self.train_supervised()

#         elif train_type == 'gain_first':
#             #Set epoch number 
#             self.epochs = self.epoch_gains

#             #Freeze locs
#             self.net.array_locs.requires_grad_(False)
#             #Update lr
#             for g in self.optimizer.param_groups:
#                 g['lr'] = self.lr_gains
#             #Update window size
#             self.net.window_size = self.model_params['window_size_gains']

#             self.train_supervised()

#             #Set epoch number 
#             self.epochs = self.epoch_locs

#             #Unfreeze locs
#             self.net.array_locs.requires_grad_(True)
#             #Freeze gains
#             self.net.array_gains.requires_grad_(False)
#             #Update lr
#             for g in self.optimizer.param_groups:
#                 g['lr'] = self.lr_locs
#             #Update window size
#             self.net.window_size = self.model_params['window_size_locs']

#             self.train_supervised()
