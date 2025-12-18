import numpy as np
from typing import Optional

#Define object that contains the entire system parameters
class SystemModel():
    def __init__(self,params:dict,physical_array:Optional[np.ndarray]=None,nominal_array:Optional[np.ndarray]=None,array_gains_nominal:Optional[np.ndarray]=None,array_gains_physical:Optional[np.ndarray]=None):
        """
        Possible parameters:
        - N: Number of antennas
        - M: Number of sources
        - f: System frequency
        """

        self.params = params

        self.nb_ant = params['N']
        self.nb_src = params['M']
        self.freq = params['f']
        self.snapshots = params['T']

        if params['array_spacing_imperf_type'] not in ['nominal','uniform','cumulative']:
            raise ValueError('Invalid spacing imperfection type')
        
        if params['array_gain_imperf_type'] not in ['nominal','gaussian']:
            raise ValueError('Invalid gain imperfection type')

        self.array_spacing_imperf_type = params['array_spacing_imperf_type']
        self.array_gain_imperf_type = params['array_gain_imperf_type']
        
        if self.array_spacing_imperf_type not in ['uniform','cumulative'] and self.array_gain_imperf_type not in ['gaussian']:
            self.array_type_generation = 'nominal'
        else:
            self.array_type_generation = 'physical'

        self.array_type_computations = params['array_type_computations']

        if physical_array is None:
            self.set_array()
            self.set_antenna_gains()
        else:
            self.array_nominal = nominal_array
            self.array_physical = physical_array
            self.array_gains_nominal = array_gains_nominal
            self.array_gains_physical = array_gains_physical

    def set_array(self):
        d = (3e8/self.freq)/2

        self.array_nominal = np.array([np.zeros(self.nb_ant),np.arange(0,self.nb_ant)*d]).T

        if self.array_spacing_imperf_type == 'nominal':
            self.array_physical = self.array_nominal.copy()
        elif self.array_spacing_imperf_type == 'uniform':
            dev = self.params['eta']*d
            self.array_physical = self.array_nominal.copy()
            self.array_physical[:,1] += np.random.uniform(-dev,dev,self.nb_ant)
        elif self.array_spacing_imperf_type == 'cumulative':
            sigma2_ant = self.params['sigma2_a']*d
            d_ant = np.random.randn(self.nb_ant-1)*np.sqrt(sigma2_ant)+d

            self.array_physical = np.zeros((self.nb_ant,2))
            for i in range(self.nb_ant):
                self.array_physical[i,1] = np.sum(d_ant[:i])

    def set_antenna_gains(self):
        g_nominal = np.ones(self.nb_ant)+1j*np.zeros(self.nb_ant)

        self.array_gains_nominal = g_nominal

        if self.array_gain_imperf_type == 'nominal':
            self.array_gains_physical = g_nominal
        elif self.array_gain_imperf_type == 'gaussian':
            self.array_gains_physical = g_nominal + np.sqrt(self.params['sigma2_g'])*(np.sqrt(2)/2)*(np.random.randn(self.nb_ant)+1j*np.random.randn(self.nb_ant))

        # Normalize
        self.array_gains_nominal /= np.linalg.norm(self.array_gains_nominal,ord=2)
        self.array_gains_physical /= np.linalg.norm(self.array_gains_physical,ord=2)

    def get_steering_vec(self,theta,array_type_computations:str):
        """
        Compute the steering vector for a given angle theta
        """

        if array_type_computations not in ['nominal','physical']:
            raise ValueError('Invalid array type')
        
        if array_type_computations == 'nominal':
            array = self.array_nominal
            gains = self.array_gains_nominal
        elif array_type_computations == 'physical':
            array = self.array_physical
            gains = self.array_gains_physical

        lambda_freq = 3e8/self.freq
        unit_dir = np.array([np.cos(theta),np.sin(theta)])
        dot_prod = np.dot(array,unit_dir)

        sv = gains*np.exp(-2*(1j/lambda_freq)*np.pi*dot_prod)

        return sv