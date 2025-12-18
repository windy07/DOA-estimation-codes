# diff_MUSIC

Code for the paper "Physically Parameterized Differentiable MUSIC for DoA Estimation with Uncalibrated Arrays" available at the following link "https://arxiv.org/pdf/2411.15144"

# Setup
In order to configurate the simulation environment, a conda-env setup file is provided: _requirements.txt_. Simply run: 

```
conda create --name venv --file requirements.txt
```

to setup the environment.

# Organization
The project is separated into two folders:

- __core__ contains the source code: training routines, model architectures...
- __paper__ experiments contains the paper code:
    - __data_generation__ contains the data generation routine as well as the data folder
    - __nn_training__ contains the training scripts for each of the paper's experiments
    - __post_training_viz__ contains the trained models as well as the plot functions

Before running the experiments, one should create the datasets. This done by running __sample_generation.py__ in __paper_experiments/data_generation__ for the following values:
- N = 16, M = 5
    - eta = 1/2, sigma2_g = 0.36, snr = 30dB
        - T = 10, 20, 30, 50, 100

    - eta = 1/2, sigma2_g = 0.36, T = 100
        - snr = 0, 5, 10, 20, 30

When the models are re-trained, the saved models should be moved from the folder __.pt_dir__ in __nn_training__ to __.post_training__ in __post_training_viz__. 