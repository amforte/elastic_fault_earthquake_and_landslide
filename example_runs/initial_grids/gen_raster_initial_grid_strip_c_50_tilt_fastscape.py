#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri May 23 08:03:18 2025

@author: aforte
"""

import numpy as np
from tqdm import tqdm
import matplotlib.pyplot as plt
import os
from landlab import RasterModelGrid
from landlab.components import (FlowAccumulator,
                                PriorityFloodFlowRouter,
                                FastscapeEroder,
                                LinearDiffuser)

from landlab.io.native_landlab import save_grid, load_grid
import tempfile


# Define time parameters
model_time=5000000
dt=100
seed=50

# Generate grid and set boundaries
ncols = 502
nrows = 202
dx = 100
rmg = RasterModelGrid((nrows,ncols),xy_spacing=dx)
rmg.set_closed_boundaries_at_grid_edges(True, True, True, False)

# Setup initial elevation (which for SPACE will be initial bedrock elevation)
# Set random seed for reproducibility in noise
np.random.seed(seed)
# Generate bedrock topography
z = rmg.add_zeros('topographic__elevation', at='node')

z[rmg.core_nodes] += (rmg.y_of_node[rmg.core_nodes]/np.max(rmg.y_of_node[rmg.core_nodes]))*10
z[rmg.core_nodes] += np.random.rand(rmg.number_of_core_nodes)

# Setup uplift rate
u=rmg.add_zeros('rock__uplift',at='node',dtype=float)
u[rmg.core_nodes]=0.0005



# Instantiate erosional and flow routing landlab components
# fa = FlowAccumulator(rmg,flow_director='D8',depression_finder='DepressionFinderAndRouter',routing='D8')
fr = PriorityFloodFlowRouter(rmg,flow_metric='D8',
                             update_flow_depressions=True,depression_handler='fill')
ld = LinearDiffuser(rmg,linear_diffusivity=0.01,deposit=False)
fe = FastscapeEroder(rmg,K_sp=5e-5,m_sp=0.5,n_sp=1)

for t in tqdm(range(0,model_time+dt,dt)):
    # Uplift 
    z[rmg.core_nodes] += u[rmg.core_nodes] * dt

    # Diffuse
    ld.run_one_step(dt)

    # Flow route
    fr.run_one_step()
    
    # Run lateral eroder
    fe.run_one_step(dt)
    
    if np.mod(t,250000)==0:
        n = '/Users/aforte/Documents/landlab_okada/initial_le/initial_grids/raster_initial_strip_c_seed_'+str(seed)+'_tilt_fastscape_t_'+str(t)+'.grid'
        with tempfile.TemporaryDirectory() as tmpdirname:
                    fname = os.path.join(tmpdirname,n)
                    save_grid(rmg,fname,clobber=True)

