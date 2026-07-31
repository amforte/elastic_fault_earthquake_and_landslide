#!/usr/bin/env python3
"""
Input model to generate initial topography for strike-slip models 
using FastscapeEroder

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

from landlab.io.native_landlab import save_grid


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
fr = PriorityFloodFlowRouter(rmg,flow_metric='D8',update_flow_depressions=True,depression_handler='fill')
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
    
    if np.mod(t,model_time)==0:
        save_grid(rmg,'strike_slip_initial_topography_fastscape')

