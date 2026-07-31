#!/usr/bin/env python3
"""
Input model to generate initial topography for strike-slip models 
using SPACE

@author: aforte
"""

import numpy as np
from tqdm import tqdm
import matplotlib.pyplot as plt
import os
from landlab import RasterModelGrid
from landlab.components import (PriorityFloodFlowRouter,
                                FlowAccumulator,
                                SpaceLargeScaleEroder,
                                DepthDependentTaylorDiffuser,
                                ExponentialWeatherer)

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
br = rmg.add_zeros('bedrock__elevation', at='node')

rmg.at_node['bedrock__elevation'][rmg.core_nodes] += (rmg.y_of_node[rmg.core_nodes]/np.max(rmg.y_of_node[rmg.core_nodes]))*10

rmg.at_node['bedrock__elevation'][rmg.core_nodes] += np.random.rand(rmg.number_of_core_nodes) #/ 1000.0
# Generate soil depth
sd = rmg.add_zeros('soil__depth',at='node', dtype=float)
rmg.at_node['soil__depth'][rmg.core_nodes] += 0.1 # Starting 0.1 meters of soil thickness
# Generat topography and update to add soil to the random topography
z=rmg.add_zeros('topographic__elevation',at='node')
z += rmg.at_node['bedrock__elevation']
z += rmg.at_node['soil__depth']

# Setup uplift rate
u=rmg.add_zeros('rock__uplift',at='node',dtype=float)
u[rmg.core_nodes]=0.0005

runoff = rmg.add_ones('water__unit_flux_in',at='node',clobber=True)

# Instantiate erosional and flow routing landlab components
fr = PriorityFloodFlowRouter(rmg,flow_metric='D8',update_flow_depressions=True,depression_handler='fill',runoff_rate = runoff)
ex = ExponentialWeatherer(rmg)
ex.calc_soil_prod_rate() # This generates a starting soil production rate based on original soil depth
dtdd = DepthDependentTaylorDiffuser(rmg, soil_transport_velocity = 0.1, soil_transport_decay_depth = 0.1,slope_crit=1.2)
sp = SpaceLargeScaleEroder(rmg,K_sed=5e-5,K_br=5e-5,F_f=0.0,phi=0.0,H_star=1.0,v_s=1.0,m_sp=0.5,n_sp=1.0)

for t in tqdm(range(0,model_time+dt,dt)):
    # Uplift bedrock
    br[rmg.core_nodes] += u[rmg.core_nodes] * dt
    # Update topography
    z[rmg.core_nodes] = br[rmg.core_nodes] + sd[rmg.core_nodes] 
    
    # Calculate soil production rate
    ex.calc_soil_prod_rate()
    
    # Calculate diffusion
    dtdd.run_one_step(dt)
    
    # Flow route and pit fill
    fr.run_one_step()
    
    # Run space erode and deposit
    sp.run_one_step(dt)
    
    if np.mod(t,model_time)==0:
        save_grid(rmg,'strike_slip_initial_topography_space')

