#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Sep 26 11:26:07 2025

@author: aforte
"""

import sys 
sys.path.append("/Users/aforte/Documents/GitHub/fault_and_eq_generator")
from fault_generator5 import VerticalFault
from eq_generator5 import EarthquakeSequence
from eq_generator5 import _leonard14_scaling

import numpy as np
from tqdm import tqdm
import matplotlib.pyplot as plt
import os
from landlab import RasterModelGrid
from landlab.components import (FlowAccumulator,
                                LateralEroder,
                                LinearDiffuser)

from landlab.io.native_landlab import save_grid, load_grid

def swath(grid,field,width,center_x):
    val = grid.at_node[field]
    # Get x and y
    x = grid.x_of_node
    y = grid.y_of_node
    # Build unique x
    uy = np.unique(y)
    # Set up empty
    f_mean = np.zeros(uy.shape)
    
    for i in range(len(uy)):
        idx = (y == uy[i]) & (x >= center_x - width/2) & (x <= center_x + width/2)
        f_mean[i] = np.mean(val[idx])
        
    return uy, f_mean

if __name__ == '__main__':
    # Load starting landscape
    rmg = load_grid('/Users/aforte/Documents/landlab_okada/initial_le/initial_grids/raster_initial_strip_c_seed_50_tilt_t_2000000.grid')

    # Grab values
    z = rmg.at_node['topographic__elevation']

    # Get node lists for edges
    nds = rmg.nodes.ravel()
    idx_l = rmg.x_of_node == np.min(rmg.x_of_node)
    idx_r = rmg.x_of_node == np.max(rmg.x_of_node)
    idx_t = rmg.y_of_node == np.max(rmg.y_of_node)

    nds_l = nds[idx_l]
    nds_r = nds[idx_r]
    nds_t = nds[idx_t]

    # Set output location
    out_loc = '/Users/aforte/Documents/landlab_okada/strike_slip_swath_dx100/raster_50_random_lateral_bend/'
    # Check to see if directory exists, if not, make it    
    if not os.path.exists(out_loc):
        os.makedirs(out_loc)

    # Define time parameters
    model_time=1500000
    save_int = 2500
    dt=50
    seed=50

    # Instantiate erosional and flow routing landlab components, tie these to the "small" grid
    fa = FlowAccumulator(rmg,flow_director='D8',depression_finder='DepressionFinderAndRouter',routing='D8')
    ld = LinearDiffuser(rmg,linear_diffusivity=0.01,deposit=False)
    le = LateralEroder(rmg,Kv=5e-5,solver='adaptive',flow_accumulator=fa,Kl_ratio=2)

    # Begin establishing fault details, tie this to "large" grid
    fields_to_advect=['topographic__elevation']
    length = [45000.,10000.,45000.]
    width = [40000.]
    tip_location = [-1000,13500,10]
    strike = [90.,135.,90.]
    ss_rate = [0.020]
    ds_rate = [0.0]
    u_rate = [0.0005]
    seismogenic_zone = [1000,20000]
    vflt = VerticalFault(rmg,fields_to_advect=fields_to_advect,tip_location=tip_location,
                         length=length,width=width,strike=strike,
                         ss_rate=ss_rate,ds_rate=ds_rate,u_rate=u_rate,
                         seismogenic_zone=seismogenic_zone,topographic_correction=True)

    eq = EarthquakeSequence(rmg,vflt,parallel=True,num_cores=10)

    # Check max for stability
    M0 = eq.fault_M0_max
    _,_,_,D,_ = _leonard14_scaling('Interplate_SS',M0=M0)
    dt_max = rmg.dx/D 

    if dt > dt_max:
        raise Exception("dt is too long for maximum earthquake")

    eq.generate_random_eq_sequence(model_time,dt,seed=seed,Mw_min=5)
    eq.save_eq_sequence(out_loc+'earthquake_sequence')


    for t in tqdm(range(0,model_time+dt,dt)):
        
        # Generate average values of advected fields to populated along grid edges
        _,z_ = swath(rmg,'topographic__elevation',15000,40000)
        
        # Open side boundaries
        rmg.status_at_node[nds_l] = 1
        rmg.status_at_node[nds_r] = 1
        # Also open top boundary since the "bend" pushes some material that way
        rmg.status_at_node[nds_t] = 1

        # Populate
        z[nds_l] = z_ 
        z[nds_r] = z_
       
        # Interseismic fault creep
        vflt.run_one_step(dt)

        # Run earthquakes
        eq.run_one_step(dt)
        
        # Close edges for surface processes
        rmg.status_at_node[nds_l] = 4
        rmg.status_at_node[nds_r] = 4
        rmg.status_at_node[nds_t] = 4

        # Diffusion
        ld.run_one_step(dt)
        
        # Flow route and pit fill
        fa.run_one_step()
        
        # Run space erode and deposit
        le.run_one_step(dt)
        
        if (np.mod(t,save_int)==0):
            save_grid(rmg,out_loc+'ts_'+str(t)+'.txt')
    
    
    
