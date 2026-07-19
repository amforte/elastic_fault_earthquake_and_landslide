#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Fri Sep 26 11:26:07 2025

@author: aforte
"""

import sys 
sys.path.append("/Users/aforte/Documents/GitHub/fault_and_eq_generator")
from fault_generator5 import DippingFault
from eq_generator5 import EarthquakeSequence
from coseismic_landslider2 import CoseismicLandslider

import numpy as np
from tqdm import tqdm
import matplotlib.pyplot as plt
import os
import pickle
from landlab import RasterModelGrid
from landlab.components import (PriorityFloodFlowRouter,
                                SpaceLargeScaleEroder,
                                DepthDependentTaylorDiffuser,
                                ExponentialWeatherer)

from landlab.io.native_landlab import save_grid, load_grid

if __name__ == '__main__':
    # Load starting landscape
    rmg = load_grid('/Users/aforte/Documents/landlab_okada/initial/initial_grids/raster_initial_seed_50_t_5000000.grid')

    # Set output location
    out_loc = '/Users/aforte/Documents/landlab_okada/thrust1/raster_50_random_ls_longer/'
    # Check to see if directory exists, if not, make it    
    if not os.path.exists(out_loc):
        os.makedirs(out_loc)

    # Define time parameters
    model_time=1500000
    save_int = 2500
    dt=5
    seed=50

    # Instantiate erosional and flow routing landlab components
    fr = PriorityFloodFlowRouter(rmg,flow_metric='D8',
                                 update_flow_depressions=True,depression_handler='fill',
                                 separate_hill_flow=True,hill_flow_metric='Quinn',
                                 update_hill_flow_instantaneous=True)
    ex = ExponentialWeatherer(rmg)
    ex.calc_soil_prod_rate() # This generates a starting soil production rate based on original soil depth
    dtdd = DepthDependentTaylorDiffuser(rmg, soil_transport_velocity = 0.1, soil_transport_decay_depth = 0.1,slope_crit=1.2)
    sp = SpaceLargeScaleEroder(rmg,K_sed=5e-5,K_br=5e-5,F_f=0.0,phi=0.0,H_star=1.0,v_s=1.0,m_sp=0.5,n_sp=1.0)

    # Begin establishing fault details
    fields_to_advect=['topographic__elevation','bedrock__elevation','soil__depth']
    length = [70000.]
    width = [60000.]
    tip_location = [2500,12500,10]
    strike = [0]
    dip = [25.]
    ss_rate = [0.000]
    ds_rate = [0.010]
    seismogenic_zone = [1000,15000]
    dflt = DippingFault(rmg,fields_to_advect=fields_to_advect,tip_location=tip_location,
                         length=length,width=width,strike=strike,dip=dip,
                         ss_rate=ss_rate,ds_rate=ds_rate,seismogenic_zone=seismogenic_zone,
                         topographic_correction=True)

    eq = EarthquakeSequence(rmg,dflt,parallel=True,num_cores=6)
    eq.generate_random_eq_sequence(model_time,dt,seed=seed,Mw_min=5)
    eq.save_eq_sequence(out_loc+'earthquake_sequence')

    csl = CoseismicLandslider(rmg,eq,store_LS_dict=True,use_magnitude=True)


    for t in tqdm(range(0,model_time+dt,dt)):
        # Interseismic fault creep
        dflt.run_one_step(dt)
        
        # Calculate soil production rate
        ex.calc_soil_prod_rate()
        
        # Calculate diffusion
        dtdd.run_one_step(dt)
        
        # Flow route and pit fill
        fr.run_one_step()
        
        # Run space erode and deposit
        sp.run_one_step(dt)

        # Run earthquakes
        eq.run_one_step(dt)

        # Run landslider
        csl.run_one_step(dt)
        
        if (np.mod(t,save_int)==0):
            save_grid(rmg,out_loc+'ts_'+str(t)+'.txt')

    landslide_record = csl.Landslides
    fname = os.path.join(out_loc+'landslide_record.pkl')
    with open(fname,'wb') as f:
        pickle.dump(landslide_record,f)
    
    
    
