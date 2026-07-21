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

import numpy as np
from tqdm import tqdm
import matplotlib.pyplot as plt
import os
from landlab import RasterModelGrid
from landlab.components import (FlowAccumulator,
                                SpaceLargeScaleEroder,
                                DepthDependentTaylorDiffuser,
                                ExponentialWeatherer,
                                Flexure)

from landlab.io.native_landlab import save_grid, load_grid

if __name__ == '__main__':
    # Load starting landscape
    rmg = load_grid('/Users/aforte/Documents/landlab_okada/initial/initial_grids/raster_initial_seed_50_t_5000000.grid')

    # Set output location
    out_loc = '/Users/aforte/Documents/landlab_okada/normal1/raster_50_variable_disp_listric_td_wd/'
    # Check to see if directory exists, if not, make it    
    if not os.path.exists(out_loc):
        os.makedirs(out_loc)

    # Define time parameters
    model_time=1000000
    save_int = 2500
    dt=50
    seed=50

    # Set variable names for later use
    z = rmg.at_node['topographic__elevation']
    br = rmg.at_node['bedrock__elevation']
    sd = rmg.at_node['soil__depth']
    # Establish a water surface
    ws = rmg.add_zeros('water__surface',at='node')
    wd = rmg.add_zeros('water__depth',at='node')
    ws[z<=0] = 0
    ws[z>0] = z[z>0]
    wd[:] = ws - z 

    # Instantiate erosional and flow routing landlab components
    # fr = PriorityFloodFlowRouter(rmg,flow_metric='D8',
    #                              update_flow_depressions=True,depression_handler='fill')
    fr = FlowAccumulator(rmg,flow_director='D8',depression_finder='LakeMapperBarnes',method='D8')
    ex = ExponentialWeatherer(rmg)
    ex.calc_soil_prod_rate() # This generates a starting soil production rate based on original soil depth
    dtdd = DepthDependentTaylorDiffuser(rmg, soil_transport_velocity = 0.1, soil_transport_decay_depth = 0.1,slope_crit=1.2)
    sp = SpaceLargeScaleEroder(rmg,K_sed=5e-5,K_br=5e-5,F_f=0.0,phi=0.0,H_star=1.0,v_s=1.0,m_sp=0.5,n_sp=1.0)

    # Begin establishing fault details
    fields_to_advect=['topographic__elevation','bedrock__elevation','soil__depth']
    length = [70000.]
    width = [5000.,5000.,5000.,5000.,5000.,5000.,5000.,5000.]
    tip_location = [25000,12500,10]
    strike = [0]
    dip = [60.,55.,50.,45.,40.,35.,30.,25.]
    ss_rate = [0.000]
    ds_rate = [-0.010]
    seismogenic_zone = [1000,15000]
    dflt = DippingFault(rmg,fields_to_advect=fields_to_advect,tip_location=tip_location,
                         length=length,width=width,strike=strike,dip=dip,
                         ss_rate=ss_rate,ds_rate=ds_rate,seismogenic_zone=seismogenic_zone,
                         topographic_correction=True)

    eq = EarthquakeSequence(rmg,dflt,parallel=True,num_cores=10,clip_to='displacement')
    eq.generate_random_eq_sequence(model_time,dt,seed=seed,Mw_min=5)
    eq.save_eq_sequence(out_loc+'earthquake_sequence')

    ## Establish Basic Flexure Details
    load = rmg.add_zeros('lithosphere__overlying_pressure_increment',at='node')
    thick = rmg.add_zeros('upper_crust__thickness',at='node')
    flex = Flexure(rmg,method='flexure',n_procs=4,eet=30e3)
    crustal_datum = rmg.add_full('crustal__datum',-30e3,at='node')

    br_weight = 2800 * 9.8
    s_weight = 2600 * 9.8
    w_weight = 1000 * 9.8

    # Set response time details
    mantle_response_time = 2500
    flex_ts = 500
    flex_thresh = 0.9999 # cut off for which percentage of the delayed flexural response truncates the response from that timestep
    # Calculate number of flex timesteps to accumulate
    num_flex_ts = int(np.floor((-mantle_response_time * np.log(1-flex_thresh))/flex_ts))
    # Set up flex time vector based on number of flex timesteps to keep and flex timestep length
    flex_time_vec = np.linspace(0,flex_ts*num_flex_ts,num_flex_ts+1) # This is one longer since the first one will be zero
    # Crustal thickness is difference from bedrock to crustal datum
    thick[:] = br - crustal_datum
    # Load is bedrock + soil depth + water depth considering their respective densities
    load[:]  = (thick * br_weight) + (sd * s_weight) + (wd * w_weight)
    # Run one step to set initial deflection
    flex.update()
    dflct = rmg.at_node['lithosphere_surface__elevation_increment']
    dflct0 = dflct.copy()
    # Create empty field for applied deflection representing sum of incremental deflections
    deflection = rmg.add_zeros('applied__deflection',at='node')

    # Generate empty lists for storing deflections to be applied and the times to apply
    deflection_list = []
    time_list = []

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

        # Update water surface and water depth
        ws[z<=0] = 0
        ws[z>0] = z[z>0]
        wd[:] = ws - z 
        
        # Deal with flexure at flexure timesteps
        if (np.mod(t,flex_ts)==0):
            # Update thicknesses and loads
            thick[rmg.core_nodes] = br[rmg.core_nodes] - crustal_datum[rmg.core_nodes]
            load[rmg.core_nodes]  = (thick[rmg.core_nodes] * br_weight) + (sd[rmg.core_nodes] * s_weight) + (wd[rmg.core_nodes] * w_weight)
            # Run flexure
            flex.update()
            # Calculate total deflection from this timestep
            tot_dflct = -(dflct - dflct0)
            # Generate stepwise deflection from total
            w_t = []
            for i in range(len(flex_time_vec)):
                w_t.append(tot_dflct * (1 - np.exp(-flex_time_vec[i]/mantle_response_time)))
            # Calculate incremental deflections
            w_t_inc = []
            for i in range(len(flex_time_vec)-1):
                w_t_inc.append(w_t[i+1] - w_t[i])
            # Append the no delfection to the front of the list for the current timestep
            w_t_inc.insert(0,w_t[0])
            # Generate time vector to apply these deflections relative to current timestep
            time_to_apply = flex_time_vec+t
            # Store both in runnning lists
            deflection_list.append(w_t_inc)
            time_list.append(time_to_apply)
            # Iterate through current list and calculate any deflections and flag any for removal
            dflct_to_apply = []
            remove_idx = []
            for i in range(len(deflection_list)):
                # Find if there are any deflections to apply at this time
                t_idx = time_list[i]==t
                # Grab the appropriate incremental deflection
                w_to_apply = deflection_list[i][t_idx.nonzero()[0][0]]
                # Append to the deflections to apply
                dflct_to_apply.append(w_to_apply)
                # Flag any for removal
                if (np.max(time_list[i])<t) or (np.max(time_list[i])==t+flex_ts):
                    remove_idx.append(i)
            # Sort the removal idx so that it removes from the back forward
            remove_idx.sort(reverse=True)
            # Clean lists for memory management
            if len(remove_idx) > 0:
                for i in range(len(remove_idx)):
                    time_list.pop(remove_idx[i])
                    deflection_list.pop(remove_idx[i])
            
            # Calculate summed deflection for this timestep
            deflection[:] = sum(dflct_to_apply)
            
            # Apply summed deflection to both bedrock and crustal datum
            br[rmg.core_nodes] += deflection[rmg.core_nodes]
            # crustal_datum[rmg.core_nodes] += deflection[rmg.core_nodes]
            z[rmg.core_nodes] = br[rmg.core_nodes] + sd[rmg.core_nodes]
        
        if (np.mod(t,save_int)==0):
            save_grid(rmg,out_loc+'ts_'+str(t)+'.txt')
    
    
    
