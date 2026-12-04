# -*- coding: utf-8 -*-
"""
Created on Wed Nov 18 14:07:57 2020

@author: Kollarlab
"""
import time
import os
from utility.measurement_helpers import estimate_time
import numpy as np
import matplotlib.pyplot as plt

import userfuncs
import utility.plotting_tools as plots

def get_default_settings():
    settings = {}
    
    #Save location
    settings['scanname']    = 'flux_Scan'
    settings['meas_type']   = 'trans_flux_scan'
    #settings['project_dir'] = r'Z:\Data'
    
    #Sweep parameter
#    settings['CAV_Attenuation'] = 30

    settings['start_DC_bias']  = 0.4
    settings['stop_DC_bias']   = 0.9
    settings['DC_bias_points'] = 15

    settings['start_power'] = -50
    settings['stop_power'] = -48
    settings['power_points'] = 1
    
    settings['avg_times'] = np.array([0.8])
    
    #VNA settings
    settings['channel']  = 1
    settings['avg_time'] = 1
    settings['measurement'] = 'S21'
    settings['start_freq']  = 7.576e9-40e6 
    settings['stop_freq']   = 7.576e9+40e6 
    settings['freq_points'] = 501
    settings['ifBW'] = 4e3
    settings['unwrap_phase'] = False

    return settings

def vna_trans_flux_scan(instruments, settings):
    ##Instruments used
    vna = instruments['VNA']
    DCS = instruments['DCsupply']

#   vna.reset() #####!!! warning put me back
    vna.reset()

    exp_globals  = settings['exp_globals']
    exp_settings = settings['exp_settings']

    electrical_length = exp_settings['electrical_length']
    vna.inst.write('SENS1:CORR:EDEL1:ELEN {}'.format(electrical_length))

    ##Data saving and naming
    #saveDir = userfuncs.saveDir(settings['project_dir'], settings['meas_type'])
    stamp    = userfuncs.timestamp()
    saveDir  = userfuncs.saveDir(settings)
    filename_template = exp_settings['scanname'] + '_power{}dBm_' + stamp

    CAV_Attenuation = exp_globals['CAV_Attenuation']
    
    #set DC_bias sweep
    start_DC_bias  = exp_settings['start_DC_bias']
    stop_DC_bias   = exp_settings['stop_DC_bias']
    DC_bias_points = exp_settings['DC_bias_points']
    DC_biass = [0]
    DCS_enabled = (
        start_DC_bias is not None and
        stop_DC_bias is not None and
        DC_bias_points is not None
    )
    if DCS_enabled:
        DC_biass = np.round(np.linspace(start_DC_bias, stop_DC_bias, DC_bias_points),6)
        max_DC_bias = 1
        if np.max(DC_biass) > max_DC_bias:
            raise ValueError('max DC_bias too! large')
        else:
            pass
    
    #optional power sweep
    start_power  = exp_settings['start_power'] + CAV_Attenuation
    stop_power   = exp_settings['stop_power'] + CAV_Attenuation
    power_points = exp_settings['power_points']
    powers = np.linspace(start_power, stop_power, power_points)
    
    if len(exp_settings['avg_times']) != len(powers):
        raise ValueError('incorrect number of averaging times specified')
    
    mags   = np.zeros((DC_bias_points, exp_settings['freq_points']))
    phases = np.zeros((DC_bias_points, exp_settings['freq_points']))

    if DCS_enabled:
        DCS.current_ramp(0)
        DCS.Output = 'On'
    
    
    tstart = time.time()
    for pind in range(len(powers)):
        power = powers[pind]
        exp_settings['RFpower']  = power
        exp_settings['avg_time'] = exp_settings['avg_times'][pind]
        identifier = 'Cav Power : ' + str(exp_settings['RFpower'] - CAV_Attenuation) + ' dB'
        
        stamp    = userfuncs.timestamp()
        filename = filename_template.format(power - CAV_Attenuation)
        #filename = 'transFluxScan_' + settings['scanname'] + '_Power'+str(exp_settings['RFpower'] - CAV_Attenuation) + '_' + stamp
        
        print('Power: {}'.format(exp_settings['RFpower'] - CAV_Attenuation))
        
        for vind in range(len(DC_biass)):
            DC_bias = DC_biass[vind]
            print('DC_bias: {}, final DC_bias: {}'.format(DC_bias, DC_biass[-1]))

            if DCS_enabled:
                DCS.current_ramp(DC_bias)
            time.sleep(0.1)
            t0 = time.time()
            
            data = vna.trans_meas(exp_settings)
            
            vna.autoscale()
            
            mags[vind]   = data['mag']
            phases[vind] = np.unwrap(data['phase'], period=360)

            freqs = data['xaxis']  
            
            if vind==0 and pind == 0:
                tstop=time.time()
                mean_avg_time = np.mean(exp_settings['avg_times'])/exp_settings['avg_times'][0]
                estimate_time(tstart, tstop, len(powers)*len(DC_biass)*mean_avg_time)
                
            freqs = data['xaxis']   

            full_data = {}
            full_data['xaxis']  = freqs/1e9
            full_data['mags']   = mags[0:vind+1]
            full_data['phases'] = phases[0:vind+1]
    
            single_data = data
            single_data['xaxis'] = freqs/1e9
    
            labels = ['Freq (GHz)', 'DC_bias (Amp)']
            yaxis  = DC_biass[0:vind+1]
            plots.simplescan_plot(full_data, single_data, yaxis, filename, labels, identifier=identifier, fig_num=2)
            
            userfuncs.SaveFull(saveDir, filename, ['full_data', 'single_data', 'powers', 'DC_biass', 'filename', 'labels'], 
                                locals(), expsettings=settings, instruments=instruments)
            plt.savefig(os.path.join(saveDir, filename+'.png'), dpi = 150)
            
    t2 = time.time()
    print('Elapsed time: {}'.format(t2-tstart))
    
    #return to zero DC_bias
    if DCS_enabled:
        DCS.current_ramp(0)
        DCS.Output = 'Off'

    data = {'saveDir': saveDir, 'filename': filename, 'full_data': full_data, 'powers': powers, 'DC_bias': DC_biass}

    return data
