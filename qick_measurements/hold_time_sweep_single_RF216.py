# -*- coding: utf-8 -*-
"""
Created on Sun Nov 22 16:23:36 2026

@author: KollarLab
"""


from qick_measurements.hold_time_sweep_two_qubit_drive_RF216 import hold_time_sweep, get_hold_time_settings

instruments = {}

#YKG1.current_ramp(info[dev_ind][cav_ind]['currents'][ind])
settings = get_hold_time_settings()
settings['scanname'] = 'R2_hold_sweep'

settings['qub_drive_index'] = 'D1'
settings['cav_freq']  =  7.42882e9
settings['cav_mixer_detuning'] = 200e6
settings['cav_gain'] = 1

settings['qub_freq']  = 4.47577e9#4.4364e9
settings['qub_mixer_detuning'] = -250e6 # currently not used

settings['qub_mixer_freq_fixed'] = 4.3e9#4.4364e9+200e6 # set to be fixed for stable phase of the mixer
settings['qub_gain']     = 1#1#1#

settings['filter'] = 'all_filter'
settings['phase_reset'] = False

#Sweep Parameters
settings['hold_start']      = 0.01#0.01
settings['hold_stop']       = 0.5#0.1
settings['hold_points']     = 81 

#ADC settings
settings['reps']      = 10000
settings['rounds']  = 1


fullsettings = {}
fullsettings['exp_globals'] = exp_globals
fullsettings['exp_settings'] = settings

full_data = hold_time_sweep(soc,soccfg,instruments,fullsettings)

