# -*- coding: utf-8 -*-
"""
Created on Fri Dec  4 16:52:18 2020

@author: Kollarlab
"""
import os
import time
import numpy as np
import matplotlib.pyplot as plt

import userfuncs
from utility.FitT import fit_T2, fit_T1
from utility.plotting_tools import general_colormap_subplot
from utility.measurement_helpers import configure_card, configure_hdawg, estimate_time
from pdh_measurements.utility.measurement_helpers_pdh import read_and_process_JPA
from utility.scheduler import scheduler
import scipy.signal as signal

def get_default_settings():
    settings = {}
    
    settings['scanname'] = 'T2_meas'
    settings['meas_type'] = 'T2meas'
    
    settings['Q_Freq']  = 4.21109e9
    settings['Q_Power'] = -18

    settings['CAV_Freq']  = 8.12357e9
    settings['CAV_Power'] = -42.9

    settings['Tau_min']    = 200e-9
    settings['Tau_max']    = 30e-6
    settings['Tau_points'] = 5
    settings['pulse_count'] = 1
    settings['T2_mode'] = 'detuning'
    settings['T2_guess'] = 10e-6
    settings['subtract_background'] = True
    
    settings['segments'] = 1
    settings['reads']    = 1
    settings['averages'] = 25e3
    
    settings['num_save'] = 1
    settings['fit_data'] = True
    settings['verbose'] = True
    
    return settings
    
def meas_T2_ramsey(instruments, settings):
    ## Instruments used
    qubitgen  = instruments['qubitgen']
    cavitygen = instruments['cavitygen']
    card      = instruments['card']
    hdawg     = instruments['AWG']
    LO        = instruments['LO']
    
    ## Bookkeeping and setting up the save directory
    exp_globals  = settings['exp_globals']
    exp_settings = settings['exp_settings']

    Q_Freq    = exp_settings['Q_Freq']
    Q_Power   = exp_settings['Q_Power']
    CAV_Freq  = exp_settings['CAV_Freq']
    CAV_Power = exp_settings['CAV_Power']
    
    CAV_Attenuation  = exp_globals['CAV_Attenuation']
    Qbit_Attenuation = exp_globals['Qbit_Attenuation']
      
    stamp    = userfuncs.timestamp()
    saveDir  = userfuncs.saveDir(settings)
    filename = exp_settings['scanname'] + '_' + stamp
    
    ## Configure generators
    LO.power  = 12
    LO.freq = CAV_Freq-exp_globals['IF']
    LO.output = 'On'
    
    cavitygen.freq   = CAV_Freq
    cavitygen.power  = CAV_Power + CAV_Attenuation
    #cavitygen.power  = int(np.round(CAV_Power + CAV_Attenuation,0)) ###trying another stupid thing
    cavitygen.enable_pulse()
    
    if exp_settings['T2_mode'] == 'detuning':
        qubitgen.freq   = Q_Freq + exp_settings['detuning']
    qubitgen.Power  = Q_Power + Qbit_Attenuation
    qubitgen.enable_IQ()
    qubitgen.enable_pulse()
#    qubitgen.disable_pulse()
#    qubitgen.disable_IQ()
    
    cavitygen.Output = 'On'
    qubitgen.Output  = 'On'
    
    cavitygen.output = 'On'
    qubitgen.output  = 'On'
    
    ## Configure card
    configure_card(card, settings)
   
    ## Configure HDAWG
#    configure_hdawg(hdawg, settings)
    
    progFile = open(r"C:\Users\BF2-meas\Documents\GitHub\Kollar-Lab\pulsed_measurements\HDAWG_sequencer_codes\hdawg_placeholder_4channels.cpp",'r')
    rawprog  = progFile.read()
    loadprog = rawprog
    progFile.close()

    m_pulse = exp_globals['measurement_pulse']
    q_pulse = exp_globals['qubit_pulse']
    
    start_time  = m_pulse['meas_pos']
    window_time = m_pulse['meas_window']
    
    awg_sched = scheduler(total_time=start_time+2*window_time, sample_rate=2.4e9)

    awg_sched.add_analog_channel(1, name='Qubit_I')
    awg_sched.add_analog_channel(2, name='Qubit_Q')
    awg_sched.add_analog_channel(3, name='blank1')
    awg_sched.add_analog_channel(4, name='blank2')
    
    awg_sched.add_digital_channel(1, name='Qubit_enable', polarity='Pos', HW_offset_on=0, HW_offset_off=0)
    awg_sched.add_digital_channel(2, name='blank3', polarity='Pos', HW_offset_on=0, HW_offset_off=0)
    awg_sched.add_digital_channel(3, name='Cavity_enable', polarity='Pos', HW_offset_on=0, HW_offset_off=0)
    awg_sched.add_digital_channel(4, name='blank4', polarity='Pos', HW_offset_on=0, HW_offset_off=0)
    
    
    qubit_I       = awg_sched.analog_channels['Qubit_I']
    qubit_marker  = awg_sched.digital_channels['Qubit_enable']
    cavity_marker = awg_sched.digital_channels['Cavity_enable']
    
    delay = q_pulse['delay']
    sigma = q_pulse['sigma']
    num_sigma = q_pulse['num_sigma']

    cavity_marker.add_window(start_time, start_time+window_time)
    
    loadprog = loadprog.replace('_samples_', str(awg_sched.samples))
    hdawg.AWGs[0].load_program(loadprog)
        
    tau_list = np.linspace(exp_settings['Tau_min'], exp_settings['Tau_max'], exp_settings['Tau_points'])
    taus = np.round(tau_list, 9)
    indices = list(range(len(taus)))

    ## Start the main measurement loop 
    total_samples = card.samples
    
    amp_int = np.zeros(len(taus))
    ang_int = np.zeros(len(taus))
    amps    = np.zeros((len(taus),total_samples))
    angles  = np.zeros((len(taus),total_samples))
    #amps    = np.zeros((len(taus),card.samples))
    #angles  = np.zeros((len(taus),card.samples))
    
        ##create the digital down conversion filter if needed.
    if exp_globals['IF'] != 0:
        #create Chebychev type II digital filter
        filter_N = exp_globals['ddc_config']['order']
        filter_rs = exp_globals['ddc_config']['stop_atten']
        filter_cutoff = np.abs(exp_globals['ddc_config']['cutoff'])
        LPF = signal.cheby2(filter_N, filter_rs, filter_cutoff, btype='low', analog=False, output='sos', fs=card.sampleRate)
        
        xaxis = np.arange(0, card.samples, 1) * 1/card.sampleRate
        digLO_sin = np.sin(2*np.pi*exp_globals['IF']*xaxis)
        digLO_cos = np.cos(2*np.pi*exp_globals['IF']*xaxis)
        
        #store in settings so that the processing functions can get to them
        settings['digLO_sin'] = digLO_sin 
        settings['digLO_cos'] = digLO_cos
        settings['LPF'] = LPF
        
    tstart = time.time()
    first_it = True

    for tind in indices:
        
        tau = taus[tind]
        if exp_settings['verbose']:
            print('Tau: {}'.format(tau))
        
        hdawg.AWGs[0].stop()
        qubit_I.reset()
        qubit_marker.reset()
        
        position = start_time-delay-num_sigma*sigma-q_pulse['hold_time']
        qubit_time = num_sigma*sigma+q_pulse['hold_time']
        
        #T2 main pulse
        qubit_I.add_pulse('gaussian_square', position=position-tau, 
                          amplitude=q_pulse['piAmp']/2, length = q_pulse['hold_time'], 
                          ramp_sigma=q_pulse['sigma'], num_sigma=q_pulse['num_sigma'])

        if exp_settings['T2_mode'] == 'detuning':
            qubit_I.add_pulse(
                'gaussian_square', position=position, 
                amplitude=q_pulse['piAmp']/2, length = q_pulse['hold_time'], 
                ramp_sigma=q_pulse['sigma'], num_sigma=q_pulse['num_sigma']
            )

        qubit_marker.add_window(position-tau, position-tau+qubit_time)
        qubit_marker.add_window(position, position+qubit_time)

        # CPMG settings
        if exp_settings['pulse_count'] > 0:
            numPulses = exp_settings['pulse_count']
            CPMG_times = tau*(np.linspace(1, numPulses, numPulses)-0.5)/numPulses
            temp = np.linspace(0,tau, numPulses + 2)
            pulseTimes = CPMG_times#temp[1:-1]
            
            for tp in pulseTimes:
                qubit_I.add_pulse('gaussian_square', position=position-tp-q_pulse['hold_time'], 
                                  length = q_pulse['hold_time'],
                                  amplitude=q_pulse['piAmp'], 
                                  ramp_sigma=q_pulse['sigma'], 
                                  num_sigma=q_pulse['num_sigma'])
                qubit_marker.add_window(position-tp, position-tp+qubit_time)


        awg_sched.plot_waveforms()
        
        [ch1, ch2, marker] = awg_sched.compile_schedule('HDAWG', ['Qubit_I', 'Qubit_Q'], ['Qubit_enable', 'blank3'])
        [ch3, ch4, marker2] = awg_sched.compile_schedule('HDAWG', ['blank1', 'blank2'], ['Cavity_enable', 'blank4'])
        
        hdawg.AWGs[0].stop()
        hdawg.AWGs[0].load_waveform('0', ch1, ch2, marker)
        hdawg.AWGs[1].load_waveform('0', ch3, ch4, marker2)
        hdawg.AWGs[0].run_loop()
        hdawg.AWGs[1].run_loop()
        qubitgen.output='On'

        I_window, Q_window, I_full, Q_full, xaxis = read_and_process_JPA(card, settings, 
                                                             plot=first_it, 
                                                             IQstorage = True)
        if exp_settings['subtract_background']:
            qubitgen.output='Off'
            I_window_b, Q_window_b, I_full_b, Q_full_b, xaxis_b = read_and_process_JPA(card, settings, 
                                                             plot=first_it, 
                                                             IQstorage = True)
        else:
            I_window_b, Q_window_b, I_full_b, Q_full_b = 0,0,0,0
        
        ##Useful handles for variables
        I_sig, Q_sig   = [np.mean(I_window), np.mean(Q_window)] #<I>, <Q> for signal trace
        I_back, Q_back = [np.mean(I_window_b), np.mean(Q_window_b)] #<I>, <Q> for background trace
        theta_sig  = np.arctan2(Q_sig,I_sig)*180/np.pi #angle relative to x axis in IQ plane
        theta_back = np.arctan2(Q_back, I_back)*180/np.pi #angle relative to x axis in IQ plane 
        
        I_final = I_sig-I_back #compute <I_net> in the data window
        Q_final = Q_sig-Q_back #compute <Q_net> in the data window
        
        amps[tind] = np.sqrt((I_full-I_full_b)**2+(Q_full-Q_full_b)**2)
        angles[tind] = np.arctan2((Q_full-Q_full_b), (I_full-I_full_b))*180/np.pi
        
        
        amp_int[tind] = np.sqrt(I_final**2+Q_final**2)
        ang_int[tind] = np.arctan2(Q_final, I_final)*180/np.pi
        if first_it:
            tstop = time.time()
            estimate_time(tstart, tstop, len(taus))
            first_it = False      



    # Plot T2/Ramsey results
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 5))
    fig.suptitle(
        'Live T2/Ramsey data, {} pi pulses'.format(
            exp_settings['pulse_count']
        )
    )

    # Amplitude plot
    ax1.plot(taus * 1e6, amp_int, 'o-', label='Amplitude')
    ax1.set_xlabel(r'$\tau$ ($\mu$s)')
    ax1.set_ylabel('Amplitude')
    ax1.set_title('Amplitude vs Tau')
    ax1.grid(True)
    ax1.set_xlim(taus[0] * 1e6, taus[-1] * 1e6)
    
    # Phase plot
    ax2.plot(taus * 1e6, ang_int, 'o-', label='Phase')
    ax2.set_xlabel(r'$\tau$ ($\mu$s)')
    ax2.set_ylabel('Phase (degrees)')
    ax2.set_title('Phase vs Tau')
    ax2.grid(True)
    ax2.set_xlim(taus[0] * 1e6, taus[-1] * 1e6)

    fig.tight_layout()
    fig.canvas.draw_idle()
    plt.pause(0.01)

    # Save the live plot
    if tind % exp_settings['num_save'] == 0:
        fig.savefig(
            os.path.join(saveDir, filename + '_T2_live.png'),
            dpi=150
        )

    userfuncs.SaveFull(
        saveDir,
        filename,
        ['taus', 'amp_int', 'ang_int'],
        locals(),
        expsettings=settings,
        instruments=instruments,
        saveHWsettings=first_it
    )

    if exp_settings['fit_data']:
        fig2 = plt.figure(11)
        T2_guess = exp_settings['T2_guess']

        if exp_settings['pulse_count'] == 0:
            datafit = fit_T2(taus, amp_int, T2_guess)
        else:
            datafit = fit_T1(taus, amp_int)
            datafit['freq'] = 0
            datafit['phi'] = 0

        T2 = datafit['tau']
        amp = datafit['amp']
        offset = datafit['offset']
        freq = datafit['freq']
        phi = datafit['phi']

        # Plot measured amplitude and fitted curve in fig2
        fig2.clf()
        ax = fig2.add_subplot(111)

        ax.plot(taus * 1e6, amp_int, 'o', label='Measured amplitude')
        ax.plot(
            datafit['ts'] * 1e6,
            datafit['fit_curve'],
            '-',
            label='Fit'
        )

        ax.set_xlabel(r'$\tau$ ($\mu$s)')
        ax.set_ylabel('Amplitude')
        ax.set_title(
            'T2 = {:.3f} us, freq = {:.3f} MHz\n{}'.format(
                T2 * 1e6, freq / 1e6, filename
            )
        )
        ax.legend()
        ax.grid(True)
        fig2.tight_layout()

        fig2.savefig(
            os.path.join(saveDir, filename + '_T2_fit.png'),
            dpi=250
        )

        fig2.canvas.draw_idle()
        plt.pause(0.01)


    return