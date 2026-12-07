import os
import time
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

import userfuncs
from utility.plotting_tools import simplescan_plot
from pdh_measurements.utility.measurement_helpers_pdh import configure_card, read_and_process_JPA, get_amp_comps, V_to_dBm
from pdh_measurements.utility.scheduler_pdh import scheduler_pdh

import scipy.signal as signal

def get_default_settings():
    settings = {}
    
    settings['scanname'] = 'scanname'
    settings['meas_type'] = 'pulsed_NDPA_cal'

    # vbias parameters
    settings['start_JPA_bias']    = 0.4
    settings['stop_JPA_bias']     = 0.9
    settings['JPA_bias_points']   = 15

    # pump parameters
    settings['total_pump_power'] = -30
    settings['start_pump_power'] = -50
    settings['stop_pump_power']  = -48
    settings['pump_power_points']     = 1

    settings['start_pump_freq']  = 11e9
    settings['stop_pump_freq']  = 13e9
    settings['pump_freq_points'] = 10
    
    # cavity parameters
    settings['cav_power']        = -60
    settings['start_cav_freq']   = 5e9
    settings['stop_cav_freq']    = 7e9
    settings['cav_freq_points']  = 1e3
    
    # card settings
    settings['segments']         = 1
    settings['reads']            = 1
    settings['averages']         = 1e3
    
    # measurement settings
    settings['Quasi_CW']            = False
    settings['reverse']             = False
    settings['num_save']            = 1
    settings['subtract_background'] = False
    
    return settings



def pulsed_NDPA_cal(instruments, settings):
    cavitygen = instruments['cavitygen']
    pumpgen   = instruments['pumpgen']
    LO        = instruments['LO']
    card      = instruments['card']
    hdawg     = instruments['AWG']
    pumpbias  = instruments['pumpbias']
    # qubitbias = instruments['qubitbias']
    
    exp_globals  = settings['exp_globals']
    exp_settings = settings['exp_settings']

    # Data saving and naming
    stamp    = userfuncs.timestamp()
    saveDir  = userfuncs.saveDir(settings)
    filename_template = exp_settings['scanname'] + '_{}V_{}dBm_' + stamp

    # vbias settings
    JPA_bias_points = exp_settings['JPA_bias_points']
    pumpbias_enabled = (
        JPA_bias_points is not None
    )
    JPA_biass = [0]
    if pumpbias_enabled:
        JPA_biass = np.round(np.linspace(exp_settings['start_JPA_bias'],exp_settings['stop_JPA_bias'],JPA_bias_points),6)
    
    # Cavity settings
    cav_freq_points = exp_settings['cav_freq_points']
    cav_freqs = np.round(np.linspace(exp_settings['start_cav_freq'],exp_settings['stop_cav_freq'],cav_freq_points),-3)

    cav_power = exp_settings['cav_power'] + exp_globals['CAV_Attenuation']
    cav_amp_list = get_amp_comps([-150, cav_power, -150], cav_power+7)
    
    # Pump settings
    pump_freq_points = exp_settings['pump_freq_points']
    pump_freqs       = np.round(np.linspace(exp_settings['start_pump_freq'],exp_settings['stop_pump_freq'],pump_freq_points),-3)

    pump_power_start    = exp_settings['start_pump_power'] + exp_globals['Qbit_Attenuation']
    pump_power_stop     = exp_settings['stop_pump_power'] + exp_globals['Qbit_Attenuation']
    pump_power_points   = exp_settings['pump_power_points']
    pump_powers         = np.round(np.linspace(pump_power_start,pump_power_stop, pump_power_points),2)
    total_pump_power    = exp_settings['total_pump_power'] + exp_globals['Qbit_Attenuation']

    pump_amp_list  = np.zeros((pump_power_points, 3))
    for i in range(pump_power_points):
        pump_amp_list[i] = get_amp_comps([-150, pump_powers[i], -150], total_pump_power)

    # JPA_bias bias settings
    if pumpbias_enabled:
        pumpbias.current_ramp(0)
        pumpbias.Output = 'On'
    
    # Generator settings
    cavitygen.Freq   = cav_freqs[0]
    cavitygen.Power  = cav_power+7
    cavitygen.Phase = 0
    cavitygen.enable_IQ()
    cavitygen.enable_pulse()
    cavitygen.Output = 'On'
    
    pumpgen.Freq = pump_freqs[0]
    pumpgen.Power = total_pump_power
    pumpgen.Phase = 0
    pumpgen.enable_pulse()
    pumpgen.enable_IQ()
    pumpgen.Output = 'Off'

    LO.Power = 12
    LO.Freq = cav_freqs[0] + exp_globals['IF']
    LO.Phase = 0
    LO.Output = 'On'
    LO.disable_pulse()

    # exp_globals measurement settings
    m_pulse = exp_globals['measurement_pulse']
    start_time  = m_pulse['meas_pos']
    window_time = m_pulse['meas_window']

    q_pulse = exp_globals['qubit_pulse']
    delay = q_pulse['delay']
    sigma = q_pulse['sigma']
    num_sigma = q_pulse['num_sigma']

    cav_position = start_time
    qbit_position = start_time-delay-num_sigma*sigma-q_pulse['hold_time']
    cycle_buffer = 20e-6 #padding time to give the AWG a break between cycles
    cycle_total_time = 1/exp_globals['trigger_rate'] - cycle_buffer



    ###################################################
    # 1. for loop vbias
    # 2. for loop pump power
    # 3. for loop pump freq
    # 4. for loop cav freq
    ###################################################
    for vind in range(JPA_bias_points):
        current_JPA_bias = JPA_biass[vind]
        if pumpbias_enabled:
            pumpbias.current_ramp(JPA_biass[vind])
        print(f'Current JPA_bias: {current_JPA_bias}.')

        tstart = time.time()

        for pind in range(pump_power_points):
            first_it = True

            current_pump_power = pump_powers[pind] - exp_globals['CAV_Attenuation']
            print(f'Current pump power: {current_pump_power}.')

            filename = filename_template.format(JPA_biass[vind], current_pump_power)

            # Card config
            configure_card(card, settings)
            progFile = open(r"C:\Users\BF2-meas\Documents\GitHub\Kollar-Lab\pulsed_measurements\HDAWG_sequencer_codes\hdawg_placeholder_4channels.cpp",'r')
            rawprog  = progFile.read()
            loadprog = rawprog
            progFile.close()
        
            awg_sched = scheduler_pdh(total_time=cycle_total_time, sample_rate=2.4e9)

            awg_sched.add_analog_channel(1, name='pump_I')
            awg_sched.add_analog_channel(2, name='pump_Q')
            awg_sched.add_analog_channel(3, name='Cavity_I')
            awg_sched.add_analog_channel(4, name='Cavity_Q')
            
            awg_sched.add_digital_channel(1, name='pump_enable', polarity='Pos', HW_offset_on=0, HW_offset_off=0)
            awg_sched.add_digital_channel(2, name='blank1', polarity='Pos', HW_offset_on=0, HW_offset_off=0)
            awg_sched.add_digital_channel(3, name='Cavity_enable', polarity='Pos', HW_offset_on=0, HW_offset_off=0)
            awg_sched.add_digital_channel(4, name='blank2', polarity='Pos', HW_offset_on=0, HW_offset_off=0)
            
            cavity_I      = awg_sched.analog_channels['Cavity_I']
            cavity_Q      = awg_sched.analog_channels['Cavity_Q']
            cavity_marker = awg_sched.digital_channels['Cavity_enable']
            pump_I        = awg_sched.analog_channels['pump_I']
            pump_Q        = awg_sched.analog_channels['pump_Q']
            pump_marker   = awg_sched.digital_channels['pump_enable']

            # cav pulse
            cavity_I.add_pulse(
                type='pdh_I', position=cav_position,
                amp_list = cav_amp_list, phase_list = [0,0,0],
                mod_freq = 10e6,
                time = window_time
            )
            cavity_Q.add_pulse(
                type='pdh_Q', position=cav_position,
                amp_list = cav_amp_list, phase_list = [0,0,0],
                mod_freq = 10e6,
                time = window_time
            )
            
            # pump pulse
            pump_I.add_pulse(
                type='pdh_I', position=0,
                amp_list = pump_amp_list[pind], phase_list = [0,0,0],
                mod_freq = 10e6,
                time = cycle_total_time
            )
            pump_Q.add_pulse(
                type='pdh_Q', position=0,
                amp_list = pump_amp_list[pind], phase_list = [0,0,0],
                mod_freq = 10e6,
                time = cycle_total_time
            )

            # marker settings
            cavity_marker.add_window(start_time, start_time+window_time)
            pump_marker.add_window(0, cycle_total_time)

            if first_it:
                awg_sched.plot_waveforms()
            
            [ch1, ch2, marker] = awg_sched.compile_schedule('HDAWG', ['pump_I', 'pump_Q'], ['pump_enable', 'blank1'])
            [ch3, ch4, marker2] = awg_sched.compile_schedule('HDAWG', ['Cavity_I', 'Cavity_Q'], ['Cavity_enable', 'blank2'])

            loadprog = loadprog.replace('_samples_', str(awg_sched.samples))
            hdawg.AWGs[0].load_program(loadprog)
            
            hdawg.AWGs[0].stop()
            hdawg.AWGs[0].load_waveform('0', ch1, ch2, marker)
            hdawg.AWGs[1].load_waveform('0', ch3, ch4, marker2)
            hdawg.AWGs[0].run_loop()
            hdawg.AWGs[1].run_loop()
            time.sleep(0.1)



            # Digital Filter settings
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



            I_full = np.zeros((pump_freq_points, cav_freq_points))
            Q_full = np.zeros((pump_freq_points, cav_freq_points))
            powerdat_full = np.zeros((pump_freq_points, cav_freq_points))
            phasedat_full = np.zeros((pump_freq_points, cav_freq_points))
            diff_full = np.zeros((pump_freq_points, cav_freq_points))

            I_off = np.zeros(cav_freq_points)
            Q_off = np.zeros(cav_freq_points)
            powerdat_off = np.zeros(cav_freq_points)
            phasedat_off = np.zeros(cav_freq_points)



            # substract pump off data for each vbias and pump power
            pumpgen.Output='Off'
            time.sleep(0.5)
            for find in range(cav_freq_points):
                cavitygen.Freq = cav_freqs[find]
                LO.Freq = cav_freqs[find] + exp_globals['IF']
                cavitygen.Phase = 0
                pumpgen.Phase = 0
                LO.Phase = 0

                I_window, Q_window, _, _, _ = read_and_process_JPA(card, settings, plot=first_it, IQstorage = True)

                I_sig, Q_sig = [np.mean(I_window), np.mean(Q_window)]

                I_off[find] = I_sig
                Q_off[find] = Q_sig
                powerdat_off[find] = V_to_dBm(np.sqrt(I_sig**2 + Q_sig**2))
                # powerdat_off[find] = np.sqrt(I_sig**2 + Q_sig**2)
                phasedat_off[find] = np.arctan2(Q_sig,I_sig)*180/np.pi

                if first_it:
                    first_it=False

            first_it = True

            yaxis = [0]
            labels = ['Cav Freq (GHz)', 'Pump Freq (GHz)']

            full_data_off = {}
            full_data_off['xaxis'] = cav_freqs/1e9
            full_data_off['mags'] = np.reshape(powerdat_off, (1, cav_freq_points))
            full_data_off['phases'] = np.reshape(phasedat_off, (1, cav_freq_points))
            full_data_off['I'] = I_off
            full_data_off['Q'] = Q_off

            single_data_off = {}
            single_data_off['xaxis'] = cav_freqs/1e9
            single_data_off['mag'] = powerdat_off
            single_data_off['phase'] = phasedat_off

            simplescan_plot(full_data_off, single_data_off, yaxis, filename+'_off', labels, identifier='', fig_num=1)
            plt.savefig(os.path.join(saveDir, filename+'_off.png'), dpi = 150)
                

            
            # Ready to do actual scans
            pumpgen.Output = 'On'
            time.sleep(0.1)
            for pfind in range(pump_freq_points):
                pumpgen.Freq = pump_freqs[pfind]
                time.sleep(0.1)

                for find in range(cav_freq_points):
                    cavitygen.Freq = cav_freqs[find]
                    LO.Freq = cav_freqs[find] + exp_globals['IF']
                    cavitygen.Phase = 0
                    pumpgen.Phase = 0
                    LO.Phase = 0
                    time.sleep(0.1)

                    I_window, Q_window, _, _, _ = read_and_process_JPA(card, settings, plot=first_it, IQstorage = True)

                    I_sig, Q_sig = [np.mean(I_window), np.mean(Q_window)]

                    I_full[pfind, find] = I_sig
                    Q_full[pfind, find] = Q_sig
                    powerdat_full[pfind, find] = V_to_dBm(np.sqrt(I_sig**2 + Q_sig**2))
                    # powerdat_full[pfind, find] = np.sqrt(I_sig**2 + Q_sig**2)
                    phasedat_full[pfind, find] = np.arctan2(Q_sig, I_sig)*180/np.pi

                    if first_it:
                        first_it = False

                print("Requested:", pump_freqs[pfind])
                print("Actual:", pumpgen.Freq)
                
                diff_full[pfind] = powerdat_full[pfind] - powerdat_off
    

                ## Save Full data
                full_data = {}
                full_data['xaxis'] = cav_freqs/1e9
                full_data['pump_freqs'] = pump_freqs[0:pfind+1]/1e9
                full_data['mags'] = diff_full[0:pfind+1] #powerdat_full[0:pfind+1]
                full_data['phases'] = phasedat_full[0:pfind+1]
                full_data['abs_power'] = powerdat_full[0:pfind+1]
                full_data['I'] = I_full[0:pfind+1]
                full_data['Q'] = Q_full[0:pfind+1]

                single_data = {}
                single_data['xaxis'] = cav_freqs/1e9
                single_data['mag'] = powerdat_full[pfind, :]
                single_data['phase'] = phasedat_full[pfind, :]

                yaxis = pump_freqs[0:pfind+1]
                labels = ['Cav Freq (GHz)', 'Pump Freq (GHz)']
                simplescan_plot(full_data, single_data, yaxis, filename, labels, identifier='', fig_num=1, vmin=-5, vmax=15)
                plt.savefig(os.path.join(saveDir, filename+'.png'), dpi = 150)
            
            userfuncs.SaveFull(saveDir, filename, ['full_data', 'full_data_off', 'JPA_biass', 'pump_powers', 'current_JPA_bias', 'current_pump_power'], 
                               locals(), expsettings=settings, instruments=instruments, saveHWsettings=True)


    tstop = time.time()
    print('elapsed time = ' + str(tstop-tstart))
       
    cavitygen.Output = 'Off'
    pumpgen.Output = 'Off'
    LO.Output = 'Off'
    
    return full_data, full_data_off