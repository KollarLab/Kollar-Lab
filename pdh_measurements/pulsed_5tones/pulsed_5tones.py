import os
import time

import matplotlib.pyplot as plt
import mplcursors
import numpy as np
import scipy.signal as signal

import userfuncs
from utility.measurement_helpers import configure_card
from utility.plotting_tools import simplescan_plot_5toneDDC
from pdh_measurements.utility.measurement_helpers_pdh import estimate_time
from pdh_measurements.utility.measurement_helpers_pdh import get_amp_comps
from pdh_measurements.utility.measurement_helpers_pdh import read_and_process_5toneDDC
from pdh_measurements.utility.measurement_helpers_pdh import total_power
from pdh_measurements.utility.scheduler_pdh import scheduler_pdh


TONE_ORDER = ['lsb2', 'lsb1', 'carr', 'usb1', 'usb2']
TONE_INDEX = {'lsb2': -2, 'lsb1': -1, 'carr': 0, 'usb1': 1, 'usb2': 2}


def get_default_settings():
    settings = {}
    settings['scanname'] = 'BareCavity_5toneScan_'
    settings['meas_type'] = 'pulsed_5tones'

    settings['start_freq'] = 6.04e9
    settings['stop_freq'] = 6.14e9
    settings['freq_points'] = 251

    settings['power_points'] = 1
    settings['lsb2_power_start'] = -55
    settings['lsb2_power_stop'] = -55
    settings['lsb1_power_start'] = -45
    settings['lsb1_power_stop'] = -45
    settings['carrier_power_start'] = -45
    settings['carrier_power_stop'] = -45
    settings['usb1_power_start'] = -45
    settings['usb1_power_stop'] = -45
    settings['usb2_power_start'] = -55
    settings['usb2_power_stop'] = -55

    # Fixed order: [lsb2, lsb1, carrier, usb1, usb2]. Phases are in units of pi.
    settings['phase_list'] = [0, 1, 0, 0, 0]
    settings['mod_freq'] = 20e6
    settings['ddc_cutoff'] = 2e6

    settings['segments'] = 1
    settings['reads'] = 1
    settings['averages'] = 1e3
    settings['subtract_background'] = False
    settings['store_full_trace_all_segments'] = False

    settings['Qbit_power'] = -20
    settings['Qbit_freq'] = 5e9
    settings['Quasi_CW'] = False
    settings['plot_awg_waveforms'] = True
    settings['hdawg_program_file'] = r'C:\Users\BF2-meas\Documents\GitHub\Kollar-Lab\pulsed_measurements\HDAWG_sequencer_codes\hdawg_placeholder_4channels.cpp'
    return settings


def wrap_phase(phase, center=0):
    '''Wrap phase to [center-pi, center+pi).'''
    return (phase-center+np.pi) % (2*np.pi)-np.pi+center


def compute_five_tone_observables(I_lsb2, Q_lsb2,
                                  I_lsb1, Q_lsb1,
                                  I_carr, Q_carr,
                                  I_usb1, Q_usb1,
                                  I_usb2, Q_usb2):
    '''
    Compute the inner three-tone and five-tone scissors observables from IQ.

    Every expression below is written directly in I and Q.  No arctangent is
    used for S1 or Gamma.  Arctangent is used only for the comparison curves
    Sigma1 and gamma.
    '''
    # Existing three-tone PDH-like observable from n=(-1, 0, +1).
    epsilon_I = (I_carr*I_usb1 + I_carr*I_lsb1
                 + Q_carr*Q_usb1 + Q_carr*Q_lsb1)
    epsilon_Q = (-I_carr*Q_usb1 + Q_carr*I_usb1
                 + I_carr*Q_lsb1 - Q_carr*I_lsb1)

    # z0^2 = carrier_square_I + i*carrier_square_Q.
    carrier_square_I = I_carr**2-Q_carr**2
    carrier_square_Q = 2*I_carr*Q_carr

    # conj(z_-1)*conj(z_+1) = inner_pair_I - i*inner_pair_Q.
    inner_pair_I = I_lsb1*I_usb1-Q_lsb1*Q_usb1
    inner_pair_Q = I_lsb1*Q_usb1+Q_lsb1*I_usb1

    # S1 = z0^2*conj(z_-1)*conj(z_+1).
    S1_I = carrier_square_I*inner_pair_I + carrier_square_Q*inner_pair_Q
    S1_Q = carrier_square_Q*inner_pair_I - carrier_square_I*inner_pair_Q

    # conj(z_-2)*conj(z_+2) = outer_pair_I - i*outer_pair_Q.
    outer_pair_I = I_lsb2*I_usb2-Q_lsb2*Q_usb2
    outer_pair_Q = I_lsb2*Q_usb2+Q_lsb2*I_usb2

    # S2 = z0^2*conj(z_-2)*conj(z_+2).
    S2_I = carrier_square_I*outer_pair_I + carrier_square_Q*outer_pair_Q
    S2_Q = carrier_square_Q*outer_pair_I - carrier_square_I*outer_pair_Q

    # Square S1 twice, keeping the construction explicitly in I and Q.
    S1_squared_I = S1_I**2-S1_Q**2
    S1_squared_Q = 2*S1_I*S1_Q
    S1_fourth_I = S1_squared_I**2-S1_squared_Q**2
    S1_fourth_Q = 2*S1_squared_I*S1_squared_Q

    # Gamma = S1^4*conj(S2). Its phase is gamma = 4*Sigma1-Sigma2.
    Gamma_I = S1_fourth_I*S2_I + S1_fourth_Q*S2_Q
    Gamma_Q = S1_fourth_Q*S2_I - S1_fourth_I*S2_Q

    phase_lsb2 = np.arctan2(Q_lsb2, I_lsb2)
    phase_lsb1 = np.arctan2(Q_lsb1, I_lsb1)
    phase_carr = np.arctan2(Q_carr, I_carr)
    phase_usb1 = np.arctan2(Q_usb1, I_usb1)
    phase_usb2 = np.arctan2(Q_usb2, I_usb2)

    sigma1_arctan = 2*phase_carr-phase_lsb1-phase_usb1
    sigma1_degree = wrap_phase(sigma1_arctan, np.pi)*180/np.pi

    gamma_arctan = (phase_lsb2-4*phase_lsb1+6*phase_carr
                    -4*phase_usb1+phase_usb2)
    gamma_degree = wrap_phase(gamma_arctan, 0)*180/np.pi

    phase_differences = np.array([
        wrap_phase(phase_lsb2-phase_carr, 0)/np.pi,
        wrap_phase(phase_lsb1-phase_carr, 0)/np.pi,
        wrap_phase(phase_usb1-phase_carr, 0)/np.pi,
        wrap_phase(phase_usb2-phase_carr, 0)/np.pi,
    ])

    output = {}
    output['epsilon_I'] = epsilon_I
    output['epsilon_Q'] = epsilon_Q
    output['S1_I'] = S1_I
    output['S1_Q'] = S1_Q
    output['S2_I'] = S2_I
    output['S2_Q'] = S2_Q
    output['Gamma_I'] = Gamma_I
    output['Gamma_Q'] = Gamma_Q
    output['sigma1_degree'] = sigma1_degree
    output['gamma_degree'] = gamma_degree
    output['phase_differences_pi'] = phase_differences
    return output

def extract_ground_observables(IQdat):
    
    I_carr_g, Q_carr_g = IQdat['I_carr_g'][0, :, 0], IQdat['Q_carr_g'][0, :, 0]   
    I_usb1_g, Q_usb1_g = IQdat['I_usb1_g'][0, :, 0], IQdat['Q_usb1_g'][0, :, 0]
    I_lsb1_g, Q_lsb1_g = IQdat['I_lsb1_g'][0, :, 0], IQdat['Q_lsb1_g'][0, :, 0]
    I_usb2_g, Q_usb2_g = IQdat['I_usb2_g'][0, :, 0], IQdat['Q_usb2_g'][0, :, 0]
    I_lsb2_g, Q_lsb2_g = IQdat['I_lsb2_g'][0, :, 0], IQdat['Q_lsb2_g'][0, :, 0]
    
    carr_IQ_data = np.array([I_carr_g, Q_carr_g])
    lsb1_IQ_data = np.array([I_lsb1_g, Q_lsb1_g])
    usb1_IQ_data = np.array([I_usb1_g, Q_usb1_g])
    lsb2_IQ_data = np.array([I_lsb2_g, Q_lsb2_g])
    usb2_IQ_data = np.array([I_usb2_g, Q_usb2_g])
    
    pdhI_g = I_carr_g*I_usb1_g + I_carr_g*I_lsb1_g + Q_carr_g*Q_usb1_g + Q_carr_g*Q_lsb1_g
    pdhQ_g = -I_carr_g*Q_usb1_g + Q_carr_g*I_usb1_g + I_carr_g*Q_lsb1_g - Q_carr_g*I_lsb1_g
    pdh_IQ_data = np.array([pdhI_g, pdhQ_g])

    ############################################################################# using zs
    z_carr = carr_IQ_data[0] + 1j*carr_IQ_data[1]
    z_usb1 = usb1_IQ_data[0] + 1j*usb1_IQ_data[1]
    z_lsb1 = lsb1_IQ_data[0] + 1j*lsb1_IQ_data[1]
    z_usb2 = usb2_IQ_data[0] + 1j*usb2_IQ_data[1]
    z_lsb2 = lsb2_IQ_data[0] + 1j*lsb2_IQ_data[1]

    B1_plus = z_carr * np.conj(z_usb1)
    B1_minus = z_lsb1 * np.conj(z_carr)
    B2_plus = z_carr * np.conj(z_usb2)
    B2_minus = z_lsb2 * np.conj(z_carr)

    BigS = B1_plus * np.conj(B1_minus)
    # sigma_degree =  np.unwrap(np.angle(BigS)) * 180 / np.pi
    sigma_degree =  (np.unwrap(np.angle(B1_plus)) + np.unwrap(np.angle(np.conj(B1_minus))) ) * 180 / np.pi


    BigGamma = (B1_plus * np.conj(B1_minus))**4 * (np.conj(B2_plus) * B2_minus)
    # gamma_degree = np.unwrap(np.angle(BigGamma)) * 180 / np.pi
    gamma_degree = (4*(np.unwrap(np.angle(B1_plus)) + np.unwrap(np.angle(np.conj(B1_minus)))) + (np.unwrap(np.angle(B2_minus)) + np.unwrap(np.angle(np.conj(B2_plus))))) * 180 / np.pi


    BigS_I = np.real(BigS)
    BigS_Q = np.imag(BigS)
    BigS_IQ_data = np.array([BigS_I, BigS_Q])

    BigGamma_I = np.real(BigGamma)
    BigGamma_Q = np.imag(BigGamma)
    BigGamma_IQ_data = np.array([BigGamma_I, BigGamma_Q])
    
    usb1_carr_phase = z_usb1 * np.conj(z_carr)
    lsb1_carr_phase = z_carr * np.conj(z_lsb1)
    usb2_carr_phase = z_usb2 * np.conj(z_carr)
    lsb2_carr_phase = z_carr * np.conj(z_lsb2)

    usb1_phase_diff = np.unwrap(np.angle(usb1_carr_phase)) / np.pi
    lsb1_phase_diff = np.unwrap(np.angle(lsb1_carr_phase)) / np.pi
    usb2_phase_diff = np.unwrap(np.angle(usb2_carr_phase)) / np.pi
    lsb2_phase_diff = np.unwrap(np.angle(lsb2_carr_phase)) / np.pi
    
    phase_diff_arr1 = np.array([usb1_phase_diff, lsb1_phase_diff])
    phase_diff_arr2 = np.array([usb2_phase_diff, lsb2_phase_diff])

    mean_usbc1 = np.mean(usb1_phase_diff)
    mean_usbc2 = np.mean(usb2_phase_diff)
    mean_lsbc1 = np.mean(lsb1_phase_diff)
    mean_lsbc2 = np.mean(lsb2_phase_diff)
    
    usbc1_corr = -mean_usbc1 ## [(usb+corr) - carr] = 0 | corr = -usb + carr = -[usb-corr] = -usbc
    lsbc1_corr = 1 + mean_lsbc1 ## [carr - (lsb+corr)] = -1 | corr = 1 + carr - lsb = 1 + [carr - lsb] = 1 + lsbc
    usbc2_corr = -mean_usbc2 ## [(usb+corr) - carr] = 0 | corr = -usb + carr = -[usb-corr] = -usbc
    lsbc2_corr = mean_lsbc2 ## [-(lsb+corr) + carr] = 0 | corr = -lsb + carr = [carr - lsb] = lsbc
    
    mean_arr1 = np.array([mean_usbc1, mean_lsbc1])
    mean_arr2 = np.array([mean_usbc2, mean_lsbc2])
    
    corr_arr1 = np.array([usbc1_corr, lsbc1_corr])
    corr_arr2 = np.array([usbc2_corr, lsbc2_corr])
    
    ############################################################################
    
    output = {}
    output['pdh_IQ'] = pdh_IQ_data
    output['BigS_IQ'] = BigS_IQ_data
    output['sigma_degree'] = sigma_degree
    output['gamma_degree'] = gamma_degree
    output['phase_diff_arr1'] = phase_diff_arr1
    output['phase_diff_arr2'] = phase_diff_arr2
    output['mean_arr1'] = mean_arr1
    output['mean_arr2'] = mean_arr2
    output['corr_arr1'] = corr_arr1
    output['corr_arr2'] = corr_arr2
    
    return output
    


def pulsed_5tones(instruments, settings):
    cavitygen = instruments['cavitygen']
    qubitgen = instruments['qubitgen']
    card = instruments['card']
    hdawg = instruments['AWG']
    LO = instruments['LO']

    exp_globals = settings['exp_globals']
    exp_settings = settings['exp_settings']

    stamp = userfuncs.timestamp()
    saveDir = userfuncs.saveDir(settings)
    filename = exp_settings['scanname']+'_'+stamp

    start_freq = exp_settings['start_freq']
    stop_freq = exp_settings['stop_freq']
    freq_points = int(exp_settings['freq_points'])
    freqs = np.round(np.linspace(start_freq, stop_freq, freq_points), -3)

    cavitygen.freq = freqs[0]
    cavitygen.phase = 0
    cavitygen.enable_pulse()
    cavitygen.enable_IQ()

    IF = exp_globals['IF']
    LO.power = 12
    LO.freq = freqs[0]-IF
    LO.phase = 0

    Qbit_Attenuation = exp_globals['Qbit_Attenuation']
    qubitgen.freq = exp_settings['Qbit_freq']
    qubitgen.power = exp_settings['Qbit_power']+Qbit_Attenuation
    if exp_settings['Quasi_CW']:
        qubitgen.disable_pulse()
        qubitgen.disable_IQ()
    else:
        qubitgen.enable_pulse()
        qubitgen.enable_IQ()

    configure_card(card, settings)

    phase_list = exp_settings['phase_list']
    if len(phase_list) != 5:
        raise ValueError('phase_list must be [lsb2, lsb1, carrier, usb1, usb2].')
    mod_freq = exp_settings['mod_freq']
    power_points = int(exp_settings['power_points'])
    CAV_Attenuation = exp_globals['CAV_Attenuation']

    lsb2_powers = np.round(np.linspace(exp_settings['lsb2_power_start'], exp_settings['lsb2_power_stop'], power_points), 2)
    lsb1_powers = np.round(np.linspace(exp_settings['lsb1_power_start'], exp_settings['lsb1_power_stop'], power_points), 2)
    carr_powers = np.round(np.linspace(exp_settings['carrier_power_start'], exp_settings['carrier_power_stop'], power_points), 2)
    usb1_powers = np.round(np.linspace(exp_settings['usb1_power_start'], exp_settings['usb1_power_stop'], power_points), 2)
    usb2_powers = np.round(np.linspace(exp_settings['usb2_power_start'], exp_settings['usb2_power_stop'], power_points), 2)

    power_axes = {}
    power_axes['lsb2'] = lsb2_powers
    power_axes['lsb1'] = lsb1_powers
    power_axes['carr'] = carr_powers
    power_axes['usb1'] = usb1_powers
    power_axes['usb2'] = usb2_powers

    program_file = exp_settings.get('hdawg_program_file', get_default_settings()['hdawg_program_file'])
    with open(program_file, 'r') as progFile:
        rawprog = progFile.read()

    measurement_pulse = exp_globals['measurement_pulse']
    qubit_pulse = exp_globals['qubit_pulse']
    start_time = measurement_pulse['meas_pos']
    window_time = measurement_pulse['meas_window']

    awg_sched = scheduler_pdh(total_time=start_time+2*window_time, sample_rate=2.4e9)
    awg_sched.add_analog_channel(1, name='Qubit_I')
    awg_sched.add_analog_channel(2, name='Qubit_Q')
    awg_sched.add_analog_channel(3, name='Cavity_I')
    awg_sched.add_analog_channel(4, name='Cavity_Q')
    awg_sched.add_digital_channel(1, name='Qubit_enable', polarity='Pos', HW_offset_on=0, HW_offset_off=0)
    awg_sched.add_digital_channel(2, name='blank1', polarity='Pos', HW_offset_on=0, HW_offset_off=0)
    awg_sched.add_digital_channel(3, name='Cavity_enable', polarity='Pos', HW_offset_on=0, HW_offset_off=0)
    awg_sched.add_digital_channel(4, name='blank2', polarity='Pos', HW_offset_on=0, HW_offset_off=0)

    # Five signed IFs. A negative lsb2 IF is valid and must keep its sine sign.
    ddc_frequencies = {}
    ddc_frequencies['lsb2'] = IF-2*mod_freq
    ddc_frequencies['lsb1'] = IF-mod_freq
    ddc_frequencies['carr'] = IF
    ddc_frequencies['usb1'] = IF+mod_freq
    ddc_frequencies['usb2'] = IF+2*mod_freq

    for tone in TONE_ORDER:
        if np.abs(ddc_frequencies[tone]) >= card.sampleRate/2:
            raise ValueError('{} DDC frequency ({:.3f} MHz) is outside the digitizer Nyquist band.'.format(
                tone, ddc_frequencies[tone]/1e6))

    # ddc_cutoff = np.abs(exp_settings.get('ddc_cutoff', 2e6))
    ddc_cutoff = np.abs(exp_globals['ddc_config']['cutoff'])
    if ddc_cutoff >= mod_freq/2:
        raise ValueError('ddc_cutoff must be below mod_freq/2 so adjacent tones do not overlap.')
    filter_N = exp_globals['ddc_config']['order']
    filter_rs = exp_globals['ddc_config']['stop_atten']
    settings['LPF'] = signal.cheby2(filter_N, filter_rs, ddc_cutoff,
                                    btype='low', analog=False, output='sos',
                                    fs=card.sampleRate)

    xaxis = np.arange(0, card.samples, 1)/card.sampleRate
    settings['digLO_sin_lsb2'] = np.sin(2*np.pi*ddc_frequencies['lsb2']*xaxis)
    settings['digLO_cos_lsb2'] = np.cos(2*np.pi*ddc_frequencies['lsb2']*xaxis)
    settings['digLO_sin_lsb1'] = np.sin(2*np.pi*ddc_frequencies['lsb1']*xaxis)
    settings['digLO_cos_lsb1'] = np.cos(2*np.pi*ddc_frequencies['lsb1']*xaxis)
    settings['digLO_sin_carr'] = np.sin(2*np.pi*ddc_frequencies['carr']*xaxis)
    settings['digLO_cos_carr'] = np.cos(2*np.pi*ddc_frequencies['carr']*xaxis)
    settings['digLO_sin_usb1'] = np.sin(2*np.pi*ddc_frequencies['usb1']*xaxis)
    settings['digLO_cos_usb1'] = np.cos(2*np.pi*ddc_frequencies['usb1']*xaxis)
    settings['digLO_sin_usb2'] = np.sin(2*np.pi*ddc_frequencies['usb2']*xaxis)
    settings['digLO_cos_usb2'] = np.cos(2*np.pi*ddc_frequencies['usb2']*xaxis)

    print('Five-tone order: [lsb2, lsb1, carrier, usb1, usb2]')
    print('Signed DDC frequencies (MHz):', [ddc_frequencies[tone]/1e6 for tone in TONE_ORDER])
    print('DDC cutoff (MHz):', ddc_cutoff/1e6)

    segments = int(card.segments)
    data_shape = (power_points, len(freqs), segments)

    I_g = {tone: np.zeros(data_shape) for tone in TONE_ORDER}
    Q_g = {tone: np.zeros(data_shape) for tone in TONE_ORDER}
    I_e = {tone: np.zeros(data_shape) for tone in TONE_ORDER}
    Q_e = {tone: np.zeros(data_shape) for tone in TONE_ORDER}
    magnitude_g = {tone: np.zeros(data_shape) for tone in TONE_ORDER}
    phase_g = {tone: np.zeros(data_shape) for tone in TONE_ORDER}
    magnitude_e = {tone: np.zeros(data_shape) for tone in TONE_ORDER}
    phase_e = {tone: np.zeros(data_shape) for tone in TONE_ORDER}

    tstart_all = time.time()
    first_acquisition = True

    for pind in range(power_points):
        lsb2_power = lsb2_powers[pind]
        lsb1_power = lsb1_powers[pind]
        carr_power = carr_powers[pind]
        usb1_power = usb1_powers[pind]
        usb2_power = usb2_powers[pind]
        power_list = [lsb2_power, lsb1_power, carr_power, usb1_power, usb2_power]

        total_comp_power = total_power(power_list)+10
        if total_comp_power > 0:
            gen_power = total_comp_power
        else:
            gen_power = 0
        amp_list = get_amp_comps(power_list, gen_power)
        source_power = gen_power+CAV_Attenuation
        if source_power > 10:
            raise ValueError('SGS power of {} dBm is too high.'.format(source_power))

        awg_sched.reset()
        cavity_I = awg_sched.analog_channels['Cavity_I']
        cavity_Q = awg_sched.analog_channels['Cavity_Q']
        cavity_marker = awg_sched.digital_channels['Cavity_enable']

        cavity_I.add_pulse('five_tone_I', position=start_time,
                           amp_list=amp_list, phase_list=phase_list,
                           mod_freq=mod_freq, time=window_time)
        cavity_Q.add_pulse('five_tone_Q', position=start_time,
                           amp_list=amp_list, phase_list=phase_list,
                           mod_freq=mod_freq, time=window_time)
        cavity_marker.add_window(start_time, start_time+window_time)

        waveform_peak = max(np.max(np.abs(cavity_I.wave_array)),
                            np.max(np.abs(cavity_Q.wave_array)))
        if waveform_peak > 1:
            raise ValueError('Five-tone AWG waveform peak is {:.3f}, above the normalized limit of 1. Increase generator power or reduce component powers.'.format(waveform_peak))

        qubit_I = awg_sched.analog_channels['Qubit_I']
        qubit_marker = awg_sched.digital_channels['Qubit_enable']
        delay = qubit_pulse['delay']
        sigma = qubit_pulse['sigma']
        num_sigma = qubit_pulse['num_sigma']
        qubit_position = start_time-delay-num_sigma*sigma-qubit_pulse['hold_time']
        qubit_I.add_pulse('gaussian_square', position=qubit_position,
                          amplitude=qubit_pulse['piAmp'],
                          length=qubit_pulse['hold_time'],
                          ramp_sigma=sigma, num_sigma=num_sigma)
        qubit_marker.add_window(qubit_position-160e-9,
                                qubit_position+2*160e-9+qubit_pulse['hold_time'])

        if exp_settings.get('plot_awg_waveforms', True):
            awg_sched.plot_waveforms()

        ch1, ch2, marker = awg_sched.compile_schedule('HDAWG', ['Qubit_I', 'Qubit_Q'], ['Qubit_enable', 'blank1'])
        ch3, ch4, marker2 = awg_sched.compile_schedule('HDAWG', ['Cavity_I', 'Cavity_Q'], ['Cavity_enable', 'blank2'])
        loadprog = rawprog.replace('_samples_', str(awg_sched.samples))
        hdawg.AWGs[0].load_program(loadprog)
        hdawg.AWGs[0].load_waveform('0', ch1, ch2, marker)
        hdawg.AWGs[1].load_waveform('0', ch3, ch4, marker2)
        hdawg.AWGs[0].run_loop()
        hdawg.AWGs[1].run_loop()
        time.sleep(0.2)

        cavitygen.power = source_power
        print('Current powers [lsb2, lsb1, carrier, usb1, usb2]:', power_list,
              '| SGS:', source_power, '| AWG peak:', np.round(waveform_peak, 4))

        for find in range(len(freqs)):
            first_start = time.time()
            freq = freqs[find]
            cavitygen.freq = freq
            # cavitygen.phase = 0
            cavitygen.output = 'On'
            LO.freq = freq-IF
            # LO.phase = 0
            LO.output = 'On'

            time.sleep(0.2)

            qubitgen.output = 'Off'
            lsb2_data_g, lsb1_data_g, carr_data_g, usb1_data_g, usb2_data_g, xaxis_g = read_and_process_5toneDDC(
                card, settings, plot=first_acquisition, IQstorage=True)

            if exp_settings['subtract_background']:
                cavitygen.output = 'Off'
                time.sleep(0.05)
                lsb2_data_b, lsb1_data_b, carr_data_b, usb1_data_b, usb2_data_b, xaxis_b = read_and_process_5toneDDC(
                    card, settings, plot=False, IQstorage=True)
                cavitygen.output = 'On'
                time.sleep(0.05)
            else:
                lsb2_data_b = None
                lsb1_data_b = None
                carr_data_b = None
                usb1_data_b = None
                usb2_data_b = None

            qubitgen.output = 'On'
            qubitgen.phase = 0
            time.sleep(0.1)
            lsb2_data_e, lsb1_data_e, carr_data_e, usb1_data_e, usb2_data_e, xaxis_e = read_and_process_5toneDDC(
                card, settings, plot=False, IQstorage=True)

            ground_data = {}
            ground_data['lsb2'] = lsb2_data_g
            ground_data['lsb1'] = lsb1_data_g
            ground_data['carr'] = carr_data_g
            ground_data['usb1'] = usb1_data_g
            ground_data['usb2'] = usb2_data_g

            excited_data = {}
            excited_data['lsb2'] = lsb2_data_e
            excited_data['lsb1'] = lsb1_data_e
            excited_data['carr'] = carr_data_e
            excited_data['usb1'] = usb1_data_e
            excited_data['usb2'] = usb2_data_e

            background_data = {}
            background_data['lsb2'] = lsb2_data_b
            background_data['lsb1'] = lsb1_data_b
            background_data['carr'] = carr_data_b
            background_data['usb1'] = usb1_data_b
            background_data['usb2'] = usb2_data_b

            for tone in TONE_ORDER:
                if exp_settings['subtract_background']:
                    I_background = np.mean(background_data[tone]['I_window'], axis=1)
                    Q_background = np.mean(background_data[tone]['Q_window'], axis=1)
                else:
                    I_background = 0
                    Q_background = 0

                I_final_g = np.mean(ground_data[tone]['I_window'], axis=1)-I_background
                Q_final_g = np.mean(ground_data[tone]['Q_window'], axis=1)-Q_background
                I_final_e = np.mean(excited_data[tone]['I_window'], axis=1)-I_background
                Q_final_e = np.mean(excited_data[tone]['Q_window'], axis=1)-Q_background

                I_g[tone][pind, find, :] = I_final_g
                Q_g[tone][pind, find, :] = Q_final_g
                I_e[tone][pind, find, :] = I_final_e
                Q_e[tone][pind, find, :] = Q_final_e
                magnitude_g[tone][pind, find, :] = np.sqrt(I_final_g**2+Q_final_g**2)
                phase_g[tone][pind, find, :] = np.arctan2(Q_final_g, I_final_g)*180/np.pi
                magnitude_e[tone][pind, find, :] = np.sqrt(I_final_e**2+Q_final_e**2)
                phase_e[tone][pind, find, :] = np.arctan2(Q_final_e, I_final_e)*180/np.pi

            if first_acquisition:
                estimate_time(first_start, time.time(), power_points*len(freqs))
                first_acquisition = False

    observables_g = compute_five_tone_observables(
        I_g['lsb2'], Q_g['lsb2'], I_g['lsb1'], Q_g['lsb1'],
        I_g['carr'], Q_g['carr'], I_g['usb1'], Q_g['usb1'],
        I_g['usb2'], Q_g['usb2'])
    observables_e = compute_five_tone_observables(
        I_e['lsb2'], Q_e['lsb2'], I_e['lsb1'], Q_e['lsb1'],
        I_e['carr'], Q_e['carr'], I_e['usb1'], Q_e['usb1'],
        I_e['usb2'], Q_e['usb2'])

    IQdat = {}
    for tone in TONE_ORDER:
        IQdat['I_'+tone+'_g'] = I_g[tone]
        IQdat['Q_'+tone+'_g'] = Q_g[tone]
        IQdat['I_'+tone+'_e'] = I_e[tone]
        IQdat['Q_'+tone+'_e'] = Q_e[tone]

    powerdat = {}
    phasedat = {}
    for tone in TONE_ORDER:
        powerdat[tone+'_g'] = magnitude_g[tone]
        powerdat[tone+'_e'] = magnitude_e[tone]
        phasedat[tone+'_g'] = phase_g[tone]
        phasedat[tone+'_e'] = phase_e[tone]

    full_data = {}
    full_data['xaxis'] = freqs/1e9
    full_data['tone_order'] = TONE_ORDER
    full_data['tone_index'] = TONE_INDEX
    full_data['signed_ddc_frequencies_Hz'] = ddc_frequencies
    full_data['powerdat'] = powerdat
    full_data['phasedat'] = phasedat
    full_data['observables_g'] = observables_g
    full_data['observables_e'] = observables_e

    if freq_points > 1:
        plot_data = {'xaxis': freqs/1e9}
        single_data = {'xaxis': freqs/1e9}
        for tone in TONE_ORDER:
            plot_data['mags_'+tone] = magnitude_g[tone][:, :, 0]
            plot_data['phases_'+tone] = phase_g[tone][:, :, 0]
            single_data['mags_'+tone] = magnitude_g[tone][-1, :, 0]
            single_data['phases_'+tone] = phase_g[tone][-1, :, 0]

        labels = ['Frequency (GHz)', 'Tone power (dBm)']
        component_fig = simplescan_plot_5toneDDC(
            plot_data, single_data, power_axes, filename+' Ground', labels,
            fig_num=15)
        component_fig.savefig(os.path.join(saveDir, filename+'_5tone_components_ground.png'), dpi=150)

        observable_x = freqs/1e9
        observable_xlabel = 'Frequency (GHz)'
        observable_slice = (power_points-1, slice(None), 0)
        phase_slice = (slice(None), power_points-1, slice(None), 0)
        
        ##################### New Fig
        
        ground_observables = extract_ground_observables(IQdat)
                      
        pdh_IQ_g            = ground_observables['pdh_IQ'] 
        BigS_IQ_g           = ground_observables['BigS_IQ'] 
        sigma_degree_g      = ground_observables['sigma_degree'] 
        gamma_degree_g      = ground_observables['gamma_degree'] 
        phase_diff_arr1_g    = ground_observables['phase_diff_arr1'] 
        phase_diff_arr2_g    = ground_observables['phase_diff_arr2'] 
        mean_arr1_g          = ground_observables['mean_arr1'] 
        mean_arr2_g          = ground_observables['mean_arr2'] 
        corr_arr1_g          = ground_observables['corr_arr1'] 
        corr_arr2_g          = ground_observables['corr_arr2'] 
        
        
        fig = plt.figure('g_compensation', figsize=(3*4, 3*2))
        plt.clf()  
        ax = plt.subplot(2, 4, 1)
        plt.plot(freqs/1e9, pdh_IQ_g[1], label=r'$\epsilon_{{Q}}$')
        plt.axhline(y = 0, linestyle = '--', label= '0')
        ax.set_xlabel('freqs (GHz)')
        ax.legend(loc = 'lower right')
        ax.grid()
        
        ax = plt.subplot(2, 4, 2)
        plt.plot(freqs/1e9, sigma_degree_g, label=r'$\Sigma$')
        plt.axhline(y = -180, linestyle = '--', label= '-180')
        ax.set_xlabel('freqs (GHz)')
        ax.legend(loc = 'lower right')
        ax.grid()
        
        ax = plt.subplot(2, 4, 3)
        plt.plot(freqs/1e9, BigS_IQ_g[1], label=r'$\mathbb{{S}}_{{Q}}$')
        plt.axhline(y = 0, linestyle = '--', label= '0')
        ax.set_xlabel('freqs (GHz)')
        ax.legend(loc = 'lower right')
        ax.grid()
    
        ax = plt.subplot(2, 4, 4)
        plt.plot(freqs/1e9, gamma_degree_g, label=r'$\gamma$ (arctan)')
        # plt.axhline(y = 0, linestyle = '--', label= '0')
        ax.set_xlabel('freqs (GHz)')
        ax.legend(loc = 'lower right')
        ax.grid()
        
        ax = plt.subplot(2, 4, 5)
        plt.plot(freqs/1e9, pdh_IQ_g[0], label=r'$\epsilon_{{I}}$')
        plt.axhline(y = 0, linestyle = '--', label= '0')
        ax.set_xlabel('freqs (GHz)')
        ax.legend(loc = 'lower right')
        ax.grid()
        
        ax = plt.subplot(2, 4, 6)
        plt.plot(freqs/1e9, BigS_IQ_g[0], label=r'$\mathbb{{S}}_{{I}}$')
        ax.set_xlabel('freqs (GHz)')
        ax.legend(loc = 'lower right')
        ax.grid()
        
        ax = plt.subplot(2, 4, 7)
        plt.plot(freqs/1e9, phase_diff_arr1_g[0], label=r'usb1-c') #, $\bar{{x}}$={mean_arr_g[0]:.4f}')
        plt.axhline(y = mean_arr1_g[0], linestyle = '--')
        plt.plot(freqs/1e9, phase_diff_arr1_g[1], label=r'lsb1-c') #, $\bar{{x}}$={mean_arr_g[1]:.4f}')
        plt.axhline(y = mean_arr1_g[1], linestyle = '--', color = 'black')
        ax.set_xlabel('freqs (GHz)')
        ax.set_title(fr"$\bar{{x}}_{{usb}}$={mean_arr1_g[0]:.4f} | $\bar{{x}}_{{lsb}}$={mean_arr1_g[1]:.4f}")
        ax.legend(loc = 'upper right')
        ax.grid()
        
        ax = plt.subplot(2, 4, 8)
        plt.plot(freqs/1e9, phase_diff_arr2_g[0], label=r'usb2-c') #, $\bar{{x}}$={mean_arr_g[0]:.4f}')
        plt.axhline(y = mean_arr2_g[0], linestyle = '--')
        plt.plot(freqs/1e9, phase_diff_arr2_g[1], label=r'lsb2-c') #, $\bar{{x}}$={mean_arr_g[1]:.4f}')
        plt.axhline(y = mean_arr2_g[1], linestyle = '--', color = 'black')
        ax.set_xlabel('freqs (GHz)')
        ax.set_title(fr"$\bar{{x}}_{{usb}}$={mean_arr2_g[0]:.4f} | $\bar{{x}}_{{lsb}}$={mean_arr2_g[1]:.4f}")
        ax.legend(loc = 'upper right')
        ax.grid()
    
        
        fig.suptitle(f'{filename} \n usb1_corr:{-corr_arr1_g[0]:.4f} | lsb1_corr: {-corr_arr1_g[1]:.4f} | usb2_corr:{-corr_arr2_g[0]:.4f} | lsb2_corr: {-corr_arr2_g[1]:.4f}')
        fig.tight_layout()
        mplcursors.cursor(fig, multiple=True)
        fig.savefig(os.path.join(saveDir, filename+'_compensation.png'), dpi = 150)
        plt.show()

    else:
        observable_x = np.arange(segments)
        observable_xlabel = 'Segment number'
        observable_slice = (power_points-1, 0, slice(None))
        phase_slice = (slice(None), power_points-1, 0, slice(None))

        fig_iq = plt.figure(1252, figsize=(13, 8))
        plt.clf()
        for index, tone in enumerate(TONE_ORDER):
            ax = fig_iq.add_subplot(2, 3, index+1)
            ax.scatter(I_g[tone][observable_slice], Q_g[tone][observable_slice], s=4, label=tone+' G')
            ax.scatter(I_e[tone][observable_slice], Q_e[tone][observable_slice], s=4, label=tone+' E')
            ax.axhline(0, color='black')
            ax.axvline(0, color='black')
            ax.set_xlabel('I')
            ax.set_ylabel('Q')
            ax.set_aspect('equal', adjustable='datalim')
            ax.grid()
            ax.legend()
        fig_iq.suptitle(filename+' five extracted IQ components')
        fig_iq.tight_layout()
        mplcursors.cursor(fig_iq, multiple=True)
        fig_iq.savefig(os.path.join(saveDir, filename+'_5tone_IQ_components.png'), dpi=150)
        plt.show()

    # fig_obs = plt.figure(1251, figsize=(14, 11))
    # plt.clf()

    # ax = fig_obs.add_subplot(3, 3, 1)
    # ax.plot(observable_x, observables_g['epsilon_Q'][observable_slice], label=r'$\epsilon_Q$')
    # ax.axhline(0, color='black', linestyle='--')
    # ax.legend()
    # ax.grid()

    # ax = fig_obs.add_subplot(3, 3, 2)
    # ax.plot(observable_x, observables_g['sigma1_degree'][observable_slice], label=r'$\Sigma_1$ (arctan)')
    # ax.legend()
    # ax.grid()

    # ax = fig_obs.add_subplot(3, 3, 3)
    # ax.plot(observable_x, observables_g['S1_Q'][observable_slice], label=r'$S_{1,Q}$')
    # ax.axhline(0, color='black', linestyle='--')
    # ax.legend()
    # ax.grid()

    # ax = fig_obs.add_subplot(3, 3, 4)
    # ax.plot(observable_x, observables_g['epsilon_I'][observable_slice], label=r'$\epsilon_I$')
    # ax.legend()
    # ax.grid()

    # ax = fig_obs.add_subplot(3, 3, 5)
    # ax.plot(observable_x, observables_g['S1_I'][observable_slice], label=r'$S_{1,I}$')
    # ax.legend()
    # ax.grid()

    # ax = fig_obs.add_subplot(3, 3, 6)
    # phase_labels = [r'$\phi_{-2}-\phi_0$', r'$\phi_{-1}-\phi_0$',
    #                 r'$\phi_{+1}-\phi_0$', r'$\phi_{+2}-\phi_0$']
    # for index, phase_label in enumerate(phase_labels):
    #     ax.plot(observable_x,
    #             observables_g['phase_differences_pi'][phase_slice][index],
    #             label=phase_label)
    # ax.set_ylabel('Phase difference / pi')
    # ax.legend(fontsize=8)
    # ax.grid()

    # ax = fig_obs.add_subplot(3, 3, 7)
    # ax.plot(observable_x, observables_g['Gamma_Q'][observable_slice], label=r'$\Gamma_Q$')
    # ax.axhline(0, color='black', linestyle='--')
    # ax.legend()
    # ax.grid()

    # ax = fig_obs.add_subplot(3, 3, 8)
    # ax.plot(observable_x, observables_g['gamma_degree'][observable_slice], label=r'$\gamma$ (arctan)')
    # ax.legend()
    # ax.grid()

    # ax = fig_obs.add_subplot(3, 3, 9)
    # ax.plot(observable_x, observables_g['Gamma_I'][observable_slice], label=r'$\Gamma_I$')
    # ax.legend()
    # ax.grid()

    # for ax in fig_obs.axes:
    #     ax.set_xlabel(observable_xlabel)
    # fig_obs.suptitle(filename+'\nInner three-tone and five-tone observables')
    # fig_obs.tight_layout()
    # mplcursors.cursor(fig_obs, multiple=True)
    # fig_obs.savefig(os.path.join(saveDir, filename+'_all_observables.png'), dpi=150)
    # plt.show()

    userfuncs.SaveFull(saveDir, filename,
                       ['power_points', 'freqs', 'xaxis', 'full_data', 'IQdat'],
                       locals(), expsettings=settings, instruments=instruments,
                       saveHWsettings=True)

    print('elapsed time = '+str(time.time()-tstart_all))
    cavitygen.output = 'Off'
    qubitgen.output = 'Off'
    LO.output = 'Off'
    return full_data
