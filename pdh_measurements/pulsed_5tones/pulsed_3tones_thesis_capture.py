import os
import time

import matplotlib.pyplot as plt
import numpy as np
import scipy.signal as signal

import userfuncs
from utility.measurement_helpers import configure_card
from pdh_measurements.utility.measurement_helpers_pdh import get_amp_comps
from pdh_measurements.utility.measurement_helpers_pdh import read_and_process_TripleDDC_thesis_capture
from pdh_measurements.utility.measurement_helpers_pdh import total_power
from pdh_measurements.utility.scheduler_pdh import scheduler_pdh


def get_default_settings():
    settings = {}
    settings['scanname'] = 'RoomTemp_3tone_thesis_capture'
    settings['meas_type'] = 'pulsed_3tones_thesis_capture'

    settings['start_freq'] = 6.15e9
    settings['stop_freq'] = 6.15e9
    settings['freq_points'] = 1
    settings['power_points'] = 1

    settings['lsb_power_start'] = -45
    settings['lsb_power_stop'] = -45
    settings['carrier_power_start'] = -45
    settings['carrier_power_stop'] = -45
    settings['usb_power_start'] = -45
    settings['usb_power_stop'] = -45

    # Actual SGS front-panel power. Use None to recover the automatic power
    # calculation from pulsed_3tones.
    settings['sgs_power'] = -20

    # Fixed order is [lower sideband, carrier, upper sideband].
    settings['phase_list'] = [1, 0, 0]
    settings['mod_freq'] = 20e6
    settings['tone_enable'] = [True, True, True]
    settings['signal_output'] = True
    settings['capture_label'] = 'all_tones'

    settings['segments'] = 16
    settings['reads'] = 1
    settings['averages'] = 1
    settings['subtract_background'] = False
    settings['save_intermediate_products'] = True

    settings['Qbit_power'] = -20
    settings['Qbit_freq'] = 5e9
    settings['Quasi_CW'] = False
    settings['plot_awg_waveforms'] = True
    settings['plot_capture'] = True
    settings['hdawg_program_file'] = r'C:\Users\BF2-meas\Documents\GitHub\Kollar-Lab\pulsed_measurements\HDAWG_sequencer_codes\hdawg_placeholder_4channels.cpp'

    settings['physical_connections'] = {
        'ADC_channel_1': 'mixer I output',
        'ADC_channel_2': 'mixer Q output',
    }
    settings['software_return_order'] = [
        'card_return_0 = ADC channel 1',
        'card_return_1 = ADC channel 2',
    ]
    settings['room_temperature_path_notes'] = (
        'Replace with the actual source, mixer, attenuation, amplification, '
        'filter and cable connections used for this capture.')
    return settings


def pulsed_3tones_thesis_capture(instruments, settings):
    cavitygen = instruments['cavitygen']
    qubitgen = instruments['qubitgen']
    card = instruments['card']
    hdawg = instruments['AWG']
    LO = instruments['LO']

    exp_globals = settings['exp_globals']
    exp_settings = settings['exp_settings']

    stamp = userfuncs.timestamp()
    saveDir = userfuncs.saveDir(settings)
    filename = (exp_settings['scanname']+'_'+
                exp_settings['capture_label']+'_'+stamp)

    start_freq = exp_settings['start_freq']
    stop_freq = exp_settings['stop_freq']
    freq_points = int(exp_settings['freq_points'])
    freqs = np.round(np.linspace(start_freq, stop_freq, freq_points), -3)
    if freq_points != 1:
        raise ValueError(
            'The thesis capture retains every shot and is intentionally a '
            'single-frequency acquisition. Set freq_points=1.')
    carrier_freq = freqs[0]

    if int(exp_settings['segments']) < 1:
        raise ValueError('segments must be at least one.')
    if int(exp_settings['averages']) != 1:
        raise ValueError('Use averages=1 to retain individual shots.')
    if int(exp_settings['reads']) != 1:
        raise ValueError('Use reads=1 for this single retained batch.')
    if exp_settings['subtract_background']:
        raise ValueError(
            'Use subtract_background=False. Take a separate signal-off file.')

    phase_list = exp_settings['phase_list']
    tone_enable = exp_settings['tone_enable']
    if len(phase_list) != 3 or len(tone_enable) != 3:
        raise ValueError(
            'phase_list and tone_enable must be [lsb, carrier, usb].')
    mod_freq = float(exp_settings['mod_freq'])
    IF = float(exp_globals['IF'])

    configure_card(card, settings)
    if list(card.activeChannels) != [1, 2]:
        raise ValueError(
            'This capture expects ADC channels [1, 2] in that return order.')
    if IF-mod_freq <= 0:
        raise ValueError(
            'Use IF > mod_freq so this capture matches the positive-IF '
            'three-tone convention used by pulsed_3tones.')
    if IF+mod_freq >= card.sampleRate/2:
        raise ValueError('The upper sideband exceeds digitizer Nyquist.')

    ddc_cutoff = np.abs(float(exp_globals['ddc_config']['cutoff']))
    if ddc_cutoff <= 0 or ddc_cutoff >= mod_freq/2:
        raise ValueError(
            'The DDC cutoff must be positive and below mod_freq/2.')
    filter_N = exp_globals['ddc_config']['order']
    filter_rs = exp_globals['ddc_config']['stop_atten']
    settings['LPF'] = signal.cheby2(
        filter_N, filter_rs, ddc_cutoff, btype='low', analog=False,
        output='sos', fs=card.sampleRate)

    xaxis = np.arange(card.samples)/card.sampleRate
    ddc_frequencies = {
        'lsb': IF-mod_freq,
        'carr': IF,
        'usb': IF+mod_freq,
    }
    for tone in ['lsb', 'carr', 'usb']:
        settings['digLO_sin_'+tone] = np.sin(
            2*np.pi*ddc_frequencies[tone]*xaxis)
        settings['digLO_cos_'+tone] = np.cos(
            2*np.pi*ddc_frequencies[tone]*xaxis)
    settings['ddc_frequencies_Hz'] = ddc_frequencies

    lsb_power = float(exp_settings['lsb_power_start'])
    carrier_power = float(exp_settings['carrier_power_start'])
    usb_power = float(exp_settings['usb_power_start'])
    power_list = [lsb_power, carrier_power, usb_power]
    enabled_power_list = [
        power if enabled else -300
        for power, enabled in zip(power_list, tone_enable)]

    CAV_Attenuation = exp_globals['CAV_Attenuation']
    if exp_settings.get('sgs_power') is None:
        total_comp_power = total_power(enabled_power_list)+10
        generator_power_before_attenuation = max(total_comp_power, 0)
        source_power = generator_power_before_attenuation+CAV_Attenuation
    else:
        source_power = float(exp_settings['sgs_power'])
        generator_power_before_attenuation = source_power-CAV_Attenuation
    amp_list = get_amp_comps(
        enabled_power_list, generator_power_before_attenuation)
    amp_list = [amp if enabled else 0.0
                for amp, enabled in zip(amp_list, tone_enable)]
    if source_power > 10:
        raise ValueError('SGS power is above the +10 dBm safety limit.')

    measurement_pulse = exp_globals['measurement_pulse']
    start_time = measurement_pulse['meas_pos']
    window_time = measurement_pulse['meas_window']
    awg_sched = scheduler_pdh(
        total_time=start_time+2*window_time, sample_rate=2.4e9)
    awg_sched.add_analog_channel(1, name='Qubit_I')
    awg_sched.add_analog_channel(2, name='Qubit_Q')
    awg_sched.add_analog_channel(3, name='Cavity_I')
    awg_sched.add_analog_channel(4, name='Cavity_Q')
    awg_sched.add_digital_channel(
        1, name='Qubit_enable', polarity='Pos',
        HW_offset_on=0, HW_offset_off=0)
    awg_sched.add_digital_channel(
        2, name='blank1', polarity='Pos',
        HW_offset_on=0, HW_offset_off=0)
    awg_sched.add_digital_channel(
        3, name='Cavity_enable', polarity='Pos',
        HW_offset_on=0, HW_offset_off=0)
    awg_sched.add_digital_channel(
        4, name='blank2', polarity='Pos',
        HW_offset_on=0, HW_offset_off=0)

    cavity_I = awg_sched.analog_channels['Cavity_I']
    cavity_Q = awg_sched.analog_channels['Cavity_Q']
    cavity_marker = awg_sched.digital_channels['Cavity_enable']
    cavity_I.add_pulse(
        'pdh_I', position=start_time, amp_list=amp_list,
        phase_list=phase_list, mod_freq=mod_freq, time=window_time)
    cavity_Q.add_pulse(
        'pdh_Q', position=start_time, amp_list=amp_list,
        phase_list=phase_list, mod_freq=mod_freq, time=window_time)
    cavity_marker.add_window(start_time, start_time+window_time)

    waveform_peak = max(
        np.max(np.abs(cavity_I.wave_array)),
        np.max(np.abs(cavity_Q.wave_array)))
    if waveform_peak > 1:
        raise ValueError(
            'Readout waveform peak is {:.3f}, above 1.'.format(waveform_peak))
    if exp_settings.get('plot_awg_waveforms', True):
        awg_sched.plot_waveforms()

    ch1, ch2, marker = awg_sched.compile_schedule(
        'HDAWG', ['Qubit_I', 'Qubit_Q'], ['Qubit_enable', 'blank1'])
    ch3, ch4, marker2 = awg_sched.compile_schedule(
        'HDAWG', ['Cavity_I', 'Cavity_Q'], ['Cavity_enable', 'blank2'])

    program_file = exp_settings.get(
        'hdawg_program_file', get_default_settings()['hdawg_program_file'])
    with open(program_file, 'r') as progFile:
        rawprog = progFile.read()
    loadprog = rawprog.replace('_samples_', str(awg_sched.samples))
    hdawg.AWGs[0].load_program(loadprog)
    hdawg.AWGs[0].load_waveform('0', ch1, ch2, marker)
    hdawg.AWGs[1].load_waveform('0', ch3, ch4, marker2)
    hdawg.AWGs[0].run_loop()
    hdawg.AWGs[1].run_loop()

    cavitygen.freq = carrier_freq
    cavitygen.phase = 0
    cavitygen.power = source_power
    cavitygen.enable_pulse()
    cavitygen.enable_IQ()
    LO.power = 12
    LO.freq = carrier_freq-IF
    LO.phase = 0
    qubitgen.output = 'Off'
    LO.output = 'On'
    if exp_settings.get('signal_output', True):
        cavitygen.output = 'On'
    else:
        cavitygen.output = 'Off'
    time.sleep(0.2)

    carr_data, usb_data, lsb_data, record_xaxis, capture_data = \
        read_and_process_TripleDDC_thesis_capture(
            card, settings, plot=exp_settings.get('plot_capture', True),
            IQstorage=True)

    processed_tones = {
        'carr': carr_data, 'usb': usb_data, 'lsb': lsb_data}
    final_I = {}
    final_Q = {}
    powerdat = {}
    phasedat = {}
    for tone in ['carr', 'usb', 'lsb']:
        final_I[tone] = np.mean(
            processed_tones[tone]['I_window'], axis=1)
        final_Q[tone] = np.mean(
            processed_tones[tone]['Q_window'], axis=1)
        powerdat[tone+'_g'] = np.sqrt(
            final_I[tone]**2+final_Q[tone]**2)[None, None, :]
        phasedat[tone+'_g'] = np.rad2deg(
            np.arctan2(final_Q[tone], final_I[tone]))[None, None, :]

    IQdat = {}
    for tone in ['carr', 'usb', 'lsb']:
        IQdat['I_'+tone+'_g'] = final_I[tone][None, None, :]
        IQdat['Q_'+tone+'_g'] = final_Q[tone][None, None, :]

    awg_data = {}
    awg_data['sample_rate_Hz'] = 2.4e9
    awg_data['readout_I'] = np.array(ch3, copy=True)
    awg_data['readout_Q'] = np.array(ch4, copy=True)
    awg_data['readout_marker'] = np.array(marker2, copy=True)
    awg_data['qubit_I'] = np.array(ch1, copy=True)
    awg_data['qubit_Q'] = np.array(ch2, copy=True)
    awg_data['qubit_marker'] = np.array(marker, copy=True)
    awg_data['normalized_waveform_peak'] = waveform_peak

    source_data = {}
    source_data['carrier_frequency_Hz'] = carrier_freq
    source_data['LO_frequency_Hz'] = carrier_freq-IF
    source_data['tone_frequencies_Hz'] = {
        'lsb': carrier_freq-mod_freq,
        'carr': carrier_freq,
        'usb': carrier_freq+mod_freq}
    source_data['signed_DDC_frequencies_Hz'] = ddc_frequencies
    source_data['tone_order'] = ['lsb', 'carr', 'usb']
    source_data['requested_tone_powers_dBm'] = power_list
    source_data['tone_enable'] = list(tone_enable)
    source_data['AWG_amplitudes'] = amp_list
    source_data['phases_in_pi'] = list(phase_list)
    source_data['SGS_power_dBm'] = source_power
    source_data['LO_power_dBm'] = 12
    source_data['signal_output'] = exp_settings.get('signal_output', True)
    source_data['room_temperature_path_notes'] = exp_settings.get(
        'room_temperature_path_notes', '')

    capture_data['source_settings'] = source_data
    capture_data['awg_data'] = awg_data
    capture_data['processing_settings'] = {
        'mixer_config': exp_globals['mixer_config'],
        'ddc_config': exp_globals['ddc_config'],
        'measurement_pulse': exp_globals['measurement_pulse'],
        'trigger_rate_Hz': exp_globals['trigger_rate'],
        'HDAWG_config': exp_globals['hdawg_config'],
    }

    full_data = {}
    full_data['xaxis'] = freqs/1e9
    full_data['powerdat'] = powerdat
    full_data['phasedat'] = phasedat
    full_data['source_data'] = source_data

    power_points = 1
    xaxis = record_xaxis
    userfuncs.SaveFull(
        saveDir, filename,
        ['power_points', 'freqs', 'xaxis', 'full_data', 'IQdat',
         'capture_data', 'awg_data'],
        locals(), expsettings=settings, instruments=instruments,
        saveHWsettings=True)

    cavitygen.output = 'Off'
    qubitgen.output = 'Off'
    LO.output = 'Off'
    print('Saved room-temperature three-tone capture:', filename)
    return full_data, capture_data
