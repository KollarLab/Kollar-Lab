import os
import time

import matplotlib.pyplot as plt
import mplcursors
import numpy as np
import scipy.signal as signal

import userfuncs
from utility.measurement_helpers import configure_card
from pdh_measurements.pulsed_5tones.pulsed_5tones import compute_five_tone_observables
from pdh_measurements.utility.measurement_helpers_pdh import estimate_time
from pdh_measurements.utility.measurement_helpers_pdh import get_amp_comps
from pdh_measurements.utility.measurement_helpers_pdh import read_and_process_6toneDDC
from pdh_measurements.utility.measurement_helpers_pdh import total_power
from pdh_measurements.utility.scheduler_pdh import scheduler_pdh


COMB_TONE_ORDER = ['lsb2', 'lsb1', 'carr', 'usb1', 'usb2']
TONE_ORDER = COMB_TONE_ORDER+['anchor']
TONE_INDEX = {
    'lsb2': -2, 'lsb1': -1, 'carr': 0,
    'usb1': 1, 'usb2': 2, 'anchor': None}


def get_default_settings():
    settings = {}
    settings['scanname'] = 'BareCavity_6toneScan_'
    settings['meas_type'] = 'pulsed_6tones'

    settings['start_freq'] = 6.07e9
    settings['stop_freq'] = 6.11e9
    settings['freq_points'] = 201

    settings['power_points'] = 1
    settings['lsb2_power_start'] = -50
    settings['lsb2_power_stop'] = -50
    settings['lsb1_power_start'] = -45
    settings['lsb1_power_stop'] = -45
    settings['carrier_power_start'] = -45
    settings['carrier_power_stop'] = -45
    settings['usb1_power_start'] = -45
    settings['usb1_power_stop'] = -45
    settings['usb2_power_start'] = -50
    settings['usb2_power_stop'] = -50
    settings['anchor_power_start'] = -50
    settings['anchor_power_stop'] = -50

    # Actual SGS front-panel power. Component voltages are calculated from
    # this value and CAV_Attenuation. Use None for the old automatic choice.
    settings['sgs_power'] = -20

    # Order: [lsb2, lsb1, carrier, usb1, usb2, fixed anchor]. Units are pi.
    settings['phase_list'] = [0, 1, 0, 0, 0, 0]
    settings['mod_freq'] = 1.1e6

    # f_SGS=f0-iq_offset. The five comb offsets stay fixed. The anchor
    # baseband frequency is iq_offset+anchor_freq-f0 and therefore changes.
    settings['iq_offset'] = 20e6
    settings['anchor_freq'] = 6.045e9
    settings['ddc_cutoff'] = 0.4e6
    settings['max_abs_iq_frequency'] = 50e6
    settings['minimum_iq_dc_separation'] = 0.4e6
    settings['require_anchor_outside_comb'] = True
    settings['require_anchor_outside_sgs_sweep'] = True
    settings['waveform_settle_time'] = 0.05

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


def compute_anchor_relative_IQ(I_tones, Q_tones):
    '''Compute z_tone/z_anchor explicitly using dot and cross products.'''
    I_anchor = I_tones['anchor']
    Q_anchor = Q_tones['anchor']
    denominator = I_anchor**2+Q_anchor**2
    valid = denominator > np.finfo(float).eps

    output = {}
    for tone in COMB_TONE_ORDER:
        relative_I = np.full(denominator.shape, np.nan, dtype=float)
        relative_Q = np.full(denominator.shape, np.nan, dtype=float)

        # Re(z_tone/z_anchor): dot product divided by anchor power.
        relative_I[valid] = (
            I_tones[tone][valid]*I_anchor[valid]
            + Q_tones[tone][valid]*Q_anchor[valid])/denominator[valid]

        # Im(z_tone/z_anchor): signed cross product divided by anchor power.
        relative_Q[valid] = (
            Q_tones[tone][valid]*I_anchor[valid]
            - I_tones[tone][valid]*Q_anchor[valid])/denominator[valid]

        relative_complex = relative_I+1j*relative_Q
        relative_phase = np.angle(relative_complex)
        unwrap_axis = 1 if relative_phase.shape[1] > 1 else 2
        output[tone] = {}
        output[tone]['I'] = relative_I
        output[tone]['Q'] = relative_Q
        output[tone]['magnitude'] = np.abs(relative_complex)
        output[tone]['phase_degree'] = np.rad2deg(relative_phase)
        output[tone]['phase_unwrapped_degree'] = np.rad2deg(
            np.unwrap(relative_phase, axis=unwrap_axis))
    return output


def pulsed_6tones(instruments, settings):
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

    start_freq = float(exp_settings['start_freq'])
    stop_freq = float(exp_settings['stop_freq'])
    freq_points = int(exp_settings['freq_points'])
    freqs = np.round(np.linspace(start_freq, stop_freq, freq_points), -3)
    mod_freq = float(exp_settings['mod_freq'])
    iq_offset = float(exp_settings['iq_offset'])
    anchor_freq = float(exp_settings['anchor_freq'])
    ddc_cutoff = np.abs(float(exp_settings['ddc_cutoff']))

    phase_list = exp_settings['phase_list']
    if len(phase_list) != 6:
        raise ValueError(
            'phase_list must be [lsb2, lsb1, carrier, usb1, usb2, anchor].')
    if mod_freq <= 0:
        raise ValueError('mod_freq must be positive.')
    if ddc_cutoff <= 0 or ddc_cutoff >= mod_freq/2:
        raise ValueError(
            'ddc_cutoff must be positive and below mod_freq/2.')

    comb_indices = np.array([-2, -1, 0, 1, 2], dtype=float)
    comb_baseband_frequencies = iq_offset+comb_indices*mod_freq
    anchor_baseband_frequencies = iq_offset+anchor_freq-freqs
    sgs_source_frequencies = freqs-iq_offset

    physical_frequencies = {
        tone: freqs+TONE_INDEX[tone]*mod_freq
        for tone in COMB_TONE_ORDER}
    physical_frequencies['anchor'] = np.full(len(freqs), anchor_freq)

    IF = float(exp_globals['IF'])
    ddc_frequencies = {
        tone: IF+TONE_INDEX[tone]*mod_freq for tone in COMB_TONE_ORDER}
    anchor_ddc_frequencies = IF+anchor_freq-freqs
    ddc_frequencies['anchor'] = anchor_ddc_frequencies

    # The anchor is deliberately outside the union of all swept comb tones.
    comb_minimum = np.min(physical_frequencies['lsb2'])
    comb_maximum = np.max(physical_frequencies['usb2'])
    if exp_settings.get('require_anchor_outside_comb', True):
        if comb_minimum <= anchor_freq <= comb_maximum:
            raise ValueError(
                'anchor_freq must be outside the full swept five-tone comb. '
                'This prevents the fixed anchor from crossing a comb tone.')

    # Every pair of physical tones must have non-overlapping DDC passbands.
    physical_matrix = np.vstack(
        [physical_frequencies[tone] for tone in TONE_ORDER])
    minimum_tone_separation = np.min(
        np.diff(np.sort(physical_matrix, axis=0), axis=0))
    if minimum_tone_separation <= 2*ddc_cutoff:
        raise ValueError(
            'The minimum physical tone separation ({:.3f} MHz) must exceed '
            '2*ddc_cutoff ({:.3f} MHz).'.format(
                minimum_tone_separation/1e6, 2*ddc_cutoff/1e6))

    all_baseband_frequencies = np.concatenate(
        (comb_baseband_frequencies, anchor_baseband_frequencies))
    max_abs_iq_frequency = np.abs(float(
        exp_settings.get('max_abs_iq_frequency', 50e6)))
    if np.any(np.abs(all_baseband_frequencies) >= 2.4e9/2):
        raise ValueError('At least one IQ frequency is outside HDAWG Nyquist.')
    if np.any(np.abs(all_baseband_frequencies) > max_abs_iq_frequency):
        raise ValueError(
            'At least one IQ frequency exceeds max_abs_iq_frequency.')
    minimum_iq_dc_separation = np.abs(float(
        exp_settings.get('minimum_iq_dc_separation', ddc_cutoff)))
    if exp_settings.get('require_anchor_outside_sgs_sweep', True):
        source_minimum = np.min(sgs_source_frequencies)
        source_maximum = np.max(sgs_source_frequencies)
        if (source_minimum-minimum_iq_dc_separation
                <= anchor_freq
                <= source_maximum+minimum_iq_dc_separation):
            raise ValueError(
                'anchor_freq must remain outside the full SGS source sweep '
                'by more than minimum_iq_dc_separation. Otherwise it can '
                'cross the SGS carrier-leakage line between sweep points.')
    if np.any(np.abs(all_baseband_frequencies) <= minimum_iq_dc_separation):
        raise ValueError(
            'A desired IQ tone comes too close to IQ DC/SGS leakage. Change '
            'iq_offset, anchor_freq, or minimum_iq_dc_separation.')
    if np.any(sgs_source_frequencies <= 0):
        raise ValueError('iq_offset gives a non-positive SGS frequency.')

    configure_card(card, settings)
    for tone in COMB_TONE_ORDER:
        if np.abs(ddc_frequencies[tone]) >= card.sampleRate/2:
            raise ValueError(
                '{} DDC frequency is outside digitizer Nyquist.'.format(tone))
    if np.any(np.abs(anchor_ddc_frequencies) >= card.sampleRate/2):
        raise ValueError('At least one anchor DDC frequency is outside digitizer Nyquist.')

    filter_N = exp_globals['ddc_config']['order']
    filter_rs = exp_globals['ddc_config']['stop_atten']
    settings['LPF'] = signal.cheby2(
        filter_N, filter_rs, ddc_cutoff, btype='low', analog=False,
        output='sos', fs=card.sampleRate)

    card_xaxis = np.arange(card.samples)/card.sampleRate
    for tone in COMB_TONE_ORDER:
        settings['digLO_sin_'+tone] = np.sin(
            2*np.pi*ddc_frequencies[tone]*card_xaxis)
        settings['digLO_cos_'+tone] = np.cos(
            2*np.pi*ddc_frequencies[tone]*card_xaxis)

    cavitygen.freq = sgs_source_frequencies[0]
    cavitygen.phase = 0
    cavitygen.enable_pulse()
    cavitygen.enable_IQ()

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

    power_points = int(exp_settings['power_points'])
    power_axes = {}
    power_setting_name = {
        'lsb2': 'lsb2', 'lsb1': 'lsb1', 'carr': 'carrier',
        'usb1': 'usb1', 'usb2': 'usb2', 'anchor': 'anchor'}
    for tone in TONE_ORDER:
        setting_name = power_setting_name[tone]
        power_axes[tone] = np.round(np.linspace(
            exp_settings[setting_name+'_power_start'],
            exp_settings[setting_name+'_power_stop'], power_points), 2)

    program_file = exp_settings.get(
        'hdawg_program_file', get_default_settings()['hdawg_program_file'])
    with open(program_file, 'r') as progFile:
        rawprog = progFile.read()

    measurement_pulse = exp_globals['measurement_pulse']
    qubit_pulse = exp_globals['qubit_pulse']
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

    print('Six-tone order:', TONE_ORDER)
    print('Fixed anchor RF frequency (GHz):', anchor_freq/1e9)
    print('Comb IQ frequencies (MHz):', list(comb_baseband_frequencies/1e6))
    print('Anchor IQ range (MHz):',
          [np.min(anchor_baseband_frequencies)/1e6,
           np.max(anchor_baseband_frequencies)/1e6])
    print('Anchor DDC range (MHz):',
          [np.min(anchor_ddc_frequencies)/1e6,
           np.max(anchor_ddc_frequencies)/1e6])
    print('Minimum physical tone separation (MHz):',
          minimum_tone_separation/1e6)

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
    first_waveform = True

    for pind in range(power_points):
        power_list = [power_axes[tone][pind] for tone in TONE_ORDER]
        CAV_Attenuation = exp_globals['CAV_Attenuation']
        if exp_settings.get('sgs_power') is None:
            total_comp_power = total_power(power_list)+10
            gen_power = total_comp_power if total_comp_power > 0 else 0
            source_power = gen_power+CAV_Attenuation
        else:
            source_power = float(exp_settings['sgs_power'])
            gen_power = source_power-CAV_Attenuation
        amp_list = get_amp_comps(power_list, gen_power)
        if source_power > 10:
            raise ValueError(
                'SGS power of {} dBm is too high.'.format(source_power))
        cavitygen.power = source_power

        print('Current powers [lsb2, lsb1, carrier, usb1, usb2, anchor]:',
              power_list, '| SGS:', source_power)

        for find, freq in enumerate(freqs):
            first_start = time.time()
            anchor_iq_frequency = anchor_baseband_frequencies[find]
            anchor_ddc_frequency = anchor_ddc_frequencies[find]

            # The five comb IQ frequencies stay fixed. Rebuild only because
            # the fixed physical anchor has a new IQ frequency at each f0.
            awg_sched.reset()
            cavity_I = awg_sched.analog_channels['Cavity_I']
            cavity_Q = awg_sched.analog_channels['Cavity_Q']
            cavity_marker = awg_sched.digital_channels['Cavity_enable']
            cavity_I.add_pulse(
                'six_tone_I', position=start_time, amp_list=amp_list,
                phase_list=phase_list, mod_freq=mod_freq,
                carrier_iq_offset=iq_offset,
                anchor_iq_frequency=anchor_iq_frequency,
                time=window_time)
            cavity_Q.add_pulse(
                'six_tone_Q', position=start_time, amp_list=amp_list,
                phase_list=phase_list, mod_freq=mod_freq,
                carrier_iq_offset=iq_offset,
                anchor_iq_frequency=anchor_iq_frequency,
                time=window_time)
            cavity_marker.add_window(start_time, start_time+window_time)

            waveform_peak = max(
                np.max(np.abs(cavity_I.wave_array)),
                np.max(np.abs(cavity_Q.wave_array)))
            if waveform_peak > 1:
                raise ValueError(
                    'Six-tone AWG waveform peak is {:.3f}, above the '
                    'normalized limit of 1. Increase SGS power or reduce '
                    'component powers.'.format(waveform_peak))

            qubit_I = awg_sched.analog_channels['Qubit_I']
            qubit_marker = awg_sched.digital_channels['Qubit_enable']
            delay = qubit_pulse['delay']
            sigma = qubit_pulse['sigma']
            num_sigma = qubit_pulse['num_sigma']
            qubit_position = (start_time-delay-num_sigma*sigma
                              - qubit_pulse['hold_time'])
            qubit_I.add_pulse(
                'gaussian_square', position=qubit_position,
                amplitude=qubit_pulse['piAmp'],
                length=qubit_pulse['hold_time'], ramp_sigma=sigma,
                num_sigma=num_sigma)
            qubit_marker.add_window(
                qubit_position-160e-9,
                qubit_position+2*160e-9+qubit_pulse['hold_time'])

            if exp_settings.get('plot_awg_waveforms', True) and first_waveform:
                awg_sched.plot_waveforms()
                first_waveform = False

            ch1, ch2, marker = awg_sched.compile_schedule(
                'HDAWG', ['Qubit_I', 'Qubit_Q'],
                ['Qubit_enable', 'blank1'])
            ch3, ch4, marker2 = awg_sched.compile_schedule(
                'HDAWG', ['Cavity_I', 'Cavity_Q'],
                ['Cavity_enable', 'blank2'])
            loadprog = rawprog.replace('_samples_', str(awg_sched.samples))
            hdawg.AWGs[0].load_program(loadprog)
            hdawg.AWGs[0].load_waveform('0', ch1, ch2, marker)
            hdawg.AWGs[1].load_waveform('0', ch3, ch4, marker2)
            hdawg.AWGs[0].run_loop()
            hdawg.AWGs[1].run_loop()
            time.sleep(exp_settings.get('waveform_settle_time', 0.05))

            # RF consistency at this point:
            # f_SGS+b_n=f0+n*fm and f_SGS+b_anchor=anchor_freq.
            cavitygen.freq = sgs_source_frequencies[find]
            cavitygen.phase = 0
            cavitygen.output = 'On'
            LO.freq = freq-IF
            LO.phase = 0
            LO.output = 'On'

            settings['digLO_sin_anchor'] = np.sin(
                2*np.pi*anchor_ddc_frequency*card_xaxis)
            settings['digLO_cos_anchor'] = np.cos(
                2*np.pi*anchor_ddc_frequency*card_xaxis)

            qubitgen.output = 'Off'
            ground_values = read_and_process_6toneDDC(
                card, settings, plot=first_acquisition, IQstorage=True)
            ground_data = dict(zip(TONE_ORDER, ground_values[:6]))

            if exp_settings['subtract_background']:
                cavitygen.output = 'Off'
                time.sleep(0.05)
                background_values = read_and_process_6toneDDC(
                    card, settings, plot=False, IQstorage=True)
                background_data = dict(zip(TONE_ORDER, background_values[:6]))
                cavitygen.output = 'On'
                time.sleep(0.05)
            else:
                background_data = {tone: None for tone in TONE_ORDER}

            qubitgen.output = 'On'
            qubitgen.phase = 0
            time.sleep(0.1)
            excited_values = read_and_process_6toneDDC(
                card, settings, plot=False, IQstorage=True)
            excited_data = dict(zip(TONE_ORDER, excited_values[:6]))

            for tone in TONE_ORDER:
                if exp_settings['subtract_background']:
                    I_background = np.mean(
                        background_data[tone]['I_window'], axis=1)
                    Q_background = np.mean(
                        background_data[tone]['Q_window'], axis=1)
                else:
                    I_background = 0
                    Q_background = 0

                I_final_g = np.mean(
                    ground_data[tone]['I_window'], axis=1)-I_background
                Q_final_g = np.mean(
                    ground_data[tone]['Q_window'], axis=1)-Q_background
                I_final_e = np.mean(
                    excited_data[tone]['I_window'], axis=1)-I_background
                Q_final_e = np.mean(
                    excited_data[tone]['Q_window'], axis=1)-Q_background

                I_g[tone][pind, find, :] = I_final_g
                Q_g[tone][pind, find, :] = Q_final_g
                I_e[tone][pind, find, :] = I_final_e
                Q_e[tone][pind, find, :] = Q_final_e
                magnitude_g[tone][pind, find, :] = np.sqrt(
                    I_final_g**2+Q_final_g**2)
                phase_g[tone][pind, find, :] = np.rad2deg(
                    np.arctan2(Q_final_g, I_final_g))
                magnitude_e[tone][pind, find, :] = np.sqrt(
                    I_final_e**2+Q_final_e**2)
                phase_e[tone][pind, find, :] = np.rad2deg(
                    np.arctan2(Q_final_e, I_final_e))

            if first_acquisition:
                estimate_time(
                    first_start, time.time(), power_points*len(freqs))
                first_acquisition = False

    observables_g = compute_five_tone_observables(
        I_g['lsb2'], Q_g['lsb2'], I_g['lsb1'], Q_g['lsb1'],
        I_g['carr'], Q_g['carr'], I_g['usb1'], Q_g['usb1'],
        I_g['usb2'], Q_g['usb2'])
    observables_e = compute_five_tone_observables(
        I_e['lsb2'], Q_e['lsb2'], I_e['lsb1'], Q_e['lsb1'],
        I_e['carr'], Q_e['carr'], I_e['usb1'], Q_e['usb1'],
        I_e['usb2'], Q_e['usb2'])

    anchor_relative_g = compute_anchor_relative_IQ(I_g, Q_g)
    anchor_relative_e = compute_anchor_relative_IQ(I_e, Q_e)
    observables_anchor_relative_g = compute_five_tone_observables(
        anchor_relative_g['lsb2']['I'], anchor_relative_g['lsb2']['Q'],
        anchor_relative_g['lsb1']['I'], anchor_relative_g['lsb1']['Q'],
        anchor_relative_g['carr']['I'], anchor_relative_g['carr']['Q'],
        anchor_relative_g['usb1']['I'], anchor_relative_g['usb1']['Q'],
        anchor_relative_g['usb2']['I'], anchor_relative_g['usb2']['Q'])
    observables_anchor_relative_e = compute_five_tone_observables(
        anchor_relative_e['lsb2']['I'], anchor_relative_e['lsb2']['Q'],
        anchor_relative_e['lsb1']['I'], anchor_relative_e['lsb1']['Q'],
        anchor_relative_e['carr']['I'], anchor_relative_e['carr']['Q'],
        anchor_relative_e['usb1']['I'], anchor_relative_e['usb1']['Q'],
        anchor_relative_e['usb2']['I'], anchor_relative_e['usb2']['Q'])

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
    full_data['comb_tone_order'] = COMB_TONE_ORDER
    full_data['tone_index'] = TONE_INDEX
    full_data['mod_freq_Hz'] = mod_freq
    full_data['iq_offset_Hz'] = iq_offset
    full_data['anchor_frequency_Hz'] = anchor_freq
    full_data['physical_frequencies_Hz'] = physical_frequencies
    full_data['baseband_frequencies_Hz'] = {
        tone: comb_baseband_frequencies[index]
        for index, tone in enumerate(COMB_TONE_ORDER)}
    full_data['baseband_frequencies_Hz']['anchor'] = \
        anchor_baseband_frequencies
    full_data['sgs_source_frequencies_Hz'] = sgs_source_frequencies
    full_data['signed_ddc_frequencies_Hz'] = ddc_frequencies
    full_data['minimum_tone_separation_Hz'] = minimum_tone_separation
    full_data['powerdat'] = powerdat
    full_data['phasedat'] = phasedat
    full_data['observables_g'] = observables_g
    full_data['observables_e'] = observables_e
    full_data['anchor_relative_g'] = anchor_relative_g
    full_data['anchor_relative_e'] = anchor_relative_e
    full_data['observables_anchor_relative_g'] = \
        observables_anchor_relative_g
    full_data['observables_anchor_relative_e'] = \
        observables_anchor_relative_e

    if freq_points > 1:
        plot_slice = (power_points-1, slice(None), 0)
        observable_x = freqs/1e9
        observable_xlabel = 'Carrier frequency f0 (GHz)'
        observable_slice = plot_slice
        phase_slice = (slice(None), power_points-1, slice(None), 0)

        fig_components = plt.figure(1260, figsize=(12, 8))
        plt.clf()
        ax_amp = fig_components.add_subplot(2, 1, 1)
        ax_phase = fig_components.add_subplot(2, 1, 2)
        for tone in TONE_ORDER:
            ax_amp.plot(freqs/1e9, magnitude_g[tone][plot_slice], label=tone)
            ax_phase.plot(freqs/1e9, phase_g[tone][plot_slice], label=tone)
        ax_amp.set_ylabel('Amplitude')
        ax_phase.set_ylabel('Wrapped phase (deg)')
        ax_phase.set_xlabel('Carrier frequency f0 (GHz)')
        ax_amp.grid()
        ax_phase.grid()
        ax_amp.legend(ncol=3)
        ax_phase.legend(ncol=3)
        fig_components.suptitle(filename+'\nSix extracted components')
        fig_components.tight_layout()
        fig_components.savefig(os.path.join(
            saveDir, filename+'_6tone_components_ground.png'), dpi=150)
        plt.show()

        fig_relative = plt.figure(1261, figsize=(12, 8))
        plt.clf()
        ax = fig_relative.add_subplot(2, 1, 1)
        for tone in TONE_ORDER:
            ax.plot(freqs/1e9, phase_g[tone][plot_slice], label=tone)
        ax.set_ylabel('Measured wrapped phase (deg)')
        ax.grid()
        ax.legend(ncol=3)

        ax = fig_relative.add_subplot(2, 1, 2)
        for tone in COMB_TONE_ORDER:
            ax.plot(
                physical_frequencies[tone]/1e9,
                anchor_relative_g[tone]['phase_unwrapped_degree'][plot_slice],
                label=tone+' / anchor')
        ax.set_xlabel('Physical comb-tone frequency (GHz)')
        ax.set_ylabel('Anchor-relative phase (deg)')
        ax.grid()
        ax.legend(ncol=3)
        fig_relative.suptitle(filename+'\nFixed-anchor relative phases')
        fig_relative.tight_layout()
        fig_relative.savefig(os.path.join(
            saveDir, filename+'_anchor_relative_phase.png'), dpi=150)
        plt.show()
    else:
        observable_x = np.arange(segments)
        observable_xlabel = 'Segment number'
        observable_slice = (power_points-1, 0, slice(None))
        phase_slice = (slice(None), power_points-1, 0, slice(None))

        fig_iq = plt.figure(1262, figsize=(13, 8))
        plt.clf()
        for index, tone in enumerate(TONE_ORDER):
            ax = fig_iq.add_subplot(2, 3, index+1)
            ax.scatter(I_g[tone][observable_slice],
                       Q_g[tone][observable_slice], s=4, label=tone+' G')
            ax.scatter(I_e[tone][observable_slice],
                       Q_e[tone][observable_slice], s=4, label=tone+' E')
            ax.axhline(0, color='black')
            ax.axvline(0, color='black')
            ax.set_xlabel('I')
            ax.set_ylabel('Q')
            ax.set_aspect('equal', adjustable='datalim')
            ax.grid()
            ax.legend()
        fig_iq.suptitle(filename+' six extracted IQ components')
        fig_iq.tight_layout()
        mplcursors.cursor(fig_iq, multiple=True)
        fig_iq.savefig(os.path.join(
            saveDir, filename+'_6tone_IQ_components.png'), dpi=150)
        plt.show()

    fig_obs = plt.figure(1263, figsize=(14, 11))
    plt.clf()
    observable_specs = [
        ('epsilon_Q', r'$\epsilon_Q$', True),
        ('sigma1_degree', r'$\Sigma_1$ (arctan)', False),
        ('S1_Q', r'$S_{1,Q}$', True),
        ('epsilon_I', r'$\epsilon_I$', False),
        ('S1_I', r'$S_{1,I}$', False),
        (None, 'phase differences', False),
        ('Gamma_Q', r'$\Gamma_Q$', True),
        ('gamma_degree', r'$\gamma$ (arctan)', False),
        ('Gamma_I', r'$\Gamma_I$', False)]
    for index, (key, label, zero_line) in enumerate(observable_specs):
        ax = fig_obs.add_subplot(3, 3, index+1)
        if key is None:
            phase_labels = [
                r'$\phi_{-2}-\phi_0$', r'$\phi_{-1}-\phi_0$',
                r'$\phi_{+1}-\phi_0$', r'$\phi_{+2}-\phi_0$']
            for phase_index, phase_label in enumerate(phase_labels):
                ax.plot(
                    observable_x,
                    observables_g['phase_differences_pi'][phase_slice][phase_index],
                    label=phase_label)
            ax.set_ylabel('Phase difference / pi')
            ax.legend(fontsize=8)
        else:
            ax.plot(
                observable_x, observables_g[key][observable_slice],
                label=label)
            ax.legend()
        if zero_line:
            ax.axhline(0, color='black', linestyle='--')
        ax.set_xlabel(observable_xlabel)
        ax.grid()
    fig_obs.suptitle(
        filename+'\nThree-tone and five-tone observables from the comb')
    fig_obs.tight_layout()
    mplcursors.cursor(fig_obs, multiple=True)
    fig_obs.savefig(os.path.join(
        saveDir, filename+'_all_observables.png'), dpi=150)
    plt.show()

    xaxis = freqs/1e9
    userfuncs.SaveFull(
        saveDir, filename,
        ['power_points', 'freqs', 'xaxis', 'full_data', 'IQdat'],
        locals(), expsettings=settings, instruments=instruments,
        saveHWsettings=True)

    print('elapsed time = '+str(time.time()-tstart_all))
    cavitygen.output = 'Off'
    qubitgen.output = 'Off'
    LO.output = 'Off'
    return full_data
