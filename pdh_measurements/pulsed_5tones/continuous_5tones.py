import time

import numpy as np

from pdh_measurements.utility.measurement_helpers_pdh import get_amp_comps
from pdh_measurements.utility.measurement_helpers_pdh import total_power


TONE_ORDER = ['lsb2', 'lsb1', 'carr', 'usb1', 'usb2']
TONE_INDEX = {'lsb2': -2, 'lsb1': -1, 'carr': 0, 'usb1': 1, 'usb2': 2}


# Unlike the pulsed placeholder program, this program has no waitDigTrigger().
# Once enabled, it repeats waveform slot 0 without waiting for a trigger.
CONTINUOUS_AWG_PROGRAM = r'''
const samples = _samples_;
wave ch1 = zeros(samples);
wave ch2 = zeros(samples);
wave ch3 = zeros(samples);
wave ch4 = zeros(samples);

// Force the compiler to allocate waveform memory for both channel pairs.
// The marker data are replaced by zeros when the Python waveform is uploaded.
wave m = marker(samples/2, 3);
ch1 = ch1 + m;
ch3 = ch3 + m;

while (true) {
    playWave(ch1, ch2, ch3, ch4);
    waitWave();
}
'''


def get_default_settings():
    settings = {}
    settings['center_freq'] = 6.7697e9
    settings['mod_freq'] = 1.1e6

    # Desired component powers in dBm at the reference plane after the value
    # in line_attenuation. Set any one of these to None to turn that tone off.
    settings['lsb2_power'] = -45
    settings['lsb1_power'] = -40
    settings['carrier_power'] = -35
    settings['usb1_power'] = -40
    settings['usb2_power'] = -45

    # Fixed order: [lsb2, lsb1, carrier, usb1, usb2]. Phases are in units of pi.
    settings['phase_list'] = [0, 1, 0, 0, 0]

    # A direct cable from the SGS to the signal analyzer normally has no
    # attenuation correction. Set this to the known cable/attenuator loss if
    # the requested component powers refer to a later reference plane.
    settings['line_attenuation'] = 0

    # Ten microseconds gives an integer number of cycles for both 1.1 MHz and
    # 20 MHz and produces 24000 samples, a multiple of 16 at 2.4 GSa/s.
    settings['waveform_time'] = 10e-6
    settings['awg_sample_rate'] = 2.4e9
    settings['max_source_power'] = 10
    settings['enable_output'] = True
    return settings


def build_continuous_5tone_waveform(amp_list, phase_list, mod_freq,
                                    waveform_time=10e-6,
                                    sample_rate=2.4e9):
    '''Build a seamless five-tone I/Q waveform for repeated AWG playback.'''
    if len(amp_list) != 5 or len(phase_list) != 5:
        raise ValueError(
            'amp_list and phase_list must use the order '
            '[lsb2, lsb1, carrier, usb1, usb2].'
        )
    if mod_freq <= 0:
        raise ValueError('mod_freq must be positive.')
    if waveform_time <= 0 or sample_rate <= 0:
        raise ValueError('waveform_time and sample_rate must be positive.')

    samples = int(np.round(waveform_time*sample_rate))
    if samples < 32 or samples % 16 != 0:
        raise ValueError(
            'The continuous HDAWG waveform must contain at least 32 samples '
            'and its sample count must be a multiple of 16. Current count: {}.'
            .format(samples)
        )

    cycles = mod_freq*samples/sample_rate
    if not np.isclose(cycles, np.round(cycles), atol=1e-9, rtol=0):
        raise ValueError(
            'waveform_time must contain an integer number of modulation '
            'cycles for seamless playback. Current value gives {:.12g} cycles.'
            .format(cycles)
        )

    amplitudes = np.asarray(amp_list, dtype=float)
    phases = np.asarray(phase_list, dtype=float)*np.pi
    time_axis = np.arange(samples, dtype=float)/sample_rate
    theta = 2*np.pi*mod_freq*time_axis

    lsb2_amp, lsb1_amp, carrier_amp, usb1_amp, usb2_amp = amplitudes
    lsb2_phase, lsb1_phase, carrier_phase, usb1_phase, usb2_phase = phases

    # I+iQ = sum_n A_n exp[i(n*w_m*t+phi_n)], n=(-2,-1,0,+1,+2).
    cavity_I = (
        lsb2_amp*np.cos(2*theta-lsb2_phase)
        + lsb1_amp*np.cos(theta-lsb1_phase)
        + carrier_amp*np.cos(carrier_phase)
        + usb1_amp*np.cos(theta+usb1_phase)
        + usb2_amp*np.cos(2*theta+usb2_phase)
    )
    cavity_Q = (
        -lsb2_amp*np.sin(2*theta-lsb2_phase)
        - lsb1_amp*np.sin(theta-lsb1_phase)
        + carrier_amp*np.sin(carrier_phase)
        + usb1_amp*np.sin(theta+usb1_phase)
        + usb2_amp*np.sin(2*theta+usb2_phase)
    )

    return cavity_I, cavity_Q, time_axis, int(np.round(cycles))


def continuous_5tones(instruments, settings):
    '''Upload and continuously play the five-tone waveform through the SGS.'''
    cavitygen = instruments['cavitygen']
    hdawg = instruments['AWG']
    exp_settings = settings['exp_settings']

    center_freq = float(exp_settings['center_freq'])
    mod_freq = float(exp_settings['mod_freq'])
    phase_list = exp_settings['phase_list']
    if len(phase_list) != 5:
        raise ValueError(
            'phase_list must be [lsb2, lsb1, carrier, usb1, usb2].'
        )

    entered_powers = [
        exp_settings['lsb2_power'],
        exp_settings['lsb1_power'],
        exp_settings['carrier_power'],
        exp_settings['usb1_power'],
        exp_settings['usb2_power'],
    ]
    enabled = np.array([power is not None for power in entered_powers])
    if not np.any(enabled):
        raise ValueError('At least one of the five tones must be enabled.')

    # -inf dBm maps exactly to zero amplitude in the existing power helpers.
    power_list = [
        float(power) if power is not None else -np.inf
        for power in entered_powers
    ]
    active_power_list = [power for power in power_list if np.isfinite(power)]

    # Preserve the power convention used by pulsed_5tones.py. gen_power is the
    # SGS power before the optional line-attenuation correction.
    total_comp_power = total_power(active_power_list) + 10
    if total_comp_power > 0:
        gen_power = total_comp_power
    else:
        gen_power = 0
    amp_list = get_amp_comps(power_list, gen_power)

    line_attenuation = float(exp_settings.get('line_attenuation', 0))
    source_power = gen_power + line_attenuation
    max_source_power = float(exp_settings.get('max_source_power', 10))
    if source_power > max_source_power:
        raise ValueError(
            'Required SGS power is {:.2f} dBm, above the {:.2f} dBm limit.'
            .format(source_power, max_source_power)
        )

    sample_rate = float(exp_settings.get('awg_sample_rate', 2.4e9))
    waveform_time = float(exp_settings.get('waveform_time', 10e-6))
    cavity_I, cavity_Q, time_axis, cycles = build_continuous_5tone_waveform(
        amp_list, phase_list, mod_freq, waveform_time, sample_rate
    )

    waveform_peak = max(
        float(np.max(np.abs(cavity_I))),
        float(np.max(np.abs(cavity_Q))),
    )
    if waveform_peak > 1:
        raise ValueError(
            'Five-tone AWG waveform peak is {:.3f}, above the normalized '
            'limit of 1. Increase SGS power or reduce component powers.'
            .format(waveform_peak)
        )

    # Put the RF source in a safe state before changing the AWG program.
    cavitygen.output = 'Off'
    cavitygen.disable_pulse()
    cavitygen.enable_IQ()
    cavitygen.freq = center_freq
    cavitygen.phase = 0
    cavitygen.power = source_power

    hdawg.AWGs[0].stop()
    hdawg.AWGs[1].stop()

    awg_program = CONTINUOUS_AWG_PROGRAM.replace(
        '_samples_', str(len(time_axis))
    )
    hdawg.AWGs[0].load_program(awg_program)

    blank = np.zeros_like(cavity_I)
    markers = np.zeros(len(time_axis), dtype=int)
    hdawg.AWGs[0].load_waveform('0', blank, blank, markers)
    hdawg.AWGs[1].load_waveform('0', cavity_I, cavity_Q, markers)
    hdawg.AWGs[0].run_loop()
    hdawg.AWGs[1].run_loop()
    time.sleep(0.2)

    if exp_settings.get('enable_output', True):
        cavitygen.output = 'On'

    tone_frequencies = [
        center_freq + TONE_INDEX[tone]*mod_freq for tone in TONE_ORDER
    ]

    print('Continuous five-tone output is running.')
    print('Tone order: [lsb2, lsb1, carrier, usb1, usb2]')
    print('Tone frequencies (GHz):', np.asarray(tone_frequencies)/1e9)
    print('Requested powers (dBm):', [
        power if power is not None else 'OFF' for power in entered_powers
    ])
    print('AWG amplitudes:', amp_list)
    print('SGS power (dBm):', source_power)
    print('Waveform samples / modulation cycles:', len(time_axis), '/', cycles)
    print('AWG waveform peak:', np.round(waveform_peak, 4))

    output = {}
    output['tone_order'] = TONE_ORDER.copy()
    output['tone_frequencies_Hz'] = np.asarray(tone_frequencies)
    output['tone_powers_dBm'] = entered_powers.copy()
    output['awg_amplitudes'] = np.asarray(amp_list)
    output['source_power_dBm'] = source_power
    output['waveform_peak'] = waveform_peak
    output['waveform_cycles'] = cycles
    output['time_axis'] = time_axis
    output['cavity_I'] = cavity_I
    output['cavity_Q'] = cavity_Q
    return output


def stop_continuous_5tones(instruments):
    '''Turn off the SGS output and stop both HDAWG cores.'''
    cavitygen = instruments['cavitygen']
    hdawg = instruments['AWG']

    cavitygen.output = 'Off'
    hdawg.AWGs[0].stop()
    hdawg.AWGs[1].stop()
    print('Continuous five-tone output is off and the HDAWG is stopped.')
