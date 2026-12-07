'''Five-tone acquisition with the complete IQ comb shifted away from DC.'''

from pdh_measurements.pulsed_5tones.pulsed_5tones_test import get_default_settings as _get_default_settings
from pdh_measurements.pulsed_5tones.pulsed_5tones_test import pulsed_5tones_test


def get_default_settings():
    settings = _get_default_settings()
    settings['scanname'] = 'BareCavity_5toneOffsetScan_'
    settings['meas_type'] = 'pulsed_5tones_offset'
    settings['iq_offset'] = 5*settings['mod_freq']
    return settings


def pulsed_5tones_offset(instruments, settings):
    '''Run the standard five-tone acquisition with no desired tone at IQ DC.'''
    exp_settings = settings['exp_settings']
    iq_offset = float(exp_settings.get('iq_offset', 0.0))
    if iq_offset == 0:
        raise ValueError('pulsed_5tones_offset requires a non-zero iq_offset.')
    return pulsed_5tones_test(instruments, settings)
