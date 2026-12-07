# -*- coding: utf-8 -*-
"""
Created on Wed Feb  1 10:16:54 2023

@author: kollarlab
"""

from qick.asm_v2 import AveragerProgramV2, QickSweep1D

import numpy as np
import os
import matplotlib.pyplot as plt
import userfuncs
import time

from utility.userfits import fit_T1
from utility.plotting_tools import general_colormap_subplot
from utility.measurement_helpers import estimate_time
import scipy.signal as signal

try:
    from scipy.optimize import curve_fit
except Exception:
    curve_fit = None


def lorentzian_peak(x, A, f0, gamma_fwhm, offset):
    return offset + A * (0.5 * gamma_fwhm) ** 2 / ((x - f0) ** 2 + (0.5 * gamma_fwhm) ** 2)

def lorentzian_dip(x, A, f0, gamma_fwhm, offset):
    return offset - A * (0.5 * gamma_fwhm) ** 2 / ((x - f0) ** 2 + (0.5 * gamma_fwhm) ** 2)


class T1_sequence(AveragerProgramV2):
    def _initialize(self,cfg): 
        ro_ch  = cfg['ro_channel']
        gen_ch = cfg["cav_channel"]
        qub_ch = cfg["qub_channel"]

        # set the nyquist zone
        # Implement an if statement here to catch? 
        self.declare_gen(ch=cfg["cav_channel"], nqz=cfg["nqz_c"], mixer_freq=cfg['cav_mixer_freq'],ro_ch=ro_ch)
        self.declare_gen(ch=cfg["qub_channel"], nqz=cfg["nqz_q"], mixer_freq=cfg['qub_mixer_freq'])
        
        self.declare_readout(ch=ro_ch, length=cfg['readout_length'])
        
        
        self.add_readoutconfig(ch=ro_ch, name="myro",
                           freq=cfg['cav_freq'],
                           gen_ch=gen_ch,
                           outsel='product')
        self.add_pulse(ch=gen_ch, name="cav_pulse", ro_ch=ro_ch,
               style="const",
               freq=cfg['cav_freq'],
               length= cfg["meas_window"],
               phase=cfg['cav_phase'],
               gain=cfg['cav_gain'],
              )
        
        
        sigma = cfg["qub_sigma"] 
        num_sigma = cfg["num_sigma"]
        
        self.add_gauss(ch=qub_ch, name='ramp', sigma=sigma,length=sigma*num_sigma)
        
        self.add_pulse(ch=qub_ch, name="qub_pulse", ro_ch=ro_ch,
               style="flat_top",
               envelope="ramp",
               freq=cfg['qub_freq'],
               length= cfg['hold_length'],
               phase=cfg['qub_phase'],
               gain=cfg['qub_gain'],
              )
        
        self.add_pulse(
                ch=qub_ch, name="qub_phrst", ro_ch=ro_ch,
                style="const",
                freq=cfg["qub_freq"],      # doesn't really matter if gain=0
                phase=0,
                gain=0,                   # no output
                length=0.015,              # small but nonzero (us); pick safely > 0
                phrst=1                   # <-- resets phase accumulator
            )
        
        self.send_readoutconfig(ch=ro_ch, name="myro", t=0)
        
        
    
    def _body(self, cfg):
# =============================================================================
#         qub_ch = self.cfg["qub_channel"]
#         self.reset_phase(gen_ch = [qub_ch], t=0)
# =============================================================================
        sigma = float(cfg["qub_sigma"])
        num_sigma = int(cfg["num_sigma"])
        
        pulse_len = float(cfg['hold_length']) + num_sigma*sigma
        
        offset = cfg["adc_trig_offset"]
        meas_time = self.cfg["meas_time"]
        ex_time = meas_time - cfg['qub_delay'] - pulse_len
        
        
        # Optional phase reset behavior
        if cfg.get("phase_reset", False):
            self.pulse(ch=cfg["qub_channel"], name="qub_phrst", t=0)
        
        #Sets off the ADC
        self.trigger(ros=[cfg['ro_channel']],
                    pins=[0],
                    t=offset)
        
        self.pulse(ch=cfg["qub_channel"],name='qub_pulse',t=ex_time)
        self.pulse(ch=cfg["cav_channel"],name='cav_pulse',t=meas_time)
        self.wait_auto()
        self.delay(self.cfg["relax_delay"])


def get_T1_settings():
    settings = {}
    
    settings['scanname'] = 'initial_power_scan_q4'
    settings['meas_type'] = 'Reverse_Spec'
    # settings['phase_reset'] = True
    
    # settings['cav_freq'] = 1e9
    # settings['meas_gain'] = 1000
    
    # settings['qub_freq'] = 4e9
    # settings['qub_gain'] = 1000
    
    # #Sweep parameters    
    # settings['Tau_min']    = 200e-9
    # settings['Tau_max']    = 30e-6
    # settings['Tau_points'] = 5
    settings['spacing']    = 'Linear'
    
    # settings['T1_guess'] = 10e-6
    # #Card settings
    # settings['reps'] = 1
    # settings['soft_avgs'] = 5e3
    
    return settings

def meas_T1(soc,soccfg,instruments,settings):
    '''
    meas_T1 - This function is the core of the T1 script

    :param soc: _description_
    :type soc: _type_
    :param soccfg: _description_
    :type soccfg: _type_
    :param instruments: _description_
    :type instruments: _type_
    :param settings: _description_
    :type settings: _type_
    '''    

    exp_globals  = settings['exp_globals']
    exp_settings = settings['exp_settings'] 
    m_pulse      = exp_globals['measurement_pulse']
    
    qub_drive_index = exp_settings['qub_drive_index']
    if qub_drive_index == 'D1':
        qub_ch = exp_globals['qub_channel_1']
        qub_channel = exp_globals['qub_channel_1']['ID']
        q_pulse = exp_globals['qubit_pulse_D1']
        
    elif qub_drive_index == 'D2':
        qub_ch = exp_globals['qub_channel_2']
        qub_channel = exp_globals['qub_channel_2']['ID']
        q_pulse = exp_globals['qubit_pulse_D2']
        
    else:
        print("Wrong qubit drive index, check carefully")
    

    stamp    = userfuncs.timestamp()
    saveDir  = userfuncs.saveDir(settings)
    filename = exp_settings['scanname'] + '_' + stamp

    config = {
        'cav_channel'     : exp_globals['cav_channel']['ID'],
        'qub_channel'     : qub_channel,
        'ro_channel'     : exp_globals['ro_channel']['ID'],

        'nqz_c'           : 2,
        'cav_phase'       : m_pulse['cav_phase'],
        'meas_window'     : m_pulse['meas_window'],
        'meas_time'       : m_pulse['meas_pos'],
        'cav_gain'        : exp_settings['cav_gain'],
        'cav_freq'        : 6000, #Placeholder, MHz
        'cav_freq_start'  : (exp_settings['cav_freq_start'])/1e6,
        'cav_freq_stop'  : (exp_settings['cav_freq_stop'])/1e6,
        'cav_mixer_freq'  : ((exp_settings['cav_freq_start']+exp_settings['cav_freq_stop'])/2 
                             + exp_settings['cav_mixer_detuning'])/1e6,
        'freq_points'     : exp_settings['cav_freq_points'],
        
        'nqz_q'           : 2,
        'qub_phase'       : q_pulse['qub_phase'],
        
        'qub_freq'        : exp_settings['qub_freq']/1e6,
        'qub_gain'        : exp_settings['qub_gain'],
        'qub_mixer_freq'  : (exp_settings['qub_freq']+exp_settings['qub_mixer_detuning'])/1e6,

        'qub_sigma'       : q_pulse['sigma'],
        'qub_delay'       : exp_globals['qub_delay_fixed'],
        'num_sigma'       : q_pulse['num_sigma'],
        'hold_length'     : exp_settings['hold_time'], 

        'readout_length'  : m_pulse['meas_window'],
        'adc_trig_offset' : m_pulse['emp_delay'] + m_pulse['meas_pos'],


        'relax_delay'     : exp_globals['relax_delay'],
        'phase_reset'     : exp_settings['phase_reset']
        }

    
    cav_ch = exp_globals['cav_channel']
    #qub_ch = exp_globals['qub_channel']
    ro_ch  = exp_globals['ro_channel']
    # Set attenuator on DAC.
    soc.rfb_set_gen_rf(cav_ch['ID'], cav_ch['Atten_1'], cav_ch['Atten_2'])
    soc.rfb_set_gen_rf(qub_ch['ID'], qub_ch['Atten_1'], qub_ch['Atten_2'])
    # Set attenuator on ADC.
    if exp_globals['Readout_Card'] == "ADC_Card":
        soc.rfb_set_ro_rf(ro_ch['ID'], ro_ch['Atten'])
    
    
    fpts = np.linspace(exp_settings['cav_freq_start'], exp_settings['cav_freq_stop'], exp_settings['cav_freq_points'])
    
    
    indices = list(range(len(fpts)))
    
    amp_int = np.zeros(len(fpts))
    ang_int = np.zeros(len(fpts))

    amp_orig = np.zeros(len(fpts))
    ang_orig = np.zeros(len(fpts))


    
    
    first_it = True
    
# =============================================================================
#     if exp_settings['subtract_background']:
#         #Acquire background trace
# #            qubitgen.freq=3.8e9
# #            time.sleep(0.1)
#         print('Starting Background Trace')
#         bprog = CavitySweep(soccfg,config)
#         holder = bprog.acquire(soc, load_pulses=True, progress=False)
#         
#         I_back = holder[0][0][0]
#         Q_back = holder[1][0][0]
#         print('Background Trace Complete')
#         I_full_b = holder[0][0]
#     else:
# =============================================================================
    I_back, Q_back = 0,0

    tstart = time.time()
    
    for ind in indices:
        
        config['cav_freq'] = fpts[ind]/1e6

        if exp_settings['filter'] == 'all_filter':
            soc.rfb_set_gen_filter(config['cav_channel'], fc=config['cav_freq']/1000, ftype='bandpass', bw=exp_globals['cav_channel']['BW'])
            if exp_globals['Readout_Card'] == "ADC_Card":
                soc.rfb_set_ro_filter(config['ro_channel'], fc=config['cav_freq']/1000, ftype='bandpass', bw=exp_globals['ro_channel']['BW'])
            
            soc.rfb_set_gen_filter(config['qub_channel'], fc=config['qub_freq']/1000, ftype='bandpass', bw=qub_ch['BW'])
            
        elif exp_settings['filter'] == 'no_qubit_filter':
            soc.rfb_set_gen_filter(config['cav_channel'], fc=config['cav_freq']/1000, ftype='bandpass', bw=exp_globals['cav_channel']['BW'])
            if exp_globals['Readout_Card'] == "ADC_Card":
                soc.rfb_set_ro_filter(config['ro_channel'], fc=config['cav_freq']/1000, ftype='bandpass', bw=exp_globals['ro_channel']['BW'])
        
            soc.rfb_set_gen_filter(config['qub_channel'], fc=config['qub_freq']/1000, ftype='bypass')
            
        elif exp_settings['filter'] == 'no_filter':
            soc.rfb_set_gen_filter(config['cav_channel'], fc=config['cav_freq']/1000, ftype='bypass')
            if exp_globals['Readout_Card'] == "ADC_Card":
                soc.rfb_set_ro_filter(config['ro_channel'], fc=config['cav_freq']/1000, ftype='bypass')
            
            soc.rfb_set_gen_filter(config['qub_channel'], fc=config['qub_freq']/1000, ftype='bypass')
            
        else:
            print('Please select one option from:')
            print('\'all_filter\', \'no_qubit_filter\', and \'no_filter\'')
            return
        

        prog = T1_sequence(soccfg,reps = exp_settings['reps'], final_delay = None, final_wait = 0, cfg = config)
        holder = prog.acquire(soc, rounds = exp_settings['rounds'], progress=False)#load_pulses=True, 
        
        ##No background subtraction here!!!!
        I_sig, Q_sig   = [holder[0][0][0], holder[0][0][1]] #<I>, <Q> for signal trace
        

        
#        I_final, Q_final   = [np.mean(I_window), np.mean(Q_window)] #<I>, <Q> for signal trace
        
        I_final = I_sig-I_back #compute <I_net> in the data window
        Q_final = Q_sig-Q_back
        
#        amps[tind] = np.sqrt(I_full**2+Q_full**2)
#        angles[tind] = np.arctan2(Q_full,I_full)*180/np.pi
#        amp_int[tind] = np.sqrt(I_final**2+Q_final**2)
#        ang_int[tind] = np.arctan2(Q_final, I_final)*180/np.pi
        
        amp_int[ind] = np.sqrt(I_final**2 + Q_final**2)
        ang_int[ind] = np.degrees(np.arctan2(Q_final, I_final))
        
        amp_orig[ind] = np.sqrt(I_sig**2+Q_sig**2)
        ang_orig[ind] = np.degrees(np.arctan2(Q_sig, I_sig))

        
        if first_it:
            tstop = time.time()
            estimate_time(tstart, tstop, len(fpts))
           

            first_it = False

        #_______________________________________#
    
        fig = plt.figure(1, figsize=(13,8))
        plt.clf()
        plt.subplot(121)
        plt.plot(fpts, amp_int)
        plt.xlabel('Frequency (Hz)')
        plt.ylabel('Amplitude')  
        plt.subplot(122)
        phase_unwrapped = np.unwrap(ang_int*np.pi/180)*180/np.pi
        phase_plotted = phase_unwrapped - np.linspace(phase_unwrapped[0], phase_unwrapped[-1], len(phase_unwrapped)) + ang_int[0] #unwrap and remove linear trend to prevent large jumps in the plot
        plt.plot(fpts, phase_plotted)
        plt.xlabel('Frequency (Hz)')
        plt.ylabel('Phase')  
        plt.suptitle('Live Transmission data (no fit)\n'+filename)
        fig.canvas.draw()
        fig.canvas.flush_events()
        #plt.savefig(os.path.join(saveDir, filename+'_no_fit.png'), dpi = 150)
    
        # fig2 = plt.figure(2,figsize=(13,8))
        # plt.clf()
    
        # ax = plt.subplot(1,1,1)
        # general_colormap_subplot(ax, xaxis*1e6, taus*1e6, amps, ['Time (us)', 'Tau (us)'], 'Raw data\n'+filename)
    
        # plt.savefig(os.path.join(saveDir, filename+'_fulldata.png'), dpi = 150)
        userfuncs.SaveFull(saveDir, filename, ['fpts', 'amp_int'], locals(), expsettings=settings, instruments=instruments)
     
    plt.savefig(os.path.join(saveDir, filename+'_no_fit.png'), dpi = 150)
        
        
    
    t2 = time.time()
    print('Elapsed time: {}'.format(t2-tstart))

    # Optional Lorentzian fit on last qubit-gain trace
    if curve_fit is not None and len(fpts) >= 4:
        x = fpts / 1e6
        y = amp_int.copy()

        hanger = bool(exp_globals.get("hanger", False))  # True => dip, False => peak
        model = lorentzian_dip if hanger else lorentzian_peak

        offset0 = float(np.median(y))
        idx0 = int(np.argmin(y) if hanger else np.argmax(y))
        f0_0 = float(x[idx0])

        step = float(np.mean(np.diff(x))) if len(x) > 1 else 0.001
        gamma0 = max(5 * step, 0.001)  # gamma is FWHM in GHz for this model
        A0 = float((offset0 - y[idx0]) if hanger else (y[idx0] - offset0))
        A0 = max(A0, 1e-9)

        p0 = [A0, f0_0, gamma0, offset0]
        bounds = ([0, x.min(), 0, -np.inf], [np.inf, x.max(), np.inf, np.inf])

        try:
            popt, _ = curve_fit(model, x, y, p0=p0, bounds=bounds, maxfev=20000)
        except Exception:
            popt = p0

        A, f0, gamma_fwhm, offset = [float(v) for v in popt]
        FWHM_MHz = gamma_fwhm * 1e3

        fig2, ax2 = plt.subplots(figsize=(7, 4.5), num=2, clear=True)
        fig2.suptitle(filename, fontsize=11, y=0.98)
        ax2.plot(x, y, "o", ms=4, label="Data (last qub gain)")
        xf = np.linspace(x.min(), x.max(), 1000)
        ax2.plot(xf, model(xf, *popt), "-", lw=2, label="Lorentzian fit")
        ax2.set_xlabel("Frequency (GHz)")
        ax2.set_ylabel("|S21| (a.u.)")
        ax2.legend()
        ax2.grid(alpha=0.3)
        kind = "dip" if hanger else "peak"
        ax2.set_title(f"Lorentzian {kind}: f0 = {f0/1e3:.7f} GHz, FWHM = {FWHM_MHz/1e3:.2f} MHz", fontsize=10)
        plt.tight_layout(rect=[0, 0, 1, 0.95])
        plt.savefig(os.path.join(saveDir, filename + "_lasttrace_lorentz_fit.png"), dpi=150)

    userfuncs.SaveFull(saveDir, filename, ['fpts','amp_int','ang_int','amp_orig','ang_orig'],
                         locals(), expsettings=settings, instruments=instruments)
    
    if exp_globals['LO']:
        pass
        #logen.output = 0

    return amp_int, ang_int, fpts
   
    

        