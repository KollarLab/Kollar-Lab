# -*- coding: utf-8 -*-
"""
Created on Tue Nov 10 10:46:45 2020

@author: Kollarlab
"""

import matplotlib.pyplot as plt
import numpy as np
import mplcursors
from mpl_toolkits.axes_grid1.inset_locator import inset_axes
from scipy.signal import find_peaks, savgol_filter

def general_VNAplot(xaxis, mags, phases, yaxis, scanname, HWattenuation = 0, 
                 labels=['Freq (GHz)', 'Power (dBm)'], identifier = '', 
                 fig_num = ''):
    '''
    general_VNAplot _summary_

    :param xaxis: _description_
    :type xaxis: _type_
    :param mags: _description_
    :type mags: _type_
    :param phases: _description_
    :type phases: _type_
    :param yaxis: _description_
    :type yaxis: _type_
    :param scanname: _description_
    :type scanname: _type_
    :param HWattenuation: _description_, defaults to 0
    :type HWattenuation: int, optional
    :param labels: _description_, defaults to ['Freq (GHz)', 'Power (dBm)']
    :type labels: list, optional
    :param identifier: _description_, defaults to ''
    :type identifier: str, optional
    :param fig_num: _description_, defaults to ''
    :type fig_num: str, optional
    '''    
    
    if fig_num == '':
        fig = plt.figure(figsize=(13,8))
    else:
        fig = plt.figure(fig_num, figsize=(13,8))
    plt.clf()
    
    ax = plt.subplot(1,2,1)
    general_colormap_subplot(ax,xaxis, yaxis-HWattenuation, mags, labels, 'S21 mag')
    
    ax = plt.subplot(1,2,2)
    general_colormap_subplot(ax,xaxis, yaxis-HWattenuation, phases, labels, 'S21 phase')
    
    plt.suptitle('Filename: {}, {}'.format(scanname, identifier))
    
    fig.canvas.draw()
    fig.canvas.flush_events()
    return

def simplescan_plot(full_data, singledata, 
                    yaxis, 
                    scanname, 
                    labels, 
                    identifier='', 
                    fig_num='', 
                    cmap='hot', 
                    vmin=np.nan, vmax=np.nan,
                    IQdata = False):
    '''
    simplescan_plot _summary_

    :param full_data: _description_
    :type full_data: _type_
    :param singledata: _description_
    :type singledata: _type_
    :param yaxis: _description_
    :type yaxis: _type_
    :param scanname: _description_
    :type scanname: _type_
    :param labels: _description_
    :type labels: _type_
    :param identifier: _description_, defaults to ''
    :type identifier: str, optional
    :param fig_num: _description_, defaults to ''
    :type fig_num: str, optional
    :param cmap: _description_, defaults to 'hot'
    :type cmap: str, optional
    :param vmin: _description_, defaults to np.nan
    :type vmin: _type_, optional
    :param vmax: _description_, defaults to np.nan
    :type vmax: _type_, optional
    :param IQdata: _description_, defaults to False
    :type IQdata: bool, optional
    '''    
    
    if fig_num == '':
        fig = plt.figure(figsize=(13,8))
    else:
        fig = plt.figure(fig_num, figsize=(13,8))
    plt.clf()
    
    #modifying this function so that it can plot mag/phase data or I/Q data
    if not IQdata:
        key1 = 'mags'
        title1 = 'Mag'
        
        key2 = 'phases'
        title2 = 'Phase'
    else:
        key1 = 'Is'
        title1 = 'I'
        
        key2 = 'Qs'
        title2 = 'Q'
    
    ax = plt.subplot(2,2,1)
#    general_colormap_subplot(ax,full_data['xaxis'], yaxis, full_data['mags'], labels, 'Mag', cmap, vmin, vmax)
    general_colormap_subplot(ax,full_data['xaxis'], yaxis, full_data[key1], labels, title1, cmap, vmin, vmax)
    
    ax = plt.subplot(2,2,2)
#    general_colormap_subplot(ax,full_data['xaxis'], yaxis, full_data['phases'], labels, 'Phase', cmap)
    general_colormap_subplot(ax,full_data['xaxis'], yaxis, full_data[key2], labels, title2, cmap)
    
    ax = plt.subplot(2,2,3)
    key = key1[0:-1]
#    plt.plot(singledata['xaxis'], singledata['mag'])
    plt.plot(singledata['xaxis'], singledata[key])
    plt.xlabel(labels[0])
#    plt.title('Single shot mag')
    plt.title('Single shot ' + key)
    
    ax = plt.subplot(2,2,4)
    key = key2[0:-1]
#    plt.plot(singledata['xaxis'], singledata['phase'])
    plt.plot(singledata['xaxis'], singledata[key])
    plt.xlabel(labels[0])
#    plt.title('Single shot phase')
    plt.title('Single shot ' + key)
    
    plt.suptitle('Filename: {}, {}'.format(scanname, identifier))
    
    fig.canvas.draw()
    fig.canvas.flush_events()
    return

def simplescan_plot_TripleDDC(full_data, singledata, 
                    yaxis, 
                    scanname, 
                    labels, 
                    identifier='', 
                    fig_num='', 
                    cmap='hot', 
                    vmin=np.nan, vmax=np.nan,
                    IQdata = False):  
    
    if fig_num == '':
        fig = plt.figure(figsize=(13,8))
    else:
        fig = plt.figure(fig_num, figsize=(13,8))
    plt.clf()
    
    #modifying this function so that it can plot mag/phase data or I/Q data
    if not IQdata:
        key1_1, key1_2, key1_3 = 'mags_carr', 'mags_usb', 'mags_lsb'
        title1_1, title1_2, title1_3 = 'Mag_carr', 'Mag_usb', 'Mag_lsb'
        
        key2_1, key2_2, key2_3 = 'phases_carr', 'phases_usb', 'phases_lsb'
        title2_1, title2_2, title2_3 = 'Phase_carr', 'Phase_usb', 'Phase_lsb'
        
        ax = plt.subplot(3,2,1)
        general_colormap_subplot(ax,full_data['xaxis'], yaxis['carr'], full_data[key1_1], labels, title1_1, cmap, vmin, vmax)
        
        ax = plt.subplot(3,2,2)
        plt.plot(singledata['xaxis'], singledata[key1_1])
        plt.xlabel(labels[0])
        plt.title('Single shot ' + title1_1)
        
        ax = plt.subplot(3,2,3)
        general_colormap_subplot(ax,full_data['xaxis'], yaxis['usb'], full_data[key1_2], labels, title1_2, cmap, vmin, vmax)
        
        ax = plt.subplot(3,2,4)
        plt.plot(singledata['xaxis'], singledata[key1_2])
        plt.xlabel(labels[0])
        plt.title('Single shot ' + title1_2)
        
        ax = plt.subplot(3,2,5)
        general_colormap_subplot(ax,full_data['xaxis'], yaxis['lsb'], full_data[key1_3], labels, title1_3, cmap, vmin, vmax)
        
        ax = plt.subplot(3,2,6)
        plt.plot(singledata['xaxis'], singledata[key1_3])
        plt.xlabel(labels[0])
        plt.title('Single shot ' + title1_3)
        
        plt.suptitle('Filename: {}, {}'.format(scanname, identifier))
        plt.tight_layout()
        mplcursors.cursor(fig, multiple=True)
        
        fig.canvas.draw()
        fig.canvas.flush_events()
        
    else:
        key1_1, key1_2, key1_3 = 'I_carr', 'I_usb', 'I_lsb'
        title1_1, title1_2, title1_3 = 'I_carr', 'I_usb', 'I_lsb'
        
        key2_1, key2_2, key2_3 = 'Q_carr', 'Q_usb', 'Q_lsb'
        title2_1, title2_2, title2_3 = 'Q_carr', 'Q_usb', 'Q_lsb'
        
        ax = plt.subplot(3,2,1)
        plt.plot(singledata['xaxis'], singledata[key1_1])
        plt.xlabel(labels[0])
        plt.title('Single shot ' + title1_1)
        
        ax = plt.subplot(3,2,2)
        plt.plot(singledata['xaxis'], singledata[key2_1])
        plt.xlabel(labels[0])
        plt.title('Single shot ' + title2_1)
        
        ax = plt.subplot(3,2,3)
        plt.plot(singledata['xaxis'], singledata[key1_2])
        plt.xlabel(labels[0])
        plt.title('Single shot ' + title1_2)
        
        ax = plt.subplot(3,2,4)
        plt.plot(singledata['xaxis'], singledata[key2_2])
        plt.xlabel(labels[0])
        plt.title('Single shot ' + title2_2)
        
        ax = plt.subplot(3,2,5)
        plt.plot(singledata['xaxis'], singledata[key1_3])
        plt.xlabel(labels[0])
        plt.title('Single shot ' + title1_3)
        
        ax = plt.subplot(3,2,6)
        plt.plot(singledata['xaxis'], singledata[key2_3])
        plt.xlabel(labels[0])
        plt.title('Single shot ' + title2_3)

    
        plt.suptitle('Filename: {}, {}'.format(scanname, identifier))
        plt.tight_layout()
        mplcursors.cursor(fig, multiple=True)
        
        fig.canvas.draw()
        fig.canvas.flush_events()
    return fig

def simplescan_plot_5toneDDC(full_data, singledata, yaxis, scanname, labels,
                             identifier='', fig_num='', cmap='hot',
                             vmin=np.nan, vmax=np.nan):
    '''
    Plot the five DDC components in the fixed order
    [lsb2, lsb1, carrier, usb1, usb2].

    Each row contains the power-sweep magnitude map, the most recent
    magnitude trace, and the most recent phase trace.
    '''
    if fig_num == '':
        fig = plt.figure(figsize=(16, 16))
    else:
        fig = plt.figure(fig_num, figsize=(16, 16))
    plt.clf()

    tone_keys = ['lsb2', 'lsb1', 'carr', 'usb1', 'usb2']
    tone_titles = ['LSB2 (n=-2)', 'LSB1 (n=-1)', 'Carrier (n=0)',
                   'USB1 (n=+1)', 'USB2 (n=+2)']

    for row, (tone, title) in enumerate(zip(tone_keys, tone_titles)):
        ax = fig.add_subplot(5, 3, 3*row+1)
        general_colormap_subplot(ax, full_data['xaxis'], yaxis[tone],
                                 full_data['mags_'+tone], labels,
                                 'Magnitude '+title, cmap, vmin, vmax)

        ax = fig.add_subplot(5, 3, 3*row+2)
        ax.plot(singledata['xaxis'], singledata['mags_'+tone])
        ax.set_xlabel(labels[0])
        ax.set_title('Latest magnitude '+title)
        ax.grid()

        ax = fig.add_subplot(5, 3, 3*row+3)
        ax.plot(singledata['xaxis'], singledata['phases_'+tone])
        ax.set_xlabel(labels[0])
        ax.set_ylabel('Phase (degrees)')
        ax.set_title('Latest phase '+title)
        ax.grid()

    fig.suptitle('Filename: {}, {}'.format(scanname, identifier))
    fig.tight_layout()
    mplcursors.cursor(fig, multiple=True)
    fig.canvas.draw()
    fig.canvas.flush_events()
    return fig

def simplescan_plot_update(full_data, 
                           singledata, 
                           yaxis, 
                           scanname, 
                           labels, 
                           datanames,
                           titles,
                           identifier='',
                           fig_num='', 
                           cmap='hot', 
                           vmin=np.nan, 
                           vmax=np.nan):
    '''
    simplescan_plot_update _summary_

    :param full_data: _description_
    :type full_data: _type_
    :param singledata: _description_
    :type singledata: _type_
    :param yaxis: _description_
    :type yaxis: _type_
    :param scanname: _description_
    :type scanname: _type_
    :param labels: _description_
    :type labels: _type_
    :param datanames: _description_
    :type datanames: _type_
    :param titles: _description_
    :type titles: _type_
    :param identifier: _description_, defaults to ''
    :type identifier: str, optional
    :param fig_num: _description_, defaults to ''
    :type fig_num: str, optional
    :param cmap: _description_, defaults to 'hot'
    :type cmap: str, optional
    :param vmin: _description_, defaults to np.nan
    :type vmin: _type_, optional
    :param vmax: _description_, defaults to np.nan
    :type vmax: _type_, optional
    '''    
    
    if fig_num == '':
        fig = plt.figure(figsize=(13,8))
    else:
        fig = plt.figure(fig_num, figsize=(13,8))
    plt.clf()
    
    key1 = datanames[0]
    key2 = datanames[1]
    title1 = titles[0]
    title2 = titles[1]
    ax = plt.subplot(2,2,1)
    general_colormap_subplot(ax,full_data['xaxis'], yaxis, full_data[key1], labels, title1, cmap, vmin, vmax)
    
    ax = plt.subplot(2,2,2)
    general_colormap_subplot(ax,full_data['xaxis'], yaxis, full_data[key2], labels, title2, cmap)
    
    ax = plt.subplot(2,2,3)
    key = key1[0:-1]
    plt.plot(singledata['xaxis'], singledata[key])
    plt.xlabel(labels[0])
    plt.title('Single shot ' + key)
    
    ax = plt.subplot(2,2,4)
    key = key2[0:-1]
    plt.plot(singledata['xaxis'], singledata[key])
    plt.xlabel(labels[0])
    plt.title('Single shot ' + key)
    
    plt.suptitle('Filename: {}, {}'.format(scanname, identifier))
    
    fig.canvas.draw()
    fig.canvas.flush_events()
    return

def autoscan_plot(transdata, specdata, singledata, yaxis, scanname, trans_labels, spec_labels, identifier, fig_num = ''):
    '''
    autoscan_plot _summary_

    :param transdata: _description_
    :type transdata: _type_
    :param specdata: _description_
    :type specdata: _type_
    :param singledata: _description_
    :type singledata: _type_
    :param yaxis: _description_
    :type yaxis: _type_
    :param scanname: _description_
    :type scanname: _type_
    :param trans_labels: _description_
    :type trans_labels: _type_
    :param spec_labels: _description_
    :type spec_labels: _type_
    :param identifier: _description_
    :type identifier: _type_
    :param fig_num: _description_, defaults to ''
    :type fig_num: str, optional
    '''    
    
    if fig_num == '':
        fig = plt.figure(figsize=(13,8))
    else:
        fig = plt.figure(fig_num, figsize=(13,8))
    plt.clf()
    
    ax = plt.subplot(3,2,1)
    general_colormap_subplot(ax,transdata['xaxis'], yaxis, transdata['mags'], trans_labels, 'Trans mag')
    
    ax = plt.subplot(3,2,2)
    general_colormap_subplot(ax,transdata['xaxis'], yaxis, transdata['phases'], trans_labels, 'Trans phase')
    
    ax = plt.subplot(3,2,3)
    general_colormap_subplot(ax,specdata['xaxis'], yaxis, specdata['mags'], spec_labels, 'Spec mag')
    
    ax = plt.subplot(3,2,4)
    general_colormap_subplot(ax,specdata['xaxis'], yaxis, specdata['phases'], spec_labels, 'Spec phase')
    
    ax = plt.subplot(3,2,5)
    plt.plot(singledata['xaxis'], singledata['mag'])
    plt.xlabel(spec_labels[0])
    plt.title('Single shot spec mag')
    
    ax = plt.subplot(3,2,6)
    plt.plot(singledata['xaxis'], singledata['phase'])
    plt.xlabel(spec_labels[0])
    plt.title('Single shot spec phase')
    
    plt.suptitle('Filename: {}, {}'.format(scanname, identifier))
    
    fig.canvas.draw()
    fig.canvas.flush_events()
    return

def general_colormap_subplot(ax, xaxis, yaxis, data, labels, 
                             title, cmap = 'hot', vmin = np.nan, vmax = np.nan, cbar=None):
    '''given a subplot object, it should make a decent imshow plot of the data.
    
    You have to handle subtracting out any attenuation and do the labeling after.
    
    Trying to make this the most generic function possible.'''
    
    plt.sca(ax)
    
    #this version will handle the color plot if there is only one row.
    if (type(xaxis) == list) or (type(xaxis) == np.ndarray):
        if (len(xaxis) == 1): 
            xlimits = [xaxis[0]-1e-3, xaxis[0]+1e-3]
        else:
            xlimits = [xaxis[0], xaxis[-1]]
    else:
        xlimits =  [xaxis-1e-3, xaxis+1e-3]
        
    if (type(yaxis) == list) or (type(yaxis) == np.ndarray):
        if (len(yaxis)) == 1:
            ylimits = [yaxis[0]-1e-3, yaxis[0]+1e-3]
        else:
            ylimits = [yaxis[0], yaxis[-1]]  
    else:
        ylimits = [yaxis-1e-3, yaxis+1e-3]
        
    limits = np.concatenate((xlimits, ylimits))
    
    if (not np.isnan(vmax)) and (not np.isnan(vmin)):
#        print('version with color scale limits')
        im = plt.imshow(data, extent = limits, origin='lower', aspect='auto', cmap=cmap, vmin = vmin, vmax = vmax)
    else:
        im = plt.imshow(data, extent = limits, origin='lower', aspect='auto', cmap=cmap)
    plt.xlabel(labels[0])
    plt.ylabel(labels[1])
    plt.title(title)
    if not cbar:
        cbar = plt.colorbar()
        return cbar
    else:
        cbar.update_normal(im)
        return
    
def base_power_plot_imshow(fig, ax, xdata, ydata, zdata, labels, attenuation=0):
    '''
    base_power_plot_imshow _summary_

    :param fig: _description_
    :type fig: _type_
    :param ax: _description_
    :type ax: _type_
    :param xdata: _description_
    :type xdata: _type_
    :param ydata: _description_
    :type ydata: _type_
    :param zdata: _description_
    :type zdata: _type_
    :param labels: _description_
    :type labels: _type_
    :param attenuation: _description_, defaults to 0
    :type attenuation: int, optional
    '''    
    
    #limits = [xdata[0], xdata[-1], ydata[0] + attenuation, ydata[-1] + attenuation]
    
    #this version will handle the color plot if there is only one row.
    if (type(xdata) == list) or (type(xdata) == np.ndarray):
        if (len(xdata) == 1): 
            xlimits = [xdata[0]-1e-3, xdata[0]+1e-3]
        else:
            xlimits = [xdata[0], xdata[-1]]
    else:
        xlimits =  [xdata-1e-3, xdata+1e-3]
        
    if (type(ydata) == list) or (type(ydata) == np.ndarray):
        if (len(ydata)) == 1:
            ylimits = [ydata[0]+ attenuation-1e-3, ydata[0]+ attenuation+1e-3]
        else:
            ylimits = [ydata[0] +attenuation, ydata[-1]+ attenuation]  
    else:
        ylimits = [ydata+attenuation-1e-3, ydata+attenuation+1e-3]
        
        
    limits = np.concatenate((xlimits, ylimits))
    
    pos = ax.imshow(zdata, extent = limits, origin='lower', aspect='auto', cmap='viridis')
    ax.set_xlabel(labels[0])
    ax.set_ylabel(labels[1])
    ax.set_title(labels[2])
    
    fig.colorbar(pos, ax = ax)
    
def pulsed_debug(fig, freqs, powers, mags, phases, amp, phase, scanname, power):
    '''
    pulsed_debug _summary_

    :param fig: _description_
    :type fig: _type_
    :param freqs: _description_
    :type freqs: _type_
    :param powers: _description_
    :type powers: _type_
    :param mags: _description_
    :type mags: _type_
    :param phases: _description_
    :type phases: _type_
    :param amp: _description_
    :type amp: _type_
    :param phase: _description_
    :type phase: _type_
    :param scanname: _description_
    :type scanname: _type_
    :param power: _description_
    :type power: _type_
    '''    

    ax = plt.subplot(2,2,1)
    labels = ['Frequency (GHz)', 'Power (dBm)', 'Voltage (mag)']
    base_power_plot_imshow(fig, ax, freqs/1e9, powers, mags, labels)
    ax = plt.subplot(2,2,2)
    labels = ['Frequency (GHz)', 'Power (dBm)', 'Voltage (phase)']
    base_power_plot_imshow(fig, ax, freqs/1e9, powers, phases, labels)
    ax = plt.subplot(2,2,3)
    plt.plot(freqs/1e9, amp)
    plt.xlabel('Freq (GHz)')
    plt.ylabel('Amp (V)')
    ax = plt.subplot(2,2,4)
    plt.plot(freqs/1e9, phase)
    plt.xlabel('Freq (GHz)')
    plt.ylabel('Phase (deg)')
    
    plt.suptitle('Filename: {}, Power: {}dB'.format(scanname, power))
    
def get_peaks(freqs, mags, window, polyorder, height, width, show_plot = False):
    '''
    get_peaks _summary_

    :param freqs: _description_
    :type freqs: _type_
    :param mags: _description_
    :type mags: _type_
    :param window: _description_
    :type window: _type_
    :param polyorder: _description_
    :type polyorder: _type_
    :param height: _description_
    :type height: _type_
    :param width: _description_
    :type width: _type_
    :param show_plot: _description_, defaults to False
    :type show_plot: bool, optional
    :return: _description_
    :rtype: _type_
    '''    

    filtmag = savgol_filter(mags, window, polyorder)
    
    peaks,_ = find_peaks(-filtmag, height = height, width = width)
    
    if show_plot:
        fig = plt.figure()
        plt.plot(freqs, mags)
        plt.plot(freqs, filtmag)
        plt.plot(freqs[peaks], filtmag[peaks], 'x')
        plt.title('Peaks in signal')
    
    return [freqs[peaks], mags[peaks]]


def load_fig(xlabel, ylabel):
    plt.ion()   # Interactive mode

    fig = plt.figure(figsize=(13, 8))

    ax1 = plt.subplot(1, 2, 1)
    line1, = ax1.plot([], [], 'o-', lw=2)
    ax1.set_xlabel(xlabel[0])
    ax1.set_ylabel(ylabel[0])
    ax1.grid(True)

    ax2 = plt.subplot(1, 2, 2)
    line2, = ax2.plot([], [], 'o-', lw=2)
    ax2.set_xlabel(xlabel[0])
    ax2.set_ylabel(ylabel[1])
    ax2.grid(True)

    plt.tight_layout()
    plt.show(block=False)

    return fig, ax1, ax2, line1, line2