#!/usr/bin/env python2
# -*- coding: utf-8 -*-
"""
Created on Mon Aug 29 09:06:37 2022

@author: c37279
"""

import numpy as np




def width(seismogenic_zone_tickness, dip):
    # dip in radian
    
    W = seismogenic_zone_tickness / sin(dip)
    
    return W



def fft(SIGNAL, dt):
	npw2 = int( 2.0 ** ( np.ceil( np.log10(2*len(SIGNAL)) / np.log10(2.0) ) ) )

	SPECTRA = np.fft.rfft(SIGNAL, npw2) * dt
	SPECTRA_d0 = np.delete(SPECTRA,0,0)

	RANGEF = np.fft.rfftfreq( npw2, d = dt )
	RANGEF_d0 = np.delete(RANGEF,0,0)
	
	return SPECTRA_d0, RANGEF_d0


def Corner_Freq(M0, SD, shear_velocity):
    
    corner_freq = 4.9 * (10 ** 6) * shear_velocity * (( SD / M0 ) ** (1/3))           # [km/s], [bar], [dyn.cm]
    
    return corner_freq

def Omega2_Spectra(M0, corner_freq, freq):

    omega2_spectra = np.ones((len(freq)))
    
    omega2_spectra = M0/(1+(freq/corner_freq)**2)
    
    return omega2_spectra