#!/usr/bin/env python2
# -*- coding: utf-8 -*-
"""
Created on Tue Aug 30 16:07:48 2022

@author: c37279
"""


import numpy as np


def fft(SIGNAL, dt):
	npw2 = int( 2.0 ** ( np.ceil( np.log10(2*len(SIGNAL)) / np.log10(2.0) ) ) )

	SPECTRA = abs(np.fft.rfft(SIGNAL, npw2)) * dt
	SPECTRA_d0 = np.delete(SPECTRA,0,0)

	RANGEF = np.fft.rfftfreq( npw2, d = dt )
	RANGEF_d0 = np.delete(RANGEF,0,0)
	
	return SPECTRA_d0, RANGEF_d0