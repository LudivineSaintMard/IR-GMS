#!/usr/bin/env python2
# -*- coding: utf-8 -*-
"""
Created on Wed Jul 13 11:28:06 2022

@author: c37279
"""

import obspy
import numpy as np




def sac2txt(NS_file_name, EW_file_name, Z_file_name, final_file_name):
    
    NS_file_data = obspy.read(NS_file_name)
    EW_file_data = obspy.read(EW_file_name)
    Z_file_data = obspy.read(Z_file_name)

    NS_acc = NS_file_data[0].data
    EW_acc = EW_file_data[0].data
    Z_acc = Z_file_data[0].data
    
    NS_dt = NS_file_data[0].stats.delta
    EW_dt = EW_file_data[0].stats.delta
    Z_dt = Z_file_data[0].stats.delta
    
    NS_npts = NS_file_data[0].stats.npts
    EW_npts = EW_file_data[0].stats.npts
    Z_npts = Z_file_data[0].stats.npts
    
    if NS_dt == EW_dt and EW_dt == Z_dt and NS_npts == EW_npts and EW_npts == Z_npts :
        dt = NS_dt
        npts = NS_npts
        t = np.arange(0, npts*dt, dt)
    else:
        print('Error: not same dt or npts betwenn NS, EW, and Z')
        
    with open(final_file_name, 'w') as textfile: 
        for i in range(npts):
            textfile.write(str(t[i])+';'+str(NS_acc[i])+';'+str(EW_acc[i])+';'+str(Z_acc[i])+'\n')

    return 


NS_file_name = '/home/c37279/Documents/Projet/SIGMA2/Seisme Le Teil/Pre processing/EGF/2019_11_23_221457/2019B_OGLP_N_acc.sac'
EW_file_name = '/home/c37279/Documents/Projet/SIGMA2/Seisme Le Teil/Pre processing/EGF/2019_11_23_221457/2019B_OGLP_E_acc.sac'
Z_file_name = '/home/c37279/Documents/Projet/SIGMA2/Seisme Le Teil/Pre processing/EGF/2019_11_23_221457/2019B_OGLP_Z_acc.sac'
final_file_name = 'EGF_23112019_OGLP'

sac2txt(NS_file_name, EW_file_name, Z_file_name, final_file_name)
