#!/usr/bin/env python2
# -*- coding: utf-8 -*-

# Created in 2022 by Ludivine Saint-Mard

# ....................METHODS SOURCE PARAMETERS 
#------------------------------------------------------------------------------
#
# This method class allows to determine seisic source parameters such as surface, 
# seismic moment, stress drop...
#
#-------------------------------------------------------------------------------

import numpy as np
import sys
from .METHODS_file_parameters import *


class Hypocenter_location:
    
    def __init__(self, dict_param):
        
        self.dict_param=dict_param
        
    # Two ways to set the fault in the space: according to the fault informations (TLS) or to epicenter information (EPICENTER)
        
        if self.dict_param['ref_point'].value == 'HYPOCENTER' or self.dict_param['ref_point'].value == 'TLS':
            self.hypocenter_loc_hypoortls()
                    
        elif self.dict_param['ref_point'].value == 'HYPOCENTER AND TLS':
            self.hypocenter_loc_hypoandtls()  
        
        
            
# Localisation of hypocenter over the fault
    def hypocenter_loc_hypoandtls(self):
        
        self.dict_param['hyp_line']=Parameter_Sismo(parameter="hyp_line", unity="i", code_name="hyp_line")
        self.dict_param['hyp_column']=Parameter_Sismo(parameter="hyp_column", unity="j", code_name="hyp_column")
        self.dict_param['hyp_length']=Parameter_Sismo(parameter="hyp_length", unity="km", code_name="hyp_length")
        self.dict_param['hyp_width']=Parameter_Sismo(parameter="hyp_width", unity="km", code_name="hyp_width")

        
        # Vertical
        if self.dict_param['hyp_depth'].value < self.dict_param['TLS_depth'].value:
            print('ValueError: the hypocenter depth is inferior to the TLS depth')
            sys.exit()

        else:
            self.dict_param['hyp_width'].value =  abs(self.dict_param['hyp_depth'].value - \
                           self.dict_param['TLS_depth'].value) / np.sin(self.dict_param['dip'].value)
            self.dict_param['hyp_width'].unity = 'km'
            for n in range(0, self.dict_param['N_width'].value):
                if n*(self.dict_param['width'].value/self.dict_param['N_width'].value) <= \
                self.dict_param['hyp_width'].value  < (n+1)*(self.dict_param['width'].value/self.dict_param['N_width'].value) :
                    self.dict_param['hyp_line'].value = n
                    self.dict_param['hyp_line'].unity = 'i'
                    
                    
        # Horizontal
        
        D_TLS2hyp_epi = haversine_distance(self.dict_param['TLS_lat'].value, self.dict_param['TLS_lon'].value,\
                                           self.dict_param['hypo_lat'].value, self.dict_param['hypo_lon'].value)
        D_TLS2hyp = np.sqrt(D_TLS2NUC_epi**2 + (vertical_h * np.sin(self.dict_param['dip'].value))**2)
        self.dict_param['hyp_length'].value = np.sqrt(D_TLS2NUC**2 - self.dict_param['hyp_width']**2)
        self.dict_param['hyp_length'].unity = 'km'
        
        if self.dict_param['hyp_length'].value < self.dict_param['length'].value:
            for n in range(0, self.dict_param['N_length'].value):
                if n*(self.dict_param['length'].value/self.dict_param['N_length'].value) <= self.dict_param['hyp_length'].value < \
                (n+1)*(self.dict_param['length'].value/self.dict_param['N_length'].value):
                    self.dict_param['hyp_column'].value = n
                    self.dict_param['hyp_column'].unity = 'j'


        elif self.dict_param['length'].value <= self.dict_param['hyp_length'].value < \
        self.dict_param['length'].value+self.dict_param['gf_length'].value :
            self.dict_param['hyp_column'].value = self.dict_param['N_length'].value-1
            self.dict_param['hyp_column'].unity = 'j'

        else:
            print('ValueError: distance between TLS and hypocenter is higher than the length of the fault')
            sys.exit()
        
        return
    
    
    def hypocenter_loc_hypoortls(self):
        
        self.dict_param['hyp_line']=Parameter_Sismo(parameter="hyp_line", unity="i", code_name="hyp_line")
        self.dict_param['hyp_column']=Parameter_Sismo(parameter="hyp_column", unity="j", code_name="hyp_column")
        self.dict_param['hyp_length']=Parameter_Sismo(parameter="hyp_length", unity="km", code_name="hyp_length")
        self.dict_param['hyp_width']=Parameter_Sismo(parameter="hyp_width", unity="km", code_name="hyp_width")

        
        if self.dict_param['hyp_vertical'].unity == 'km':

            self.dict_param['hyp_width'].value = self.dict_param['hyp_vertical'].value
            self.dict_param['hyp_width'].unity = self.dict_param['hyp_vertical'].unity

            if self.dict_param['hyp_width'].value > self.dict_param['width'].value:
                print('ValueError: length of hypocenter is superior to W')
                sys.exit()

            else:
                for n in range(0,int(self.dict_param['N_width'].value)):
                    if n*(self.dict_param['width'].value/self.dict_param['N_width'].value) <= \
                    self.dict_param['hyp_width'].value < \
                    (n+1)*(self.dict_param['width'].value/self.dict_param['N_width'].value):
                        self.dict_param['hyp_line'].value = n
                        self.dict_param['hyp_line'].unity = 'i'

        elif self.dict_param['hyp_vertical'].unity == 'i':

            self.dict_param['hyp_line'].value = self.dict_param['hyp_vertical'].value
            self.dict_param['hyp_line'].unity = self.dict_param['hyp_vertical'].unity

            if self.dict_param['hyp_line'].value > self.dict_param['N_width'].value:
                print('ValueError: line of hypocenter is superior to Nw')
                sys.exit()

            else:
                self.dict_param['hyp_line'].value = self.dict_param['hyp_line'].value-1
                self.dict_param['hyp_width'].value = self.dict_param['hyp_line'].value\
                *self.dict_param['gf_width'].value + (self.dict_param['gf_width'].value/2)
                self.dict_param['hyp_width'].unity = 'km'
                
                
                
        if self.dict_param['hyp_horizontal'].unity == 'km':
            self.dict_param['hyp_length'].value = self.dict_param['hyp_horizontal'].value
            self.dict_param['hyp_length'].unity = self.dict_param['hyp_horizontal'].unity

            if self.dict_param['hyp_length'].value > self.dict_param['length'].value:
                print('ValueError: column of hypocenter is superior to L')
                sys.exit()                

            else:
                for n in range(0, int(self.dict_param['N_length'].value)):
                    if n*(self.dict_param['length'].value/self.dict_param['N_length'].value) <=\
                    self.dict_param['hyp_length'].value < (n+1)*\
                    (self.dict_param['length'].value/self.dict_param['N_length'].value):
                        self.dict_param['hyp_column'].value = n
                        self.dict_param['hyp_column'].unity = 'j'


        elif self.dict_param['hyp_horizontal'].unity == 'j':
            
            self.dict_param['hyp_column'].value = self.dict_param['hyp_horizontal'].value
            self.dict_param['hyp_column'].unity = self.dict_param['hyp_horizontal'].unity

            if self.dict_param['hyp_column'].value > self.dict_param['N_length'].value:
                print('ValueError: column of hypocenter is superior to N_l')
                sys.exit() 

            else:
                self.dict_param['hyp_column'].value = self.dict_param['hyp_column'].value -1
                self.dict_param['hyp_length'].value = self.dict_param['hyp_column'].value*\
                self.dict_param['gf_length'].value + (self.dict_param['gf_length'].value/2)
                
        return
