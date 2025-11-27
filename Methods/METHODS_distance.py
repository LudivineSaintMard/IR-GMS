#!/usr/bin/env python2
# -*- coding: utf-8 -*-


# Created in 2022 by Ludivine Saint-Mard


# ....................METHODS DISTANCE PARAMETERS 
#------------------------------------------------------------------------------
#
# This method class allows to determine distance and time delay for the considered station
#
#-------------------------------------------------------------------------------

# Libraries
import numpy as np
import sys
from .METHODS_file_parameters import *


# ---------------------------- FUNCTIONS ---------------------------------------

def haversine_distance(lat1, lon1, lat2, lon2):    

    Rearth = 6371                                #Earth radius in km
    delta_lat = lat2 - lat1
    delta_lon = lon2 - lon1
    a = ( np.sin(delta_lat / 2) ** 2 ) + np.cos(lat1) * np.cos(lat2) * ( np.sin(delta_lon / 2 ) ** 2 )
    c = 2 * np.arctan2( np.sqrt(a), np.sqrt(1-a) )
    d = Rearth * c
    
    return d

def bearing(lat1, lon1, lat2, lon2):

    X = np.cos(lat2)*np.sin(lon2-lon1)
    Y = np.cos(lat1)*np.sin(lat2)-np.sin(lat1)*np.cos(lat2)*np.cos(lon2-lon1)
    brg_rad=np.arctan2(X,Y)

    if brg_rad <0:    
        brg_rad=2*np.pi+brg_rad    

    return brg_rad
    

def sign_oriented_angle(angle2oriented, anglereferenced):
    if  np.pi/2 < abs(angle2oriented - anglereferenced) < (3*np.pi)/2 :
        sign_x = -1
    else:
        sign_x = 1

    if np.pi/2 < abs( (anglereferenced + np.pi/2) - angle2oriented ) < (3*np.pi)/2 :
        sign_y =  -1
    else:
        sign_y = 1

    return sign_x, sign_y



# ---------------------------- CLASS ---------------------------------------


class Distance:
    
    def __init__(self, dict_param, dict_station_name):
     
        """
        This class gives the flowchart to assess distance parameters such as hypocentral distance
        
        Args:
            dict_param (dictionary) : dictionary for source parameters
            dict_station_name (dictionary) : dictionary for station parameters
            
        Returns:  
            R_epi (float) : Epicentral distance (km)
            R_hyp (float) : Hypocentral distance (km)
            R_hyp_vert (float) : Vertical hypocentral distance (km)
            station_xyz (float array (3,3)) : coordinates of station in base (x,y,z)
            R_hyp2sub (float array (N_l, N_w)) : rupture distance for each subfault (=distance from hypocenter to subfault)
            R_sub2sta (float array (N_l, N_w)) : propagation distance for each subfault (=distance from subfault to station)
            subfault_xyz (float array (N_l, N_w, 3)) : coordinates of subfaults in base (x,y,z)
            R_epi_gf (float) : Epicentral distance of GF
            R_hyp_gf (float) : Hypocentral distance of GF
            time_delay_ij (float (N_l, N_w, 1)) : time delay due to rupture and regional propagation
            time_rupt_ij (float (N_l, N_w, 1)) : time delay due to rupture propagation
        """
        
    # Two ways to set the fault in the space: according to the fault informations (TLS) or to epicenter information (EPICENTER)
    # Base (x,y,z) orthonormal with epicenter for origin and x the vector in the strike direction, y in the direction of the dip, and z the elevation
    # Base (u,v,w) orthonormal with TLS for origin and u the vector in the strike direction, v in the direction of the dip, and w the elevation
           
    
        self.dict_param = dict_param
        self.dict_station_name = dict_station_name
        
        # Calcul distance for fault
        
        if self.dict_param['ref_point'].value == 'HYPOCENTER':
            self.distance4epicenter()
            
        elif self.dict_param['ref_point'].value == 'TLS':
            self.distance4tls()
            
        elif self.dict_param['ref_point'].value == 'HYPOCENTER AND TLS':
            self.distance4epicenter()
            
            
        # Calcul distance for EGF
        # Calculation of epicentral distance
        self.dict_station_name.R_epi_gf = haversine_distance(self.dict_param['gf_lat'].value,\
            self.dict_param['gf_lon'].value, self.dict_station_name.lat, self.dict_station_name.lon)
        # Calculation of vertical hypocenter distance
        self.dict_station_name.R_hyp_vert_gf = abs(self.dict_param['gf_depth'].value + \
        (self.dict_station_name.elev - self.dict_param['gf_elev'].value))
        # Caculation of the hypocentrale distance
        self.dict_station_name.R_hyp_gf = np.sqrt(self.dict_station_name.R_epi_gf ** 2\
                         + self.dict_station_name.R_hyp_vert_gf ** 2)
    
        self.time_delay_subfault()
        
        # Calcul of duration of strong ground motion
        GM_duration_max = np.max(self.dict_station_name.time_delay_ij) + np.max(self.dict_param['time_delay_k'].value)
        self.dict_station_name.GM_duration = GM_duration_max

        
        
            
            
    def distance4epicenter(self):

        # Calculation of epicentral distance
        self.dict_station_name.R_epi = haversine_distance(self.dict_station_name.lat,\
                                                  self.dict_station_name.lon,\
                                                  self.dict_param['hyp_lat'].value,\
                                                  self.dict_param['hyp_lon'].value)
        
        # Calculation of vertical hypocenter distance
        self.dict_station_name.R_hyp_vert = abs(self.dict_param['hyp_depth'].value + \
        (self.dict_station_name.elev - self.dict_param['epi_elev'].value))
        
        # Caculation of the hypocentrale distance
        self.dict_station_name.R_hyp = np.sqrt(self.dict_station_name.R_epi ** 2\
                         + self.dict_station_name.R_hyp_vert ** 2)
        
        # Definition of the angle from Epicenter to Station, related to North
        angle_SEN = bearing(self.dict_param['hyp_lat'].value, self.dict_param['hyp_lon'].value,\
                            self.dict_station_name.lat, self.dict_station_name.lon)

        # Definition of the angle between Station, Epicenter and strike direction
        angle_SEx = abs(angle_SEN - self.dict_param['strike'].value)
        
        # Oriented angles for projection on (x,y,z)
        sign_x, sign_y = sign_oriented_angle(angle_SEN, self.dict_param['strike'].value)
        
        # Coordinates of station in (x,y,z)
        self.dict_station_name.station_xyz = np.array([ \
                         sign_x * self.dict_station_name.R_epi * abs(np.cos(angle_SEx)),\
                         sign_y * self.dict_station_name.R_epi * abs(np.sin(angle_SEx)),\
                         (self.dict_station_name.elev - self.dict_param['epi_elev'].value)\
                                       ])
        
        # Distance and coordinates of subfaults
        self.dict_station_name.R_hyp2sub,\
        self.dict_station_name.R_sub2sta,\
        self.dict_station_name.subfault_xyz = \
        self.distance_station_to_subfault()
    
#        # To calculate TLS lat, lon
#        TLS_xyz = copy.deepcopy(subfault_xyz[0,0])
#        TLS_xyz[0] = TLS_xyz[0] - self.dict_param['gf_length'].value/2
#        TLS_xyz[1] = TLS_xyz[1] - ((self.dict_param['gf_width'].value/2)*np.cos(self.dict_param['dip'].value))
#        TLS_xyz[2] = TLS_xyz[2] + ((self.dict_param['gf_width'].value/2)*np.sin(self.dict_param['dip'].value))
#    
#        distance = np.sqrt( (TLS_xyz[0] - self.dict_station[name].subfault_xyz[self.dict_param['hyp_line'].value, self.dict_param['hyp_column'].value][0])**2\
#                           + (TLS_xyz[1] - self.dict_station[name].subfault_xyz[self.dict_param['hyp_line'].value, self.dict_param['hyp_column'].value][1])**2 )
#        #bearing = coord2distance.angle_bearing_ABC(North_xyz, subfault_xyz[line_h, column_h], TLS_xyz)
#        bearing = coord2distance.angle_bearing_ABC(self.dict_param['strike'].value,\
#                                                   self.dict_station[name].subfault_xyz[self.dict_param['hyp_line'].value,self.dict_param['hyp_column'].value], TLS_xyz)
#        lat_TLS, lon_TLS = coord2distance.distbear2coord(self.dict_param['hyp_lat'].value, self.dict_param['hyp_lon'].value, distance, bearing)
        
        return
        
    def distance4tls(self):
        
        
        # Calculaton of the TLS epicentral distance
        R_tls_epi = haversine_distance(self.dict_station_name.lat,\
                                                  self.dict_station_name.lon,\
                                                  self.dict_param['tls_lat'].value,\
                                                  self.dict_param['tls_lon'].value)
        
        # Calculation of TLS vertical hypocenter distance
        R_tls_hyp_vert = abs(self.dict_param['hyp_depth'].value + \
        (self.dict_station_name.elev - self.dict_param['tls_elev'].value))
        
        
        # Caculation of the TLS hypocentrale distance
        R_tls_hyp = np.sqrt(R_tls_epi ** 2 + R_tls_hyp_vert ** 2)
    
        # Definition of the angle from TLS to Station, related to North
        angle_STN = bearing(self.dict_param['tls_lat'].value, self.dict_param['tls_lon'].value,\
                            self.dict_station_name.lat, self.dict_station_name.lon)

        # Definition of the angle between Station, TLS and strike direction
        angle_STx = abs(angle_STN - self.dict_param['strike'].value)
        
        # Oriented angles for projection on (x,y,z)
        sign_x, sign_y = sign_oriented_angle(angle_STN, self.dict_param['strike'].value)        

        hyp_depth = self.dict_param['tls_depth'].value + (self.dict_param['hyp_vertical'].value * np.sin(self.dict_param['dip'].value))
        self.replace("hyp_depth", hyp_depth, 'km')
    
        # Coordinates in uvw
        Station_uvw = np.array([ sign_x * R_tls_epi * abs(np.cos(angle_STx)),\
            sign_y * R_tls_epi * abs(np.sin(angle_STx)), (self.dict_station_name.elev - self.dict_param['tls_elev'].value) ])
        TLS_uvw = np.array([0, 0, -self.dict_param['tls_depth'].value])
        Epi_uvw = np.array([ self.dict_param['hyp_horizontal'].value, self.dict_param['hyp_vertical'].value\
                            * np.cos(self.dict_param['dip'].value),  (self.dict_param['epi_elev'].value - self.dict_param['tls_elev'].value)])
        #Hypocenter_uvw = np.array([ horizontal_h, vertical_h * np.cos(angle_dip), - depth_h ])
        # subfault_hypo_uvw = np.array([ horizontal_h, vertical_h*np.cos(angle_dip), - depth_h ])
    
        # Coordinates in xyz (Translation of origin from TLS_epi to Epicenter)
        self.dict_station_name.station_xyz = np.array([ Station_uvw[0]-Epi_uvw[0], Station_uvw[1]-Epi_uvw[1], Station_uvw[2]-Epi_uvw[2] ])
        self.dict_station_name.tls_xyz = np.array([ TLS_uvw[0]-Epi_uvw[0],TLS_uvw[1]-Epi_uvw[1], TLS_uvw[2]-Epi_uvw[2] ])
    
        self.dict_station_name.R_epi = np.sqrt( Station_xyz[0]**2 + Station_xyz[1]**2 )
        self.dict_station_name.R_hypo = np.sqrt(self.dict_station_name.R_epi**2 + self.dict_param['hyp_depth'].value**2)
        # Distance and coordinates of subfaults
        self.dict_station_name.R_hyp2sub,\
        self.dict_station_name.R_sub2sta,\
        self.dict_station_name.subfault_xyz = \
        distance_station_to_subfault()
        
        
#        # To calculate Epicenter lat, lon
#        D_TLS2EPI = np.sqrt(Epi_uvw[0]**2 + Epi_uvw[1]**2 )
#        #bearing = coord2distance.angle_bearing_ABC( North_xyz, TLS_xyz, Epicenter_xyz )
#        bearing = coord2distance.angle_bearing_ABC( angle_strike, TLS_xyz, Epicenter_xyz )
#        lat_epicenter, lon_epicenter = coord2distance.distbear2coord(lat_TLS,lon_TLS, D_TLS2EPI, bearing)

        return

    
    
    def distance_station_to_subfault(self):

        # Hypocenter_xyz = np.array([0, 0, -depth_h])
        # vector_x = np.array([1, 0, 0])
        # vector_z = np.array([0, 0, 1])
        N_width=int(self.dict_param['N_width'].value)
        N_length=int(self.dict_param['N_length'].value)
        R_hyp2sub = np.ones((N_width, N_length))
        R_sub2sta = np.ones((N_width, N_length))
        subfault_xyz = np.ones((N_width, N_length, 3))
    
        for i in range(0, N_width):
    
            for j in range(0, N_length):
    
                if i == self.dict_param['hyp_line'].value and j == self.dict_param['hyp_column'].value:    
                    R_sub2sta[i, j] = self.dict_station_name.R_hyp
                    R_hyp2sub[i, j] = 0
                    subfault_xyz[i, j, :] = np.array([0, 0, -self.dict_param['hyp_depth'].value])
    
                else:    
                    # distance fom hypocenter to subfault
                    a = ( j - self.dict_param['hyp_column'].value ) * self.dict_param['gf_length'].value
                    b = ( i - self.dict_param['hyp_line'].value ) * self.dict_param['gf_width'].value
                    R_hyp2sub[i,j] = np.sqrt( a**2 + b**2 )
                    subfault_xyz[i, j, :] = np.array(
                                            [a, 
                                             b * np.cos(self.dict_param['dip'].value),
                                            -(self.dict_param['hyp_depth'].value + b*np.sin(self.dict_param['dip'].value) )] )
    
    
                    # Distance Subfault-Station in (x,y,z) = ( St_x + Sb_x, St_y + Sb_y, St_z + Sb_z )
                    R_sub2sta[i, j] = np.sqrt( 
                    ( ( self.dict_station_name.station_xyz[0] - subfault_xyz[i,j,0] ) **2) +
                    ( ( self.dict_station_name.station_xyz[1] - subfault_xyz[i,j,1] ) **2) +
                    ( ( self.dict_station_name.station_xyz[2] - subfault_xyz[i,j,2] ) **2) )
    
        return R_hyp2sub, R_sub2sta, subfault_xyz    
    
    
# time_subfault(Rs2o, velocityS, Rh2s, Rvelocity, Nl, Nw, opt_fluct = 0)    
    
    def time_delay_subfault(self):
        
        N_width=int(self.dict_param['N_width'].value)
        N_length=int(self.dict_param['N_length'].value)

        time_delay_ij = np.ones((N_width, N_length))
        time_rupt_ij = np.ones((N_width, N_length))

        

        for i in range(0, N_width):
            for j in range(0,N_length):
                
                if self.dict_param['time_fluct_opt'].value == 'YES':
    
                    time_delay_ij[i,j] = ( self.dict_station_name.R_sub2sta[i,j] / self.dict_param['Vs'].value ) +\
                    (self.dict_station_name.R_hyp2sub[i,j] / self.dict_param['Vr'].value ) +\
                    ( ((2*np.random.random()-1)*(1/2)) / self.dict_param['Vr'].value )
                    
                    time_rupt_ij[i,j] = (self.dict_station_name.R_hyp2sub[i,j] / self.dict_param['Vr'].value ) +\
                    ( ((2*np.random.random()-1)*(1/2)) / self.dict_param['Vr'].value )                    
                    
                elif self.dict_param['time_fluct_opt'].value == 'NO':
    
                    time_delay_ij[i,j] = ( self.dict_station_name.R_sub2sta[i,j] / self.dict_param['Vs'].value ) +\
                    (self.dict_station_name.R_hyp2sub[i,j] / self.dict_param['Vr'].value )

                    time_rupt_ij[i,j] = (self.dict_station_name.R_hyp2sub[i,j] / self.dict_param['Vr'].value )
                    
        
        time_delay_ij = time_delay_ij - time_delay_ij.min()
        time_rupt_ij = time_rupt_ij - time_rupt_ij.min()
        
        self.dict_station_name.time_delay_ij=time_delay_ij
        self.dict_station_name.time_rupt_ij=time_rupt_ij

        return time_delay_ij, time_rupt_ij
        

        