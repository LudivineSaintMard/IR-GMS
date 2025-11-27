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

# Libraries
import numpy as np
import sys
from .METHODS_file_parameters import *
import copy

 
# ---------------------------- FUNCTIONS ---------------------------------------


def po_density(Vs):
    # Ludwig et al. (1970)
    # [Vs] = km/s, [po]=g/cm**3
	po = -0.045*(Vs)**2 + 0.432*Vs + 1.711
	return po


def mu_shearmodulus(Vs, po):
    # [mu]=N/m², [Vs] = m/s, [po]= kg/m**3
    Vs_ms = Vs * 10**3    								
    po_kgm = po * 10**3     					
    mu = po_kgm*(Vs_ms**2) 				
    return mu




# ----------------------------Magnitude/Seismic moment relations 
# ----------------------------Hanks and Kanamori (1979)
# ----------------------------[M0]=dyne.cm
def moment_from_magnitude(magnitude):
    M0 = 10 ** ( 1.5 * (magnitude + 10.7 ) )
    return M0

def magnitude_from_moment(moment):   
    Mw = (2/3) * np.log10(float(moment)) - 10.7 
    return Mw



# ---------------------------- Geometry relations

def width_max(seismogenic_zone_tickness, dip):
    # dip in radian
    W_max = seismogenic_zone_tickness / np.sin(dip)
    return W_max


def surf_from_length(length,width):
    surf_rupt = length * width
    return surf_rupt

def length_from_surface(length_width_ratio, surf_rupt, width_seismzone, dip):
    length = np.sqrt(length_width_ratio*surf_rupt)
    width = length/length_width_ratio
    
    w_max = width_max(width_seismzone, dip)
    
    if width > w_max:
        length_width_ratio_min = length/w_max
        print("The Length/width ratio is too small compared to the seismogenic zone width")
        print("It should be at least", length_width_ratio_min)
        sys.exit()
        
        
    return length, width

def equivalent_radius(surf_rupt):
    Req = np.sqrt(surf_rupt/np.pi)			
    return Req


# ----------------------------Seismic moment/Displacement/surface relation
# ----------------------------Aki (1966)

def disp_from_Aki1966(mu, M0, surf_rup):
    # [moment]= N.m, [surf]=m², [D] = m, [mu]=N/m²
    M0 = M0 * 10**-7 												
    surf_rup = surf_rup * 10 ** 6 											
    disp = M0 / (mu * surf_rup) 	
    disp = disp * 10**-3				
    return disp


def M0_from_Aki1966(mu, disp, surf_rup): 
    # [moment]= N.m, [surf]=m², [D] = m, [mu]=N/m²
    surf_rup = surf_rup * 10 ** 6 			
    disp = disp * 10**3									
    M0 = mu * disp * surf_rup 												
    M0 = M0 * 10**7 												# [moment]= dyn.cm
    return M0





# ---------------------------- Surface/Seismic moment relations
#   Relations from Somerville et al. 1999, Irikura and Miyake 2001, Wells and Coppersmith 1994
#   [M0]=dyne.cm ; [S] = km²

def surface_from_moment(M0,M0_surf_relation):
    
    M0 = float(M0)
    surf_rupt=None
    
    if M0_surf_relation=='IRIKURA_RECIPE':
        
        if M0 < 7.5 * 10 ** 25:									
            surf_rupt = 2.23 * (10**(-15)) * ( M0**(2/3) )	 # Somerville et al. 1999
        elif M0 >= 7.5 * 10 ** 25:								
            surf_rupt = 4.24 * (10**(-11)) * ( M0**(1/2) )	# Irikura and Miyake 2001
        elif M0 >= 1.8 * 10 ** 27:
            surf_rupt = M0 * 10**10
            
    elif M0_surf_relation=='WELLS_COPPERSMITH':
        a = -3.49
        b = 0.91
        Mw = magnitude_from_moment(M0)
        surf_rupt = 10**(a + b*Mw)

    return surf_rupt


def moment_from_surface(surf_rupt,M0_surf_relation):

    surf_rupt = surf_rupt
    M0=None
    
    if M0_surf_relation=='IRIKURA_RECIPE':
        M0 = ( (surf_rupt / 2.23) * (10 **15) ) ** (3/2)	# Somerville et al. 1999
        if M0 >= 7.5 * 10 ** 25:										
            M0 = ( (surf_rupt / 4.24) * (10 **11) ) ** 2 	# Irikura and Miyake 2001	
        if M0 >= 1.8 * 10 ** 27:
            M0 = surf_rupt * 10**-10
            
    elif M0_surf_relation=='WELLS_COPPERSMITH':
        a = 4.07
        b = 0.98
        Mw = a + b * np.log10(surf_rupt)
        M0 = moment_from_magnitude(Mw)

    return M0


# ---------------------------- Eshelby relations
#   [SD]=Pa ; [M0]=Nm ; [Req]=m

def sd_from_eshelby(surf_Req,M0):
    
    Req_m = surf_Req * 10**3 					# Unity conversion from km to m
    M0_Nm = M0 * 10**(-7) 						# Unity conversion from dyn.cm to Nm
    SD_Pa = ( 7 * M0_Nm ) / ( 16 * ( Req_m ** 3 ) )
    SD = SD_Pa * 10**-5 						# Unity conversion from Pa to bar
    
    return  SD


def surf_from_eshelby(SD,M0):
        
    SD_Pa = SD * (10**5)			                   		# Unity conversion
    M0_Nm = M0 * 10**(-7)				                   	# Unity conversion
    Req_m = (( 7 * M0_Nm ) / ( 16 * SD_Pa )) ** (1/3)	    # Eshelby equation	
    Req_km = Req_m * (10**-3) 								# Unity conversion
    surf_rupt = np.pi * (Req_km**2) 
            

    return Req_km,surf_rupt

def moment_from_eshelby(surf_Req,SD):
    
    Req_m = surf_Req * 10**3				            	# Unity conversion
    SD_Pa = SD* 10**5						               	# Unity conversion
    M0_Nm = (SD_Pa * (Req_m**3) * 16 ) / 7 			        # Eshelby equation
    M0 = M0_Nm * 10**7 									    # Unity conversion
    

    return M0


# ---------------------------- Fuji and Matsu'ura (2000)
#   [SD]=Pa ; [M0]=Nm ; [L]=m

def moment_from_FujiMatsu(SD, length, width):
    
    SD_Pa = SD * (10**5)
    length_m = length * 10**3
    width_m = width * 10**3
    
    alpha = 1.4 * 10**(-2)
    beta = 1.0
    
    M0_Nm = (SD_Pa * width_m * (length_m)**2 ) / (alpha*length_m + beta)
    M0 = M0_Nm * 10**7 									    # Unity conversion
    
    return M0



def SD_from_FujiMatsu(M0, length, width):
    
    M0_Nm = M0 * 10**(-7)				                   	# Unity conversion
    length_m = length * 10**3
    width_m = width * 10**3
    
    alpha = 1.4 * 10**(-2)
    beta = 1.0
    
    SD_Pa = ( M0_Nm*(alpha*length_m + beta) ) / (width_m * (length_m)**2)
    SD = SD_Pa * (10**-5)
    
    return SD


# ---------------------------- Self-similarity
# ---------------------------- Kanamori and Anderson (1975)

def Dislocation_Number(gf_M0, M0, gf_SD, SD, Nlw):
    Nd = int( (M0 * gf_SD) / (gf_M0 * SD * Nlw) )
    return Nd



def N_periodicity(Tr, dt, N_dislocation, n_periodicity):
    
    
    if N_dislocation > 1 :
        n_periodicity = int(np.around( Tr / (dt *( N_dislocation-1) )))
    
        if n_periodicity == 0:
            n_periodicity = 1
            
    else:
        n_periodicity = 1
                    
        
    return n_periodicity





# ---------------------------- Rise Time


# ---------------------------- HERP (2008)
def rise_time_fromHERP2008(width, Vr, a):
    T = a * (width/Vr)
    return T

# ---------------------------- GELLER (1976)
def rise_time_fromGELLER1976(surf, Vs):
    T = ( 16 * (surf)**(1/2))/(7*(np.pi)**(3/2)*Vs)
    return T

# ---------------------------- SOMERVILLE ET AL. (1999)
def rise_time_fromSOMERVILLE1999(M0):
    T = 2.03*(10**(-9))*(M0**(1/3))
    return T



def rise_time_calcul(rise_time_opt, width, Vr, a, surf, Vs, M0):

    if rise_time_opt == 'HERP 2008':
        Tr = rise_time_fromHERP2008(width, Vr, a)
    
    elif rise_time_opt == 'SOMERVILLE ET AL 1999':
        Tr = rise_time_fromSOMERVILLE1999(M0)
        
    elif rise_time_opt == 'GELLER 1976':
        Tr = rise_time_fromGELLER1976(surf, Vs)

    return Tr



def time_delay_dislocation(slip_velocity_function, N_dislocation, n_periodicity, Tr):
        
#        if self.dict_param['slip_velocity_function'].value == 'BOXCAR':
#            
#            
#            
#        elif self.dict_param['slip_velocity_function'].value == 'DELTA+BOXCAR':
    
            
        if slip_velocity_function == 'DELTA+EXP':
            
            n_sum_k= int( (N_dislocation-1) * n_periodicity )
            
            time_delay_k = np.ones((n_sum_k))
       
            for k in range(1, n_sum_k+1):
                time_delay_k[k-1] = ((k-1)*Tr) / n_sum_k
            
        
        return n_sum_k, time_delay_k

# ------------------------------- CLASS ---------------------------------------


class Source_param:
    
    """
    This class estimates source parameters such as seismic moment, rupture surface
    stress drop, displacement...
    
    """
    
    def __init__(self, dict_param):
        self.dict_param = dict_param
        
    
    def replace(self,key,value,unity):
        old_key=self.dict_param.get(key,None)
        if old_key is not None:
            parameter=old_key.name
        else:
            parameter=key
        self.dict_param[key]= Parameter_Sismo(parameter=parameter,value=value, unity=unity, code_name=key)
        
        
    def flowchart(self):
        
        """
        This function gives the flowchart to assess source parameters according to defined options
        
        Args:
            input_def (string) : input source parameters defined
            
        Returns:  
            M0 (float) : seismic moment (dyn.cm)
            Mw (float) : moment magnitude 
            length (float) : rupture length (km)
            width (float) : rupture width (km)
            surf_rupt (float) : rupture surface (km²)
            SD (float) : stress drop (bar)
            po (float) : source density (g/cm**3)
            mu (float) : shear modulus (Pa)
            Vr (float) : Rupture velocity (km/s)
            Tr (float) : rise time (sec)
            disp (float) : displacement (km)
        """
        
        if 'M0' in self.dict_param['input_def'].value :
            
            if self.dict_param['Mw0'].unity=='Mw':
                key='Mw'
                value=self.dict_param['Mw0'].value
                unity='Mw'     
                self.replace(key,value, unity)
                self.moment_from_magnitude()
            elif self.dict_param['Mw0'].unity=='dyn.cm':
                key='M0'
                value=self.dict_param['Mw0'].value
                unity='dyn.cm'
                self.replace(key,value, unity)
                self.magnitude_from_moment()
                

                
        if 'RUPTURE_SURFACE' in self.dict_param['input_def'].value :            
            self.surf_from_length()
            self.equivalent_radius()
            length_width_ratio = self.dict_param['length'].value/self.dict_param['width'].value
            self.replace("length_width_ratio", length_width_ratio, 'None')
            
        if self.dict_param['input_def'].value == 'M0':
            self.surface_from_moment()
            self.length_from_surface()
            self.equivalent_radius()
            if self.dict_param['length_width_ratio'] < 2:
                self.sd_from_eshelby()
            elif self.dict_param['length_width_ratio'] >= 2:
                self.sd_from_FujiMatsu()
            
        elif self.dict_param['input_def'].value == 'RUPTURE_SURFACE':
            self.moment_from_surface()
            self.magnitude_from_moment()
            if self.dict_param['length_width_ratio'] < 2:
                self.sd_from_eshelby()
            elif self.dict_param['length_width_ratio'] >= 2:
                self.sd_from_FujiMatsu()


        elif self.dict_param['input_def'].value == 'M0+RUPTURE_SURFACE':
            if self.dict_param['length_width_ratio'].value < 2:
                self.sd_from_eshelby()
            elif self.dict_param['length_width_ratio'].value >= 2:
                self.sd_from_FujiMatsu()

            
        elif self.dict_param['input_def'].value == 'M0+SD':
            self.surf_from_eshelby()
            self.length_from_surface()
            self.equivalent_radius()            
            
        elif self.dict_param['input_def'].value == 'RUPTURE_SURFACE+SD':
            if self.dict_param['length_width_ratio'] < 2:
                self.moment_from_eshelby()
            elif self.dict_param['length_width_ratio'] >= 2:
                self.moment_from_FujiMatsu()
            self.magnitude_from_moment()

            
        
            
        # Total displacement
        if self.dict_param['po'].value == 0 or self.dict_param['po'].value == 'None':
            po = po_density(self.dict_param['Vs'].value)
            self.replace("po", po, 'g/cm**3')
        mu = mu_shearmodulus(self.dict_param['Vs'].value, self.dict_param['po'].value)
        self.replace("mu", mu, 'Pa')
        self.disp_from_Aki1966()


        
        # Rupture velocity
        Vr = self.dict_param['velocity_ratio'].value * self.dict_param['Vs'].value
        self.replace("Vr", Vr, 'km/s')
        
        # Rise Time
        self.rise_time_calcul()
        
        return






# Source functions with appropriate argument
    def rise_time_calcul(self):
        # Rise Time
        if self.dict_param['rise_time_opt'].value == 'HERP 2008':
            Tr = rise_time_fromHERP2008(self.dict_param['width'].value, self.dict_param['Vr'].value,\
                                       self.dict_param['rise_time_alpha'].value)
        
        elif self.dict_param['rise_time_opt'].value == 'SOMERVILLE ET AL 1999':
            Tr = rise_time_fromSOMERVILLE1999(self.dict_param['M0'].value)
            
        elif self.dict_param['rise_time_opt'].value == 'GELLER 1976':
            Tr = rise_time_fromGELLER1976(self.dict_param['surf_rupt'].value, self.dict_param['Vs'].value)

        elif self.dict_param['rise_time_opt'].value == 'CHARACTERISTIC':
            Tr = self.dict_param['rise_time_char'].value
        
        self.replace("Tr", Tr, 'sec')
        
        
    def moment_from_magnitude(self):
        M0 = moment_from_magnitude(self.dict_param["Mw"].value)
        self.replace("M0", M0, 'dyn.cm')
        return
        
    def magnitude_from_moment(self):   
        Mw = magnitude_from_moment(float(self.dict_param["M0"].value))
        self.replace("Mw",Mw, 'Mw')
        return
    
    
    def surf_from_length(self):
        surf_rupt = surf_from_length(self.dict_param['length'].value,self.dict_param['width'].value)
        self.replace('surf_rupt', surf_rupt, 'km**2')
        return
    
    def length_from_surface(self):
        length,width=length_from_surface(self.dict_param['length_width_ratio'].value,self.dict_param['surf_rupt'].value,\
                                         self.dict_param['width_seismzone'].value,self.dict_param['dip'].value)
        self.replace('length',length, 'km')
        self.replace('width',width, 'km')
        return 

    def equivalent_radius(self):
        surf_Req =equivalent_radius(self.dict_param['surf_rupt'].value)
        self.replace('surf_Req',surf_Req, 'km')					
        return 


    def surface_from_moment(self):
        surf_rupt=surface_from_moment(float(self.dict_param['M0'].value),
                                      self.dict_param['M0_surf_relation'].value)
        
        if surf_rupt is not None:
            self.replace('surf_rupt',surf_rupt, 'km**2')					
        return


    def moment_from_surface(self):
        M0=moment_from_surface(self.dict_param['surf_rupt'].value,
                               self.dict_param['M0_surf_relation'].value)
                
        if M0 is not None:
            self.replace('M0',M0, 'dyn.cm')					
        return


    def sd_from_eshelby(self):
        SD=sd_from_eshelby(self.dict_param['surf_Req'].value, self.dict_param['M0'].value)

        self.replace('SD',SD, 'bar')					
        return 
    
    
    def surf_from_eshelby(self):
        Req_km,surf_rupt=surf_from_eshelby(self.dict_param["SD"].value,self.dict_param["M0"].value)

        self.replace('surf_Req', Req_km, 'km')			
        self.replace('surf_rupt', surf_rupt, 'km**2')			
        return
    
    def moment_from_eshelby(self):
        M0=moment_from_eshelby(self.dict_param['surf_Req'].value, self.dict_param['SD'].value)
       
        self.replace('M0',M0, 'dyn.cm')					
        return
    
    def moment_from_FujiMatsu(self):
        M0 = moment_from_FujiMatsu( self.dict_param['SD'].value,  self.dict_param['length'].value,  self.dict_param['width'].value)
        
        self.replace('M0',M0, 'dyn.cm')					
        return
    
    def sd_from_FujiMatsu(self):
        SD = SD_from_FujiMatsu(self.dict_param['M0'].value, self.dict_param['length'].value,  self.dict_param['width'].value)

        self.replace('SD',SD, 'bar')					
        return 
    
    def disp_from_Aki1966(self):
        disp = disp_from_Aki1966(self.dict_param['mu'].value, self.dict_param['M0'].value, self.dict_param['surf_rupt'].value)	
        self.replace('disp', disp, 'km')		
        return





#-------------------------------------------------------- SMALL EVENT PARAMETERS

class GF_parameter(Source_param):
    
    """
    This class estimates parameters related to Greens Function source parameters 
    such as GF rupture surface, number of subfautls, number of dislocation...
    """
    
    def __init__(self, dict_param,N_length=None,N_width=None):
        
        """
        This function set parameters so the dictionnary keys can be used with functions
        from class Source_Parameters.
        """
        
        # Stocking parameters value related to rupture fault
        self.ff_length=dict_param["length"].value
        self.ff_width=dict_param["width"].value
        self.ff_SD=dict_param["SD"].value
        self.ff_M0=dict_param["M0"].value
        dict_param_gf=dict_param.copy()
        # Identifying parameters commun to rupture fault and gf subfault
        keys_to_gf=set(["M0","Mw","surf_rupt", "length", "width", "surf_Req", "disp"])
        # Modifying key name from 'gf_parameter' to 'parameter'
        for key in list(dict_param.keys()):
            mods=key.split("_")
            if mods[0]=="gf":
                new_name="_".join(mods[1:])
                dict_param_gf[new_name]=dict_param_gf[key]
                del dict_param_gf[key]
                keys_to_gf.add(new_name)


        Source_param.__init__(self, dict_param_gf)
        
        # Green function type assessment 
        if self.dict_param['type'].value == 'EGF':
            self.EGF_type_calcul(N_length=N_length,N_width=N_width)
        elif self.dict_param['type'].value == 'SGF':
            self.SGF_type_calcul()
            
        self.dict_param=dict_param_gf
        
        # Modifying key name from 'parameter' to 'gf_parameter'
        for key in keys_to_gf:
             
             self.dict_param["gf_"+key]=self.dict_param[key]
             self.dict_param["gf_"+key].code_name="gf_"+self.dict_param["gf_"+key].name
             del self.dict_param[key]
             
             
        # Fault array subtype
            # Creation of an array representing subfaults
        fault_array_subtype = np.zeros(( int(self.dict_param['N_width'].value), int(self.dict_param['N_length'].value)))
        self.replace("fault_array_subtype", fault_array_subtype, 'None')
            
        return
            
        
    def EGF_type_calcul(self,N_length=None,N_width=None):
        
        """
        This function assess parameters related to GF
        
        Args:
            dict_param (dictionary) : dictionary containing all source parameters
            
        Returns:  
            gf_surf_rupt (float) : rupture surface of green function (km²)
            gf_length (float) : length of GF subfault (km)
            gf_width (float) : width of GF subfault (km)
            gf_disp (float) : displacement of GF subfault (km)
            N_length (int) : number of subfaults in length 
            N_width (int) : number of subfaults in width
            N_fault (int) : number of saubfaults
            N_dislocation (int) : number of dislocation
            N_periodicity (int) : number to avoid artificial periodicity
            n_sum_k (int) : number of summation on dislocation
            time_delay_k (float array (N_dislocation)) : time delay due to dislocation
            
        """
        
        # GF source parameters
        if self.dict_param['Mw0'].unity=='Mw':
            key='Mw'
            value=self.dict_param['Mw0'].value
            unity='Mw'     
            self.replace(key,value, unity)
            self.moment_from_magnitude()
            
            
        elif self.dict_param['Mw0'].unity=='dyn.cm':
            key='M0'
            value=self.dict_param['Mw0'].value
            unity='dyn.cm'
            self.replace(key,value, unity)
            self.magnitude_from_moment()
        
        # GF geometry
        self.surf_from_eshelby()
        gf_length = np.sqrt(self.dict_param['surf_rupt'].value)
        self.replace('length', gf_length, 'km')
        gf_width = gf_length	
        self.replace('width', gf_width, 'km')
        
        # Number of subfaults
        if N_length is None:
            N_length = int( np.around(self.ff_length / self.dict_param['length'].value) )
        self.replace('N_length', N_length, 'None')
        if N_width is None:
            N_width = int( np.around(self.ff_width / self.dict_param['width'].value) )
        self.replace('N_width', N_width, 'None')
        N_fault = N_length *  N_width
        self.replace('N_fault', N_fault, 'None')
        
        # subfaults parameters
        self.disp_from_Aki1966()
        self.dislocation_number()
        self.N_periodicity()
        self.time_delay_dislocation()
        
        

        
        N_width = int(self.dict_param['N_width'].value)
        N_length = int(self.dict_param['N_length'].value)
        
        disp_array = np.ones((N_width, N_length)) * self.dict_param['disp'].value
        self.replace('disp_array', disp_array, 'None')
        

        return
    
    
    def N_periodicity(self):
        
        if self.dict_param['n_periodicity'].value == 0:
        
            n_periodicity = int(np.around(self.dict_param['Tr'].value/\
                            (self.dict_param['dt'].value * (self.dict_param['N_dislocation'].value-1))))
    
            if n_periodicity == 0:
                n_periodicity = 1
                
            
            self.replace('n_periodicity', n_periodicity, 'None')
            
        return
    

    
    def dislocation_number(self):
        
        N_dislocation = int( np.around( (self.ff_M0 * self.dict_param['SD'].value)\
        / (self.dict_param['M0'].value * self.ff_SD \
           * self.dict_param['N_fault'].value)) )
        self.replace('N_dislocation', N_dislocation, 'None')
        
        return
    
    
    def time_delay_dislocation(self):
        
#        if self.dict_param['slip_velocity_function'].value == 'BOXCAR':
#            
#            
#            
#        elif self.dict_param['slip_velocity_function'].value == 'DELTA+BOXCAR':
    
        n_sum_k, time_delay_k=time_delay_dislocation(self.dict_param['slip_velocity_function'].value,
                                                    self.dict_param['N_dislocation'].value,
                                                    self.dict_param['n_periodicity'].value,
                                                    self.dict_param['Tr'].value)

        self.replace('n_sum_k', n_sum_k, 'None')
        self.replace('time_delay_k', time_delay_k, 'sec')

        
        return        
        
        
    
    
class SVF_parameter():
    
    def __init__(self, dict_param):
        
        self.dict_param = dict_param
        
        #if self.dict_param['slip_velocity_function'].value == 'DELTA+EXP':
            
        #    self.dict_result=self.workflow(width,M0,surf_rupt,large_M0,small_M0,small_SD,N_fault)
            

    def rise_time_calcul(self,width,large_M0,surf_rupt):
        # Rise Time
        Tr=rise_time_calcul(self.dict_param['rise_time_opt'].value, 
                            width, self.dict_param['Vr'].value, 
                            self.dict_param['rise_time_alpha'].value, 
                            surf_rupt, 
                             self.dict_param['Vs'].value, 
                            large_M0)
#        if self.dict_param['rise_time_opt'].value == 'HERP 2008':
#            Tr = rise_time_fromHERP2008(width, self.dict_param['Vr'].value,\
#                                       self.dict_param['rise_time_alpha'].value)
#        
#        elif self.dict_param['rise_time_opt'].value == 'SOMERVILLE ET AL 1999':
#            Tr = rise_time_fromSOMERVILLE1999(large_M0)
#            
#        elif self.dict_param['rise_time_opt'].value == 'GELLER 1976':
#            Tr = rise_time_fromGELLER1976(surf_rupt, self.dict_param['Vs'].value)
#
#        elif self.dict_param['rise_time_opt'].value == 'CHARACTERISTIC':
#            Tr = self.dict_param['rise_time_char'].value
        
        return Tr
    
    
    def dislocation_number(self,large_M0,small_M0,small_SD,large_SD,N_fault):
        
        #N_dislocation = int( np.around( (large_M0 * small_SD) / ( small_M0 * large_SD * N_fault) ) )
        N_dislocation =Dislocation_Number(small_M0, large_M0, small_SD, large_SD, N_fault)
        return N_dislocation
    
    
    def N_periodicity(self,Tr,N_dislocation):
        
        if self.dict_param['n_periodicity'].value == 0:        
            n_periodicity = int(np.around(Tr/\
                            (self.dict_param['dt'].value * (N_dislocation-1))))
    
            if n_periodicity == 0:
                n_periodicity = 1
        
        else:
            n_periodicity = self.dict_param['n_periodicity'].value
                
        return n_periodicity
    
    
    
    
    
    def time_delay_dislocation(self,Tr,N_dislocation,n_periodicity):
        
    
        n_sum_k, time_delay_k = time_delay_dislocation(self.dict_param['slip_velocity_function'].value,
                                                    N_dislocation,
                                                    n_periodicity,
                                                    Tr)

        
        return  n_sum_k, time_delay_k
        
    def workflow(self,width,surf_rupt,large_M0,small_M0,small_SD,large_SD,N_fault):
        dict_param=copy.deepcopy(self.dict_param)
        source_param=Source_param(dict_param)
        Tr=self.rise_time_calcul(width,large_M0,surf_rupt)
        
        source_param.replace("Tr",Tr,"None")
        
        N_dislocation=self.dislocation_number(large_M0,small_M0,small_SD,large_SD,N_fault)
        source_param.replace("N_dislocation",N_dislocation,"None")

        n_periodicity=self.N_periodicity(Tr,N_dislocation)
        source_param.replace("n_periodicity",n_periodicity,"None")
        
        if N_dislocation<2:
            n_sum_k=0
            time_delay_k=np.zeros((2,))
            
        else:
                n_sum_k, time_delay_k=self.time_delay_dislocation(Tr,N_dislocation,n_periodicity)
        source_param.replace("n_sum_k",n_sum_k,"None")

        source_param.replace("time_delay_k",time_delay_k,"None")
        
        return source_param.dict_param
    
        
#    def SGF_type_calcul(self):
    
    
    
    
    
            
            
            
            
            
            
            
            
            
