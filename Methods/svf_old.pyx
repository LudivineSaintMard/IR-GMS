#cython: language_level=3,boundscheck=False, wraparound=False, nonecheck=False,cdivision=True
import logging
import numpy as np
cimport numpy as np
cimport cython
from cython.parallel import prange
import time
import os
cimport openmp
from libc.math cimport isnan, INFINITY,exp

logger = logging.getLogger(__name__)

@cython.boundscheck(False)  # Deactivate bounds checking
@cython.wraparound(False)   # Deactivate negative indexing.
cdef class Slip_Velocity_Function_c:
    cdef int Nw
    cdef int Nl
    cdef double[:] time
    cdef int n_sum_k
    cdef double[:] time_delay_k
    cdef int N_dislocation
    cdef int n_periodicity
    cdef double[:] SVF
    cdef int len_time
    cdef int n_jobs
    cdef double max_tij
    cdef double min_tij
    cdef double max_tk
    cdef double[:,:] time_delay_ij
    cdef double[:,:,:] SVF_array
    def __cinit__(self,double[:] time_array,int Nw, int Nl,int n_sum_k,double[:] time_delay_k, int N_dislocation,int n_periodicity,double[:,:] time_delay_ij,int n_jobs):
        self.time = time_array
        self.Nw=Nw
        self.Nl=Nl
        self.n_sum_k=n_sum_k
        self.time_delay_k=time_delay_k
        self.N_dislocation=N_dislocation
        self.n_periodicity=n_periodicity
        self.len_time=len(time_array)
        self.SVF=np.zeros((len(time_array)))
        self.n_jobs=n_jobs
        self.time_delay_ij=time_delay_ij
        self.max_tij=np.max(time_delay_ij)
        self.min_tij=np.min(time_delay_ij)
        self.max_tk=np.max(time_delay_k)
        self.SVF_array=np.zeros((self.Nw, self.Nl, self.len_time))
        
        
    @cython.boundscheck(False)  # Deactivate bounds checking
    @cython.wraparound(False)   # Deactivate negative indexing.
    cdef bint dirac_function(self,int  it,double time_delay_ij) nogil:
        if it==0 and time_delay_ij==self.time[it]:
            return True
        elif  self.time[it-1]<time_delay_ij<=self.time[it]:
            return True
        else:
            return False

    @cython.boundscheck(False)  # Deactivate bounds checking
    @cython.wraparound(False)   # Deactivate negative indexing.
    cdef double SVF_delta_exp(self,int it, double time_delay_subfault) nogil:

        cdef double sum_dis=0
        cdef int k
        cdef double sum_k=0
        cdef double SVF_func=0
        cdef double t_k
        
        for k in range(1, self.n_sum_k+1):
            t_k=self.time_delay_k[k-1]
            
            if self.dirac_function(it, time_delay_subfault+t_k):
                
                sum_k= 1 / ( exp( (k-1)/float(self.n_sum_k) ))
                sum_dis = sum_dis + sum_k
                
        SVF_func = (1/(float(self.n_periodicity)*(1.0-exp(-1.0)))) * sum_dis

        if self.dirac_function(it,time_delay_subfault):
            SVF_func=SVF_func + 1
       
        return SVF_func
    
    @cython.boundscheck(False)  # Deactivate bounds checking
    @cython.wraparound(False)   # Deactivate negative indexing.
    cdef double[:] SVF_corrected(self,double time_delay_ij,double[:] SVF) nogil:
        cdef int dt
        
        for dt in range(0,self.len_time):#prange(0,self.len_time,num_threads=self.n_jobs,nogil=True):
            if self.time[dt]<=self.max_tij+self.max_tk:
                SVF[dt]=self.SVF_delta_exp(dt,time_delay_ij)
            else:
                break

        SVF=self.correct_null(SVF)
        return SVF
    @cython.boundscheck(False)  # Deactivate bounds checking
    @cython.wraparound(False)   # Deactivate negative indexing.
    
    
    cdef double[:] correct_null(self, double[:] F)nogil:
        cdef int i,j,k
        for i in range(1,self.len_time-1):
            if F[i]==0 and F[i-1]!=0 and F[i+1]!=0:
                F[i]=(F[i-1]+F[i+1])/2
#        for i in range(1,self.len_time):
#            if F[i]==0 and F[i-1]!=0:
#                j=i
#                while j<self.len_time and F[j]==0:
#                    j+=1
#                if F[j]!=0 and j<self.len_time:
#                    for k in range(i,j):
#                        F[k]=(F[i-1]+F[j])/2
        return F
    @cython.boundscheck(False)  # Deactivate bounds checking
    @cython.wraparound(False)   # Deactivate negative indexing.
    def run(self):
  
        
        cdef int i
        cdef int j
       
        for i in prange(0, self.Nw,num_threads=min(self.n_jobs,self.Nw),nogil=True):
            for j in range(0, self.Nl):
                self.SVF_array[i,j,:] = self.SVF_corrected( self.time_delay_ij[i,j],self.SVF_array[i,j,:])

        return np.array(self.SVF_array)
