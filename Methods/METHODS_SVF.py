#!/usr/bin/env python2
# -*- coding: utf-8 -*-
"""
Created on Thu Sep 15 09:07:57 2022

@author: c37279
"""

import multiprocessing
from functools import partial

import numpy as np
from Process import *
from scipy import signal

from .METHODS_source_parameters import *
from .svf import Slip_Velocity_Function_c

# ....................METHODS SLIP VELOCITY AND MOMENT RATE FUNCTIONS
# ------------------------------------------------------------------------------
#
# This method gives slip velocity and moment rate functions
#
# -------------------------------------------------------------------------------


class Slip_Velocity_Function:
    def __init__(self, dict_param, dict_station_name):
        self.dict_param = dict_param
        self.dict_station_name = dict_station_name
        self.time = dict_station_name.time

    #        if self.dict_param["slip_velocity_function"].value == "DELTA+EXP":
    #            self.func = self.SVF_delta_exp
    #
    #
    #
    #
    #
    #    def dirac_function(self, it, time_delay_ij, add=0):
    #        if it == 0 and time_delay_ij + add == self.time[it]:
    #            return True
    #        elif self.time[it - 1] < time_delay_ij + add <= self.time[it]:
    #            return True
    #        else:
    #            return False
    #
    #
    #
    #    def SVF_delta_exp(self, it, time_delay_subfault):
    #
    #        n_sum = int(self.dict_param["n_sum_k"].value)
    #
    #        sum_dis = 0
    #
    #        for k in range(1, n_sum + 1):
    #            t_k = self.dict_param["time_delay_k"][k - 1]
    #
    #            if self.dirac_function(it, time_delay_subfault, add=t_k):
    #                sum_k = 1/(np.exp( (k - 1) / ((self.dict_param["N_dislocation"].value - 1)*self.dict_param["n_periodicity"].value)  ))
    #                sum_dis = sum_dis + sum_k
    #
    #        SVF_func = (
    #            1 / self.dict_param["n_periodicity"].value * (1 - np.exp(-1))
    #        ) * sum_dis
    #
    #        if self.dirac_function(it, time_delay_subfault):
    #            SVF_func += 1
    #
    #        return SVF_func
    #
    #
    #
    #    def SVF_corrected(self, ij, time, time_delay_ij):
    #        i = ij[0]
    #        j = ij[1]
    #        time_delay_ij = time_delay_ij[i, j]
    #        SVF = np.zeros((len(time)))
    #        for dt in range(len(time)):
    #            SVF[dt] = self.func(dt, time_delay_ij)
    #        SVF = self.correct_null(SVF)
    #        return SVF
    #
    #
    #
    #    def correct_null(self, F):
    #        for i in range(1, len(F) - 1):
    #            if F[i] == 0 and F[i - 1] != 0 and F[i + 1] != 0:
    #                F[i] = (F[i - 1] + F[i + 1]) / 2
    #        return F

    def SVF_mat(self, time_delay_ij):
        N_width = int(self.dict_param["N_width"].value)
        N_length = int(self.dict_param["N_length"].value)
        N_time = len(self.time)

        if self.dict_param["irikura_recipe_opt"].value == "NO":
            width = self.dict_param["width"].value
            large_M0 = self.dict_param["M0"].value
            surf_rupt = self.dict_param["surf_rupt"].value
            small_M0 = self.dict_param["gf_M0"].value
            small_SD = self.dict_param["gf_SD"].value
            large_SD = self.dict_param["SD"].value
            N_fault = N_width * N_length
            dict_svf = SVF_parameter(self.dict_param).workflow(
                width, surf_rupt, large_M0, small_M0, small_SD, large_SD, N_fault
            )
            SVF_array = self.SVF_calc(N_width, N_length, dict_svf, time_delay_ij)

        else:
            SVF_array = np.zeros((N_width, N_length, N_time))
            for i in range(N_width):
                for j in range(N_length):
                    if self.dict_param["fault_array_subtype"][i, j] == 0:
                        width = self.dict_param["bg_width"].value
                        large_M0 = self.dict_param["bg_M0"].value
                        large_SD = self.dict_param["bg_SD"].value
                        surf_rupt = self.dict_param["bg_surf"].value
                        small_M0 = self.dict_param["gf_M0"].value
                        small_SD = self.dict_param["gf_SD"].value
                        N_fault = self.dict_param["bg_Nlw"].value

                    elif self.dict_param["fault_array_subtype"][i, j] >= 1:
                        index = int(self.dict_param["fault_array_subtype"][i, j])
                        width = self.dict_param["asp_Ni_width"][index - 1]
                        large_M0 = self.dict_param["asp_Ni_M0"][index - 1]
                        large_SD = self.dict_param["asp_SD"].value
                        surf_rupt = self.dict_param["asp_Ni_surf"][index - 1]
                        small_M0 = self.dict_param["gf_M0"].value
                        small_SD = self.dict_param["gf_SD"].value
                        N_fault = self.dict_param["asp_Ni_Nlw"][index - 1]

                    dict_svf = SVF_parameter(self.dict_param).workflow(
                        width,
                        surf_rupt,
                        large_M0,
                        small_M0,
                        small_SD,
                        large_SD,
                        N_fault,
                    )
                    SVF_array[i, j, :] = self.SVF_calc(
                        1, 1, dict_svf, time_delay_ij[i : i + 1, j : j + 1]
                    )[0, 0, :]

        return SVF_array

    def SVF_calc(self, N_width, N_length, dict_param, time_delay_ij):
        # WITH CYTHON
        svf = Slip_Velocity_Function_c(
            self.time,
            int(N_width),
            int(N_length),
            int(dict_param["n_sum_k"].value),
            dict_param["time_delay_k"].value,
            int(dict_param["N_dislocation"].value),
            int(dict_param["n_periodicity"].value),
            time_delay_ij,
            multiprocessing.cpu_count(),
        )
        SVF_array = svf.run()

        ##       WITHOUT CYTHON
        #        SVF_array=np.zeros((N_width, N_length, N_time))
        #        func = partial(self.SVF_corrected, time=self.time, time_delay_ij=time_delay_ij)
        #        pool = multiprocessing.Pool(multiprocessing.cpu_count())
        #        index = [(i, j) for i in range(N_width) for j in range(N_length)]
        #        results = pool.map(func, index)
        #        pool.close()
        #        pool.join()
        #        for ij, res in enumerate(results):
        #             i = index[ij][0]
        #             j = index[ij][0]
        #             SVF_array[i, j, :] = res
        #
        #                #        for i in range(0, N_width):
        #                #            for j in range(0, N_length):
        #                #                SVF_array[i,j,:] = self.SVF_corrected(self.time, time_delay_ij[i,j])
        #
        #        self.SVF_array = SVF_array

        return SVF_array


#    def SVF_array_function(self, time_delay_ij):
#        N_width = int(self.dict_param["N_width"].value)
#        N_length = int(self.dict_param["N_length"].value)
#        N_time = len(self.time)
#
#
#        SVF_array=self.SVF_calc(N_width,
#                                N_length,
#                                self.dict_param,
#                                time_delay_ij)
#
#        return SVF_array


## Moment_Rate Option 1 : M_ij = m0_ij x F(t) --> FALSE
# class Moment_Rate_Function(Slip_Velocity_Function):
#
#    def __init__(self, dict_param, dict_station_name):
#
#        Slip_Velocity_Function.__init__(self, dict_param, dict_station_name)
#
#        self.SVF_array = self.SVF_mat(self.dict_station_name.time_rupt_ij)
#        self.moment_rate_subfaults()
#        self.moment_rate_total()
#
#
#
#
#    def moment_rate_subfaults(self):
#        N_width = int(self.dict_param["N_width"].value)
#        N_length = int(self.dict_param["N_length"].value)
#        N_time = len(self.time)
#
#        MR_array = np.zeros((N_width, N_length, N_time))
#
#        for i in range(0, N_width):
#            for j in range(0, N_length):
#
#                MR_array[i,j,:] = self.dict_param['gf_M0'].value * self.SVF_array[i, j,:]
#
#        self.MR_array = MR_array
#
#        return MR_array
#
#
#    def moment_rate_total(self):
#
#        MR = np.sum(self.MR_array, axis=(0, 1))
#        self.MR = MR
#
#        integral = np.trapz(MR, x=self.time)
#        print("Seismic Moment from moment rate",integral)
#
#        return MR


# Moment_Rate Option 2 : M_ij = m0_egf x (svf_egf * F(t))


class Moment_Rate_Function(Slip_Velocity_Function):
    def __init__(self, dict_param, dict_station_name):
        Slip_Velocity_Function.__init__(self, dict_param, dict_station_name)

        self.SVF_array = self.SVF_mat(self.dict_station_name.time_rupt_ij)
        self.moment_rate_subfaults()
        self.moment_rate_total()

    def moment_rate_subfaults(self):
        N_width = int(self.dict_param["N_width"].value)
        N_length = int(self.dict_param["N_length"].value)
        #        N_time = len(self.time)
        N_time = len(self.SVF_array[0, 0, :])  # + len(self.SVF_array[0, 0, :]) - 1

        MR_array = np.zeros((N_width, N_length, N_time))

        for i in range(0, N_width):
            for j in range(0, N_length):
                svf_fft, freq = fft(
                    self.SVF_array[i, j, :], self.dict_param["dt"].value, del_0=False
                )

                corner_freq = Corner_Freq(
                    self.dict_param["gf_M0"].value,
                    self.dict_param["gf_SD"].value,
                    self.dict_param["Vs"].value,
                )
                omega2_spectra = Omega2_Spectra(
                    self.dict_param["gf_M0"].value, corner_freq, freq
                )
                # omega2_spectra_abs = abs(omega2_spectra)
                # omega2_time = (
                #    np.fft.irfft(omega2_spectra, N_time) / self.dict_param["dt"].value
                # )
                # omega2_time = omega2_time[0 : len(self.SVF_array[i, j, :])]
                # plt.plot(omega2_time)
                # plt.show()

                # plt.plot(omega2_spectra)
                # plt.xscale("log")
                # plt.yscale("log")
                # plt.title("omega2spectra")
                # plt.show()
                ## Plot SVF for one subfault
                # plt.plot(self.SVF_array[i, j, :])
                # plt.title("Subfault Slip Velocity Correction Function Temp")
                # plt.show()
                # MR_fft, freq = fft(
                #    self.SVF_array[i, j, :], self.dict_param["dt"].value, del_0=False
                # )
                # MR_fft_abs = abs(MR_fft)
                # plt.plot(freq, MR_fft_abs)
                # plt.xscale("log")
                # plt.yscale("log")
                # plt.title("Subfault Slip Velocity Correction Function Spectra")
                # plt.show()
                # sys.exit()

                # MR_array[i, j, :] = np.convolve(
                #    self.SVF_array[i, j, :], omega2_time, mode="full"
                # ) * (self.dict_param["SD"].value / self.dict_param["gf_SD"].value)
                MR_array[i, j, :] = (
                    np.fft.irfft(svf_fft * omega2_spectra)[:N_time]
                    * (self.dict_param["SD"].value / self.dict_param["gf_SD"].value)
                    / self.dict_param["dt"].value
                )
                # MR_array[i, j, :] = fftconvolve(
                #    self.SVF_array[i, j, :], omega2_time, self.dict_param["dt"].value
                # ) * (self.dict_param["SD"].value / self.dict_param["gf_SD"].value)
        #                plt.plot(MR_array[i,j,:])
        #                plt.show()
        #
        #                MR_fft, freq = fft(MR_array[i,j,:], self.dict_param['dt'].value)
        #                MR_fft_abs = abs(MR_fft)
        #                plt.plot(freq, MR_fft_abs)
        #                plt.xscale('log')
        #                plt.yscale('log')
        #                plt.show()

        self.MR_array = MR_array

        return MR_array

    def moment_rate_total(self):
        MR = np.sum(self.MR_array, axis=(0, 1))
        self.MR = MR

        N_time = len(MR)
        time = np.arange(
            0,
            N_time * self.dict_param["dt"].value + self.dict_param["dt"].value,
            self.dict_param["dt"].value,
        )
        time = time[: len(MR)]
        integral = np.trapz(MR, x=time)
        print("Seismic Moment from moment rate", integral)
        ratio = float(integral) / float(self.dict_param["M0"].value)
        print("Ratio seismic moment", ratio)

        return MR
