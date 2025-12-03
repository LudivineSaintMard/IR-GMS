#!/usr/bin/env python2
# -*- coding: utf-8 -*-
"""
Created on Sat Sep 17 13:31:36 2022

@author: c37279
"""
import multiprocessing
import sys
import time
from functools import partial

import matplotlib.pyplot as plt
import numpy as np
from scipy import signal

from .METHODS_source_parameters import (Dislocation_Number, GF_parameter,
                                        N_periodicity, Source_param,
                                        SVF_parameter, rise_time_calcul,
                                        time_delay_dislocation)
from .METHODS_SVF import Slip_Velocity_Function

# ....................METHODS CONVOLUTION
# ------------------------------------------------------------------------------
#
# This method gives slip velocity functions
#
# -------------------------------------------------------------------------------


def get_acc_conv(dict_param, dict_station_name, svf=None, mode="normal"):
    if mode == "normal":
        if svf is None:
            svf = Slip_Velocity_Function(dict_param, dict_station_name)

            SVF_array = svf.SVF_mat(dict_station_name.time_delay_ij)
        else:
            SVF_array = svf

        convolution = Convolution(dict_param, dict_station_name, SVF_array)

        # Creation of accelation array
        acc = np.zeros((dict_station_name.time.size * 2 - 1, 3))
        # acc = np.zeros((dict_station_name.time.size, 3))

        acc[:, 0] = convolution.f(0)
        for j in range(3):
            acc[:, j] = convolution.f(j)

    #        acc=acc[0:dict_station_name.time.size, :]

    else:
        if dict_param["irikura_recipe_opt"] == "NO":
            N_l = dict_param["N_length"].value
            N_w = dict_param["N_width"].value
            fractal = Fractal(dict_param, dict_station_name, N_l, N_w, 0, 0)
            acc = fractal.run()

        else:
            acc = np.zeros((len(dict_station_name.time), 3))

            # Background Acceleration
            N_l = dict_param["N_length"].value
            N_w = dict_param["N_width"].value
            fractal = Fractal(dict_param, dict_station_name, N_l, N_w, 0, 0)
            acc_bg = fractal.run(K=0)
            acc += acc_bg

            #            plt.plot(acc_bg[:,0])
            #            plt.title('BACKGROUND')
            #            plt.show()

            #             Asperity Acceleration
            for n in range(0, int(dict_param["N_asp"].value)):
                N_l = dict_param["asp_Ni_Nl"][n]
                N_w = dict_param["asp_Ni_Nw"][n]
                i_asp = dict_param["asp_Ni_line"][n]
                j_asp = dict_param["asp_Ni_column"][n]
                fractal = Fractal(dict_param, dict_station_name, N_l, N_w, i_asp, j_asp)
                acc_asp = fractal.run(K=n + 1)

                acc += acc_asp

    #                plt.plot(acc_asp)
    #                plt.title('ASPERITY')
    #                plt.show()

    return acc


class Convolution:
    def __init__(self, dict_param, dict_station_name, svf_array):
        self.dict_param = dict_param
        self.dict_station_name = dict_station_name
        self.NL = int(self.dict_param["N_length"].value)
        self.NW = int(self.dict_param["N_width"].value)
        self.svf_array = svf_array
        self.dt = dict_param["dt"].value

    def convolve(self, ij, svf_array, acc_egf):
        i = ij[0]
        j = ij[1]
        return np.convolve(svf_array[i, j, :], acc_egf[i, j, :], mode="full") * self.dt

    def func(self, compo):
        if compo == "NS":
            acc_egf = self.dict_station_name.EGFacc_ij_NS
        elif compo == "EW":
            acc_egf = self.dict_station_name.EGFacc_ij_EW
        elif compo == "Z":
            acc_egf = self.dict_station_name.EGFacc_ij_Z
        else:
            print("badcompo")
        s = np.zeros(self.dict_station_name.time.size * 2 - 1)
        # s = np.zeros(self.dict_station_name.time.size)

        for i in range(self.NW):
            for j in range(self.NL):
                s += (
                    np.convolve(self.svf_array[i, j, :], acc_egf[i, j, :], mode="full")
                    * self.dt
                )
                # s += fftconvolve(
                #    self.svf_array[i, j, :],
                #    acc_egf[i, j, :],
                #    self.dict_param["dt"].value,
                # )
        return s

    def ns(self):
        return self.func("NS")

    def ew(self):
        return self.func("EW")

    def z(self):
        return self.func("Z")

    def f(self, index):
        if index == 0:
            return self.ns()
        elif index == 1:
            return self.ew()
        elif index == 2:
            return self.z()
        else:
            print("badcompo")


class Fractal:
    def __init__(self, dict_param, dict_station_name, Nl, Nw, i_0=0, j_0=0):
        self.dict_param = dict_param
        self.dict_station_name = dict_station_name
        self.NL = int(Nl)
        self.NW = int(Nw)
        self.i_0 = int(i_0)
        self.j_0 = int(j_0)

    def run(self, K):
        # ****************************************** Init parameters
        Dfl, reste_l = set_df(self.NL)
        Dfw, reste_w = set_df(self.NW)
        counterl = Counter(Dfl)
        counterw = Counter(Dfw)
        #        print(self.NL, self.NW, reste_l, reste_w)

        # Number of loop
        counter = max(counterl, counterw)

        # Number of small-subfaults in an intermediate-subfault
        if counterl != counter:
            Dfl = np.concatenate((Dfl, np.array([1] * (counter - counterl), dtype="i")))
        if counterw != counter:
            Dfw = np.concatenate((Dfw, np.array([1] * (counter - counterw), dtype="i")))

        # Total number of small-subfaults
        Nl_list = Num_list(self.NL, Dfl, counter, reste_l)
        Nw_list = Num_list(self.NW, Dfw, counter, reste_w)
        Dfl_n = Df_n_matrix(Dfl, Nl_list, counter, reste_l)
        Dfw_n = Df_n_matrix(Dfw, Nw_list, counter, reste_w)

        # Parameters from dictionnary
        N_A = self.dict_param["N_asp"].value
        F_array = self.dict_param["fault_array_subtype"].value
        len_time = len(self.dict_station_name.time)
        ACC_ij = np.zeros((self.NW, self.NL, len_time, 3))

        ACC_ij[:, :, :, 0] = self.dict_station_name.EGFacc_ij_NS[
            self.i_0 : self.i_0 + self.NW, self.j_0 : self.j_0 + self.NL, :
        ]
        ACC_ij[:, :, :, 1] = self.dict_station_name.EGFacc_ij_EW[
            self.i_0 : self.i_0 + self.NW, self.j_0 : self.j_0 + self.NL, :
        ]
        ACC_ij[:, :, :, 2] = self.dict_station_name.EGFacc_ij_Z[
            self.i_0 : self.i_0 + self.NW, self.j_0 : self.j_0 + self.NL, :
        ]

        # Initialisation of array for subfaults parameters in an intermediate faults
        # There are the parameters of intermediate faults from previous stage
        # In first step these parameters are parameters from green function
        M0_n_1_list = np.zeros((Nw_list[0], Nl_list[0]))
        S_n_1_list = np.zeros((Nw_list[0], Nl_list[0]))

        for i in range(0, self.NW):
            for j in range(0, self.NL):
                if F_array[i, j] == 0:
                    M0_n_1_list[i, j] = (
                        M0_n_1_list[i, j] + self.dict_param["gf_M0"].value
                    )
                    S_n_1_list[i, j] = (
                        S_n_1_list[i, j] + self.dict_param["gf_surf_rupt"].value
                    )

        w_n_1_list = np.zeros((Nw_list[0])) + self.dict_param["gf_width"].value
        l_n_1_list = np.zeros((Nl_list[0])) + self.dict_param["gf_length"].value

        # ************************************************************************* START
        dict_param_fractal = self.dict_param.copy()
        time_delay_ij_ = self.dict_station_name.time_delay_ij.copy()
        acc_ns = self.dict_station_name.EGFacc_ij_NS.copy()
        acc_ew = self.dict_station_name.EGFacc_ij_EW.copy()
        acc_z = self.dict_station_name.EGFacc_ij_Z.copy()
        for n in range(0, counter):  # Fractal step
            # Initialisation of array for intermediate fault
            # There are Nw_list[n+1]*Nl_list[n+1] intermediate faults in large fault
            A_fract = np.zeros((Nw_list[n + 1], Nl_list[n + 1], len_time, 3))
            M0_n_list = np.zeros((Nw_list[n + 1], Nl_list[n + 1]))
            S_n_list = np.zeros((Nw_list[n + 1], Nl_list[n + 1]))
            w_n_list = np.zeros((Nw_list[n + 1]))
            l_n_list = np.zeros((Nl_list[n + 1]))

            if K == 0:
                M0 = self.dict_param["bg_M0"].value
                S = self.dict_param["bg_surf"].value
                SD = self.dict_param["bg_SD"].value
            elif K == 1:
                M0 = self.dict_param["asp_Ni_M0"][0]
                S = self.dict_param["asp_Ni_surf"][0]
                SD = self.dict_param["asp_SD"].value
            elif K == 2:
                M0 = self.dict_param["asp_Ni_M0"][1]
                S = self.dict_param["asp_Ni_surf"][1]
                SD = self.dict_param["asp_SD"].value
            elif K == 3:
                M0 = self.dict_param["asp_Ni_M0"][2]
                S = self.dict_param["asp_Ni_surf"][2]
                SD = self.dict_param["asp_SD"].value
            else:
                M0 = self.dict_param["asp_Ni_M0"][K - 1]
                S = self.dict_param["asp_Ni_surf"][K - 1]
                SD = self.dict_param["asp_SD"].value

            if n == 0:
                time_delay_ij = time_delay_ij_[
                    self.i_0 : self.i_0 + self.NW, self.j_0 : self.j_0 + self.NL
                ]
                self.dict_station_name.time_delay_ij = time_delay_ij
                source_param = Source_param(dict_param_fractal)
                source_param.replace("SD", SD, None)

            else:
                time_delay_ij = np.zeros((Nw_list[n], Nl_list[n]))
                self.dict_station_name.time_delay_ij = time_delay_ij
                source_param = Source_param(dict_param_fractal)
                source_param.replace("SD", 1, None)

            source_param.replace("N_width", Nw_list[n], None)
            source_param.replace("N_length", Nl_list[n], None)

            # Calcul of parameters for Nth intermediate subfault
            for k in range(0, Nw_list[n + 1]):
                for l in range(0, Nl_list[n + 1]):
                    # Calcul of intermediate surface S_n
                    if K == 0 and N_A != 0:
                        # If the matrice is background and there are asperities,
                        # the intermediate fault can have holes where subfault is an asperity
                        # during the first stage. These holes are not considered in the calcul.

                        # Initialisation of surface
                        S_n = 0

                        # Summation of subfault surfaces inside one intermediate fault
                        for i in range(Dfw_n[k, n, 1], Dfw_n[k + 1, n, 1]):
                            for j in range(Dfl_n[l, n, 1], Dfl_n[l + 1, n, 1]):
                                S_n += S_n_1_list[i, j]

                    else:
                        # If the matrice is asperity or BG in FFS, the matrice has no holes
                        if n == 0:
                            n_subfaults = Dfl_n[l + 1, n, 0] * Dfw_n[k + 1, n, 0]
                            S_n = n_subfaults * self.dict_param["gf_surf_rupt"].value
                        else:
                            S_n = np.sum(
                                S_n_1_list[
                                    Dfw_n[k, n, 1] : Dfw_n[k + 1, n, 1],
                                    Dfl_n[l, n, 1] : Dfl_n[l + 1, n, 1],
                                ]
                            )
                    # Stocking value of intermediate surface
                    S_n_list[k, l] = S_n

                    # Calcul of intermediate width w_n
                    w_n = 0
                    for i in range(Dfw_n[k, n, 1], Dfw_n[k + 1, n, 1]):
                        w_n += w_n_1_list[i]

                    w_n_list[k] = w_n

                    # Calcul of intermediate seismic moment M0_n
                    # The seismic moment of nième intermediate subfault is proportional to its surface
                    M0_n = M0 * (S_n / S)
                    M0_n_list[k, l] = M0_n
                    source_param.replace("M0", M0_n, None)

                    # if all the surface is a hole, then skip calcul and continue the loop
                    if S_n == 0:
                        continue

                    # Acceleration array of the (k,l)th intermediate subfault
                    a_t_ij = np.zeros((len_time, 3))

                    for i in range(Dfw_n[k, n, 1], Dfw_n[k + 1, n, 1]):
                        for j in range(Dfl_n[l, n, 1], Dfl_n[l + 1, n, 1]):
                            m0 = M0_n_1_list[i, j]

                            if m0 == 0:
                                continue

                            # Calcul of SVF parameters
                            large_M0 = M0_n * (S_n_1_list[i, j] / S_n)
                            N_fault = 1

                            if (
                                n == 0
                            ):  # take account for stress drop ratio on first step only
                                large_SD = SD
                                surf_rupt = self.dict_param["gf_surf_rupt"].value
                                small_M0 = self.dict_param["gf_M0"].value
                                small_SD = self.dict_param["gf_SD"].value
                                width = self.dict_param["gf_width"].value

                            else:
                                large_SD = 1
                                surf_rupt = S_n_1_list[i, j]
                                small_M0 = m0
                                small_SD = 1
                                width = w_n_list[k]
                            source_param.replace("N_width", 1, None)
                            source_param.replace("N_length", 1, None)
                            dict_param_fractal.update(source_param.dict_param)
                            self.dict_station_name.time_delay_ij = time_delay_ij[
                                i : i + 1, j : j + 1
                            ]
                            self.dict_station_name.EGFacc_ij_NS = ACC_ij[
                                i : i + 1, j : j + 1, :, 0
                            ]
                            self.dict_station_name.EGFacc_ij_EW = ACC_ij[
                                i : i + 1, j : j + 1, :, 1
                            ]
                            self.dict_station_name.EGFacc_ij_Z = ACC_ij[
                                i : i + 1, j : j + 1, :, 2
                            ]

                            dict_svf = SVF_parameter(dict_param_fractal).workflow(
                                width,
                                surf_rupt,
                                large_M0,
                                small_M0,
                                small_SD,
                                large_SD,
                                N_fault,
                            )
                            svf = Slip_Velocity_Function(
                                dict_svf, self.dict_station_name
                            )
                            SVF_array = svf.SVF_calc(
                                1, 1, dict_svf, time_delay_ij[i : i + 1, j : j + 1]
                            )

                            acc_temp = get_acc_conv(
                                dict_param_fractal,
                                self.dict_station_name,
                                svf=SVF_array,
                            )
                            a_t_ij += acc_temp[:len_time, :]

                    print(
                        n,
                        k,
                        l,
                        i,
                        j,
                        dict_svf["n_sum_k"].value,
                        dict_svf["N_dislocation"].value,
                        dict_svf["n_periodicity"].value,
                        S_n,
                        M0_n,
                        dict_svf["Tr"].value,
                        max(abs(a_t_ij[:, 0])),
                    )

                    A_fract[k, l, :, :] = a_t_ij

            # Preparation of parameters for next loop
            M0_n_1_list = M0_n_list
            S_n_1_list = S_n_list
            ACC_ij = A_fract

            w_n_1_list = w_n_list
            l_n_1_list = l_n_list

        A = ACC_ij[0, 0, :, :]
        self.dict_station_name.time_delay_ij = time_delay_ij_
        self.dict_station_name.EGFacc_ij_NS = acc_ns
        self.dict_station_name.EGFacc_ij_EW = acc_ew
        self.dict_station_name.EGFacc_ij_Z = acc_z

        return A


def primeFactors(n):
    list_pF = np.zeros(int(np.sqrt(n)) + 1, dtype="i")
    k = 0
    while n % 2 == 0:
        list_pF[k] = 2
        k = k + 1
        n = n / 2

    for i in range(3, int(np.sqrt(n)) + 1, 2):
        while n % i == 0:
            list_pF[k] = i
            k = k + 1
            n = n / i

    if n > 2:
        list_pF[k] = n
        k = k + 1

    return list_pF[0:k]


def check_dfmax(Df, Df_max):
    k = 0
    len_df = Df.size
    for k in range(0, len_df):
        if Df[k] > Df_max:
            return k
    else:
        return -1


def set_df(N, Df_max=5):
    reste = 0
    k = 0

    while k != -1:
        N_rest = N - reste
        Df_list = primeFactors(N_rest)
        k = check_dfmax(Df_list, Df_max)
        reste += 1
    return (Df_list, reste - 1)


def Num_set(N, Df, N_list, counter):
    N_div = N
    k = 0
    for i in range(0, counter):
        df = Df[i + k]
        N_div = N_div / df
        N_list[i] = N_div

    return N_list


def Num_list(N, Df, counter, reste):
    N_list = np.zeros(counter + 1, dtype="i")
    N_list[0] = N  #
    N_list[1 : counter + 1] = Num_set(N - reste, Df, N_list[1 : counter + 1], counter)

    return N_list


def Df_n_matrix(Df, N_list, counter, reste):
    last = False
    i0 = 0
    Df_n = np.zeros((N_list[1] + 1, counter, 2), dtype="i")
    for i in range(counter):
        for j in range(N_list[i + 1] + 1):
            Df_n[j, i, 0] = Df[i + i0]
            Df_n[j, i, 1] = Df[i + i0] * j
        if reste > 0 and i == 0:
            ###            last=False
            Df_n[j, i, 0] += reste
            Df_n[j, i, 1] += reste

    return Df_n


def Counter(Df):
    count = 0
    for df in Df:
        if df == -1:
            continue
        else:
            count += 1

    return count
