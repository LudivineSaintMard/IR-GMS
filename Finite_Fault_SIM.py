# -----------------------------------------------------------------------------
# ..........STRONG GROUND MOTION - IRKURA RECIPE...............................
# -----------------------------------------------------------------------------

# Developed by Ludivine Saint-Mard


import math
import os
import sys

import matplotlib.pyplot as plt

# Import libraries
import numpy as np
from scipy import signal

from Methods import *
from Process import *

# ------------------------------------------------- Input files
# Files for extended fault parameters
parameters_file_name = "Parameter_file_TEIL/FF_parameter.csv"
# Files for stations parameters
station_file_name = "Parameter_file_TEIL/Station_parameter.csv"
# ------------------------------------------------- Input files


# Get parameters from parameters file
dict_param = getting_parameter_sismo(parameters_file_name)
dict_station = getting_station(station_file_name)


# Define all finite faults source parameters (M0, Mw, surf_rupt, length, width, surf_Req, SD)
flowchart = Source_param(dict_param)
flowchart.flowchart()
dict_param = flowchart.dict_param

print("FINITE FAULT PARAMETERS")
print(
    dict_param["M0"],
    dict_param["Mw"],
    dict_param["surf_rupt"],
    dict_param["length"],
    dict_param["width"],
    dict_param["surf_Req"],
    dict_param["SD"],
    dict_param["disp"],
    dict_param["Tr"],
)


# Define Greens function parameters (M0, Mw, surf_rupt, length, width, surf_Req, SD, Nl, Nw, Nd)
gf_parameter = GF_parameter(dict_param)
dict_param.update(gf_parameter.dict_param)

print("GREENS FUNCTION PARAMETERS")
print(
    dict_param["gf_M0"],
    dict_param["gf_Mw"],
    dict_param["gf_surf_rupt"],
    dict_param["gf_length"],
    dict_param["gf_width"],
    dict_param["gf_surf_Req"],
    dict_param["gf_SD"],
    dict_param["N_length"],
    dict_param["N_width"],
    dict_param["N_dislocation"],
)


# Define fault hypocenter location
hyp_loc = Hypocenter_location(dict_param)
dict_param = hyp_loc.dict_param

print("HYPOCENTER INFORMATIONS")
print(
    dict_param["hyp_line"],
    dict_param["hyp_column"],
    dict_param["hyp_length"],
    dict_param["hyp_width"],
)


# Define asperities and background parameters
if dict_param["irikura_recipe_opt"].value == "YES":
    IR_param = IR_recipe(dict_param)
    dict_param = IR_param.dict_param

    print("IRIKURA RECIPE PARAMETERS")
    print(
        dict_param["asp_surf"],
        dict_param["asp_SD"],
        dict_param["asp_M0"],
        dict_param["asp_disp"],
        dict_param["asp_Ni_surf"],
        dict_param["asp_Ni_M0"],
        dict_param["asp_Ni_disp"],
        dict_param["asp_Ni_Tr"],
        dict_param["asp_Ni_Nlw"],
        dict_param["asp_Ni_Nd"],
        dict_param["bg_surf"],
        dict_param["bg_SD"],
        dict_param["bg_M0"],
        dict_param["bg_disp"],
        dict_param["bg_Tr"],
        dict_param["bg_Nlw"],
        dict_param["bg_Nd"],
    )

    # Plot subfaults type
#    plot_fault_array_subtype(dict_param)


# For each station, calcul distances, GF corrections, SVF, and compute total acceleration
for name in dict_station:
    print("STATION " + name)

    # Getting station parameters
    dict_station[name].getting_egf_acc()

    # Define distance parameters
    distance = Distance(dict_param, dict_station[name])

    print("DISTANCE PARAMETERS")
    print(dict_station[name].R_hyp, dict_station[name].R_epi)

    #    # EGF corrections
    egf = EGF_correction(dict_param, dict_station[name])

    # Strong ground motion Time vector
    dict_station[name].time = np.arange(
        0,
        dict_station[name].egf_time[-1] + dict_station[name].dt,
        dict_param["dt"].value,
    )

    ##        # Plot GF corrected for subfault (0,0) compared to original GF
    #    plt.plot(dict_station[name].time  , dict_station[name].egf_NS, label='GF_original')
    #    plt.plot(dict_station[name].time  , dict_station[name].EGFacc_ij_NS[0,0,:], label='GF_corrected')
    #    plt.legend()
    #    plt.title('GF correction')
    #    plt.show()

    #    # SVF and MR functions
    class_MR = Moment_Rate_Function(dict_param, dict_station[name])

    svf = class_MR.SVF_array

    #    for i in range(svf.shape[0]):
    #        for j in range(svf.shape[1]):
    #            plt.plot(svf[i,j,:])
    #            plt.title("Subfault SVF temp")
    #            plt.show()
    #            sys.exit()

    #    svf_tot = np.sum(svf, axis=(0,1))
    #    plt.plot(svf_tot)
    #    plt.title('Total SVF temp')
    #    plt.show()
    #    MR_fft, freq = fft(svf_tot, dict_param['dt'].value)
    #    MR_fft_abs = abs(MR_fft)
    #    plt.plot(freq, MR_fft_abs)
    #    plt.xscale('log')
    #    plt.yscale('log')
    #    plt.title('Total SVF freq')
    #    plt.show()
    #

    N_time = len(class_MR.MR)
    time = np.arange(
        0,
        N_time * dict_param["dt"].value + dict_param["dt"].value,
        dict_param["dt"].value,
    )
    time = time[:N_time]
    plt.plot(time, class_MR.MR)
    plt.title("Total Moment rate temp")
    plt.show()

    MR_fft, freq = fft(class_MR.MR, dict_param["dt"].value, del_0=False)
    MR_fft_abs = abs(MR_fft)
    corner_freq = Corner_Freq(
        dict_param["M0"].value, dict_param["SD"].value, dict_param["Vs"].value
    )
    omega2_spectra = Omega2_Spectra(dict_param["M0"].value, corner_freq, freq)

    plt.plot(freq, MR_fft_abs)
    plt.plot(freq, omega2_spectra)
    plt.xscale("log")
    plt.yscale("log")
    plt.title("Total Moment rate spectra vs. Brune spectra")
    plt.show()

    #    plt.plot(class_MR.time, class_MR.MR)
    #    plt.show()
    #
    #    MR_fft, freq = fft(class_MR.MR, dict_param['dt'].value)
    #    MR_fft_abs = abs(MR_fft)
    #    corner_freq = Corner_Freq(dict_param['M0'].value, dict_param['SD'].value, dict_param['Vs'].value)
    #    omega2_spectra = Omega2_Spectra(dict_param['M0'].value, corner_freq, freq)
    #
    #
    #    plt.plot(freq, MR_fft_abs)
    #    plt.plot(freq, omega2_spectra)
    #    plt.xscale('log')
    #    plt.yscale('log')
    #    plt.title('Moment rate spectra vs. Brune spectra')
    #    plt.show()

    #
    #    MR_TXT = np.array([ class_MR.time, class_MR.MR]).transpose()
    #    np.savetxt('MR.txt', MR_TXT, delimiter="    ")

    # sys.exit()
    #

    # Compute total acceleration
    if dict_param["sum_mode"].value == "NORMAL":
        acc = get_acc_conv(dict_param, dict_station[name])

    elif dict_param["sum_mode"].value == "FRACTAL":
        acc = get_acc_conv(dict_param, dict_station[name], mode="fractal")

    # plt.plot(dict_station[name].time, acc[:, 0], color="black")

    acc_time = np.arange(
        0,
        len(acc[:, 0]) * dict_param["dt"].value + dict_param["dt"].value,
        dict_param["dt"].value,
    )
    acc_time = acc_time[: len(acc[:, 0])]

    # Correction of high-frequency filter
    acc = corr_fmax(dict_param, acc_time, acc)
    # plt.plot(dict_station[name].time, acc[:, 0], color="blue")

    # Correction of low-frequency
    acc = Butterworth_filter(acc, dict_param["dt"].value, f_cut=1, btype="highpass")

    ACC_TXT = np.array([acc_time, acc[:, 0], acc[:, 1], acc[:, 2]]).transpose()
    np.savetxt("TARGET_ACCELERATION.txt", ACC_TXT, delimiter="    ")

    plt.plot(acc_time, acc[:, 2], color="red")
    plt.title("TARGET ACCELERATION")
    plt.show()

    ACC_fft, freq = fft(acc[:, 2], dict_param["dt"].value)
    ACC_fft = abs(ACC_fft)

    plt.plot(freq, ACC_fft)
    plt.xscale("log")
    plt.yscale("log")
    plt.title("ACC FFT")
    plt.show()

    # __________________________________________________________

    # acc = get_acc_conv(dict_param, dict_station[name])
    # acc_time = np.arange(
    #    0,
    #    len(acc[:, 0]) * dict_param["dt"].value + dict_param["dt"].value,
    #    dict_param["dt"].value,
    # )
    # acc_time = acc_time[: len(acc[:, 0])]
    # acc = corr_fmax(dict_param, acc_time, acc)
    # acc = Butterworth_filter(acc, dict_param["dt"].value, f_cut=1, btype="highpass")
    # ACC_fft, freq = fft(acc[:, 0], dict_param["dt"].value)
    # ACC_fft = abs(ACC_fft)
    # plt.plot(freq, ACC_fft)

    # acc = get_acc_conv(dict_param, dict_station[name], mode="fractal")
    # acc_time = np.arange(
    #    0,
    #    len(acc[:, 0]) * dict_param["dt"].value + dict_param["dt"].value,
    #    dict_param["dt"].value,
    # )
    # acc_time = acc_time[: len(acc[:, 0])]
    # acc = corr_fmax(dict_param, acc_time, acc)
    # acc = Butterworth_filter(acc, dict_param["dt"].value, f_cut=1, btype="highpass")
    # ACC_fft, freq = fft(acc[:, 0], dict_param["dt"].value)
    # ACC_fft = abs(ACC_fft)
    # plt.plot(freq, ACC_fft)
    # plt.xscale("log")
    # plt.yscale("log")
    # plt.title("ACC FFT")
    # plt.show()

    sys.exit()
