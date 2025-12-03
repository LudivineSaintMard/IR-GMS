# -----------------------------------------------------------------------------
# ..........STRONG GROUND MOTION - IRKURA RECIPE...............................
# -----------------------------------------------------------------------------

# Developed by Ludivine Saint-Mard

import argparse
import os
import random

import matplotlib.pyplot as plt
# Import libraries
import numpy as np
from tqdm import tqdm

from Methods import *
from Process import *


def main(
    dict_param,
    dict_station,
    plot=False,
):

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

        # EGF corrections
        egf = EGF_correction(dict_param, dict_station[name])

        # Strong ground motion Time vector
        dict_station[name].time = np.arange(
            0,
            dict_station[name].egf_time[-1] + dict_station[name].dt,
            dict_param["dt"].value,
        )

        #        # Plot GF corrected for subfault (0,0) compared to original GF
        if plot:
            plt.plot(
                dict_station[name].time, dict_station[name].egf_NS, label="GF_original"
            )
            plt.plot(
                dict_station[name].time,
                dict_station[name].EGFacc_ij_NS[0, 0, :],
                label="GF_corrected",
            )
            plt.legend()
            plt.title("GF correction")
            plt.show()

        #    # SVF and MR functions
        class_MR = Moment_Rate_Function(dict_param, dict_station[name])
        #    svf=class_MR.SVF_array
        #    for i in range(svf.shape[0]):
        #        for j in range(svf.shape[1]):
        #            plt.plot(svf[i,j,:])
        #            plt.show()
        N_time = len(class_MR.MR)
        time_MR = np.arange(
            0,
            N_time * dict_param["dt"].value + dict_param["dt"].value,
            dict_param["dt"].value,
        )
        time_MR = time_MR[:N_time]

        if plot:

            plt.plot(time_MR, class_MR.MR)
            plt.show()

            MR_fft, freq = fft(class_MR.MR, dict_param["dt"].value)
            MR_fft_abs = abs(MR_fft)
            corner_freq = Corner_Freq(
                dict_param["M0"].value, dict_param["SD"].value, dict_param["Vs"].value
            )
            omega2_spectra = Omega2_Spectra(dict_param["M0"].value, corner_freq, freq)

            plt.plot(freq, MR_fft_abs)
            plt.plot(freq, omega2_spectra)
            plt.xscale("log")
            plt.yscale("log")
            plt.title("Moment rate spectra vs. Brune spectra")
            plt.show()

            # MR_TXT = np.array([ class_MR.time, class_MR.MR]).transpose()
            # np.savetxt('MR.txt', MR_TXT, delimiter="    ")

        #    # Compute total acceleration
        if dict_param["sum_mode"].value == "NORMAL":
            acc = get_acc_conv(dict_param, dict_station[name])

        elif dict_param["sum_mode"].value == "FRACTAL":
            acc = get_acc_conv(dict_param, dict_station[name], mode="fractal")
        #
        #    plt.plot(dict_station[name].time,acc[:,0], color='black')

        acc_time = np.arange(
            0,
            len(acc[:, 0]) * dict_param["dt"].value + dict_param["dt"].value,
            dict_param["dt"].value,
        )
        acc_time = acc_time[: len(acc[:, 0])]

        # Correction of high-frequency filter
        acc = corr_fmax(dict_param, acc_time, acc)
        if plot:
            plt.plot(dict_station[name].time, acc[:, 0], color="blue")

        # Correction of low-frequency
        acc = Butterworth_filter(acc, dict_param["dt"].value, f_cut=1, btype="highpass")

        # ACC_TXT = np.array([ acc_time, acc[:,0], acc[:,1], acc[:,2]]).transpose()
        # np.savetxt('TARGET_ACCELERATION.txt', ACC_TXT, delimiter="    ")
        if plot:
            plt.plot(acc_time, acc[:, 0], color="red")
            plt.title("TARGET ACCELERATION")
            plt.show()

            ACC_fft, freq = fft(acc[:, 0], dict_param["dt"].value)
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
        # if plot:
        #    plt.plot(freq, ACC_fft)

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
        # if plot:
        #    plt.plot(freq, ACC_fft)
        #    plt.xscale("log")
        #    plt.yscale("log")
        #    plt.title("ACC FFT")
        #    plt.show()

        return (
            np.array([time_MR, class_MR.MR]).transpose(),
            np.array([acc_time, acc[:, 0], acc[:, 1], acc[:, 2]]).transpose(),
        )


def get_ratio(n):
    if n == 1:
        ratio = [100]
    else:
        ratio = []
        max = 100 - n
        for i in range(n - 1):
            ratio += [random.randint(1, max)]
            max = 100 - (sum(ratio) + (n - (i + 1)))
        ratio += [100 - sum(ratio)]
    return ratio


def get_shape(n, shape_values=["RECTANGULAR_LENGTH", "RECTANGULAR_WIDTH", "SQUARE"]):
    shape = []
    for i in range(n):
        shape += [random.choice(shape_values)]
    return shape


def get_size(n, ratio, shape,dict_param):

    if dict_param['asp_surf_opt'].value == 'SURFACE RATIO':
        asp_surf = asp_surf_from_ratio_Somerville1999(dict_param['asp_surf_SR'].value,
                                                      dict_param['surf_rupt'].value)

        
    elif dict_param['asp_surf_opt'].value == 'A0':
        
        if dict_param['asp_surf_A0'].value == 'MADARIAGA':
            asp_surf = asp_surf_from_A0_Madariaga1977(dict_param['Vs'].value,
                        dict_param['M0'].value, dict_param['surf_rupt'].value,
                        dict_param['A0'].value)

            
        elif dict_param['asp_surf_A0'].value == 'BRUNE':
            asp_surf = asp_surf_from_A0_Madariaga1977(dict_param['Vs'].value,
                        dict_param['Vr'].value, dict_param['M0'].value,
                        dict_param['surf_rupt'].value, dict_param['A0'].value)
    else:
        asp_surf=dict_param['asp_surf'].value
        
    asp_length = [None] * n
    asp_width = [None] * n
    for k in range(n):
        asp_Ni_surf = asp_Ni(ratio[k], asp_surf)
        if shape[k] == "RECTANGULAR_LENGTH":
            asp_length[k] = np.sqrt(asp_Ni_surf * 2)
            asp_width[k] = np.sqrt(asp_Ni_surf/2)
        elif shape[k] == "RECTANGULAR_WIDTH":
            asp_length[k] = np.sqrt(asp_Ni_surf / 2)
            asp_width[k] = np.sqrt(asp_Ni_surf * 2)
        elif shape[k] == "SQUARE":
            asp_length[k] = np.sqrt(asp_Ni_surf)
            asp_width[k] = np.sqrt(asp_Ni_surf)
    return asp_length, asp_width


def get_position(asp_length, asp_width, fault_length, fault_width):
    length = random.uniform(0, fault_length - asp_length)
    width = random.uniform(0, fault_width - asp_width)
    return length, width


if __name__ == "__main__":
    path_base = os.path.dirname(os.path.abspath(__file__))
    path_results = os.path.join(path_base, "Résultats")
    p = argparse.ArgumentParser(description="")
    # ------------------------------------------------- Input files
    # Files for extended fault parameters
    parameters_file_name = "Parameter_file_MDF/FF_parameter.csv"
    # Files for stations parameters
    station_file_name = "Parameter_file_MDF/Station_parameter.csv"
    # ------------------------------------------------- Input files
    p.add_argument(
        "-p", "--parameters", type=str, default=parameters_file_name, help=""
    )
    p.add_argument("-s", "--station", type=str, default=station_file_name, help="")
    p.add_argument(
        "-n",
        "--num",
        type=int,
        default=1,
        help="Number of simulation, if more than 1, use random values",
    )
    p.add_argument("--plot", action="store_true", help="enable plot")
    p.add_argument("-o", "--output", type=str, default=path_results, help="enable plot")
    args = p.parse_args()

    # Get parameters from parameters file

    dict_param_origin = getting_parameter_sismo(args.parameters)
    dict_station_origin = getting_station(args.station)
    if not os.path.exists(args.output):
        os.mkdir(args.output)

    for i in tqdm(range(args.num)):
        dict_param=dict_param_origin.copy()
        dict_station=dict_station_origin.copy()
        
        flowchart = Source_param(dict_param)
        flowchart.flowchart()
        if i > 0:
            N_asp = random.randint(1, 3)
            asp_disp_ratio = random.randint(10, 30) / 10
            ratio = get_ratio(N_asp)
            shape = get_shape(N_asp)
            size = get_size(N_asp, ratio, shape,flowchart.dict_param)
            for j in range(N_asp):
                length, width = get_position(
                    size[0][j],
                    size[1][j],
                    dict_param["length"].value,
                    dict_param["width"].value,
                )
                dict_param["asp_column"].value[j]=length
                dict_param["asp_line"].value[j]=width
                dict_param["asp_surf_ratio"].value[j]=ratio[j]
                dict_param["asp_shape"].value[j]= shape[j]
            dict_param['N_asp'].value=N_asp
            dict_param['asp_disp_ratio'].value=asp_disp_ratio

        MR, ACC = main(
            dict_param,
            dict_station,
            plot=args.plot,
        )

        np.savetxt(
            os.path.join(args.output, "MR_" + str(i) + ".txt"), MR, delimiter="\t"
        )
        np.savetxt(
            os.path.join(args.output, "TARGET_ACCELERATION_" + str(i) + ".txt"),
            ACC,
            delimiter="\t",
        )
