# Created in 2022 by Ludivine Saint-Mard


# ....................METHODS EGF CORRECTION
# ------------------------------------------------------------------------------
#
# This method class allows to correct EGF accelerations
#
# -------------------------------------------------------------------------------

import matplotlib.pyplot as plt
import numpy as np
from Process import *
from scipy import signal

from .METHODS_file_parameters import *


class EGF_correction:
    def __init__(self, dict_param, dict_station_name):
        """
        This class applies correction on GF acceleration for stress drop, anelastic attenuation, geometrical attenuation...
        for each subfault.

        Args:
            dict_param (dictionary) : dictionary for source parameters
            dict_station_name (dictionary) : dictionary for station parameters

        Returns:
            egf_time (list) : list of times
            EGFacc_ij_NS (array (N_l, N_w, len(egf_time))) : Corrected EGF for each subfault on NS component
            EGFacc_ij_EW (array (N_l, N_w, len(egf_time))) : Corrected EGF for each subfault on EW component
            EGFacc_ij_Z (array (N_l, N_w, len(egf_time))) : Corrected EGF for each subfault on Z component

        """

        self.dict_param = dict_param
        self.dict_station_name = dict_station_name

        # Fill EGF data with 0 to maximal large event duration
        egf_time, NS, EW, Z = self.fill_zero(
            self.dict_station_name.egf_time,
            self.dict_station_name.egf_NS,
            self.dict_station_name.egf_EW,
            self.dict_station_name.egf_Z,
        )
        egf_dt = self.dict_station_name.dt

        #        # Signal/Noise filter
        #        NS=Butterworth_filter(NS, egf_dt, f_cut=1, btype='highpass')
        #        EW=Butterworth_filter(EW, egf_dt, f_cut=1, btype='highpass')
        #        Z=Butterworth_filter(Z, egf_dt, f_cut=1, btype='highpass')

        # Definition of time vector
        time = np.arange(0, egf_time[-1] + egf_dt, self.dict_param["dt"].value)

        #        plt.plot(egf_time, NS)

        if self.dict_station_name.dt != self.dict_param["dt"].value:
            # Adapt EGF dt according to target dt
            print(
                "EGF time sampling is different from target time sampling. The EGF data will be modified to have same\
                  data sampling as target but this methodology should be revised. We advise to use for target the same\
                  data sampling as EGF"
            )
            NS = self.data_sampling(
                egf_dt, egf_time, self.dict_param["dt"].value, time, NS
            )
            EW = self.data_sampling(
                egf_dt, egf_time, self.dict_param["dt"].value, time, EW
            )
            Z = self.data_sampling(
                egf_dt, egf_time, self.dict_param["dt"].value, time, Z
            )

        self.dict_station_name.egf_time = egf_time
        self.dict_station_name.egf_NS = NS
        self.dict_station_name.egf_EW = EW
        self.dict_station_name.egf_Z = Z

        N_width = int(self.dict_param["N_width"].value)
        N_length = int(self.dict_param["N_length"].value)
        len_time = len(time)

        EGFacc_ij_NS = np.ones((N_width, N_length, len_time)) * NS
        EGFacc_ij_EW = np.ones((N_width, N_length, len_time)) * EW
        EGFacc_ij_Z = np.ones((N_width, N_length, len_time)) * Z

        # Correction of stress drop
        self.corr_stressdrop(EGFacc_ij_NS)
        self.corr_stressdrop(EGFacc_ij_EW)
        self.corr_stressdrop(EGFacc_ij_Z)

        # Correction of geometrical spreading
        self.corr_geometrical_spreading(EGFacc_ij_NS)
        self.corr_geometrical_spreading(EGFacc_ij_EW)
        self.corr_geometrical_spreading(EGFacc_ij_Z)

        # Correction of anelastic attenuation
        self.corr_att_anelastic(EGFacc_ij_NS, len_time)
        self.corr_att_anelastic(EGFacc_ij_EW, len_time)
        self.corr_att_anelastic(EGFacc_ij_Z, len_time)
        #
        #        plt.plot(time, EGFacc_ij_NS[0,0,:])
        #        plt.show()
        #        sys.exit()

        self.EGFacc_ij_NS = EGFacc_ij_NS
        self.EGFacc_ij_EW = EGFacc_ij_EW
        self.EGFacc_ij_Z = EGFacc_ij_Z

        self.dict_station_name.EGFacc_ij_NS = self.EGFacc_ij_NS
        self.dict_station_name.EGFacc_ij_EW = self.EGFacc_ij_EW
        self.dict_station_name.EGFacc_ij_Z = self.EGFacc_ij_Z

    def fill_zero(self, egf_time, egf_NS, egf_EW, egf_Z):
        """
        This function adapt duration of EGF data with duration of large event
        """

        # Calcul of data number in strong ground motion duration depending on egf time sampling
        length = (self.dict_station_name.GM_duration // self.dict_station_name.dt) + 1

        # New EGF data with song ground motion duration (data filled with 0)
        egf_time = np.arange(
            0,
            egf_time[-1] + length * self.dict_station_name.dt,
            self.dict_station_name.dt,
        )
        NS = np.zeros(egf_time.size)
        NS[0 : egf_NS.size] = egf_NS
        EW = np.zeros(egf_time.size)
        EW[0 : egf_EW.size] = egf_EW
        Z = np.zeros(egf_time.size)
        Z[0 : egf_Z.size] = egf_Z

        return egf_time, NS, EW, Z

    def data_sampling(self, egf_dt, egf_time, dt, time, acc_comp):
        acc_comp_target_dt = np.zeros((len(time)))

        if dt > egf_dt:
            ratio_dt = dt / egf_dt

            if int(ratio_dt) == ratio_dt:
                ratio_dt = int(ratio_dt)

                for k in range(0, len(time)):
                    t = ratio_dt * k

                    acc_comp_target_dt[k] = acc_comp[t]

        return acc_comp_target_dt

    def corr_stressdrop(self, acc_ij_comp):
        N_width = int(self.dict_param["N_width"].value)
        N_length = int(self.dict_param["N_length"].value)

        for i in range(0, N_width):
            for j in range(0, N_length):
                if self.dict_param["irikura_recipe_opt"].value == "YES":
                    if self.dict_param["fault_array_subtype"][i, j] == 0:
                        SD_subfault = self.dict_param["bg_SD"].value
                    else:
                        SD_subfault = self.dict_param["asp_SD"].value

                    C_SD = SD_subfault / self.dict_param["gf_SD"].value
                    acc_ij_comp[i, j, :] = acc_ij_comp[i, j, :] * C_SD

                elif self.dict_param["irikura_recipe_opt"].value == "NO":
                    C_SD = self.dict_param["SD"].value / self.dict_param["gf_SD"].value
                    acc_ij_comp[i, j, :] = acc_ij_comp[i, j, :] * C_SD

                else:
                    print("The irikura_recipe_opt syntax must be YES or NO")

        return acc_ij_comp

    def corr_geometrical_spreading(self, acc_ij_comp):
        N_width = int(self.dict_param["N_width"].value)
        N_length = int(self.dict_param["N_length"].value)

        for i in range(0, N_width):
            for j in range(0, N_length):
                C_gs = (
                    self.dict_station_name.R_hyp
                    / self.dict_station_name.R_sub2sta[i, j]
                ) ** self.dict_param["att_geom"].value
                acc_ij_comp[i, j, :] = acc_ij_comp[i, j, :] * C_gs

        return acc_ij_comp

    def corr_att_anelastic(self, acc_ij_comp, len_time):
        N_width = int(self.dict_param["N_width"].value)
        N_length = int(self.dict_param["N_length"].value)

        for i in range(0, N_width):
            for j in range(0, N_length):
                EGF_FAS, rangef_EGF = fft(
                    acc_ij_comp[i, j, :],
                    self.dict_param["dt"].value,
                )

                for f in range(len(rangef_EGF)):
                    if f == 0:
                        C_aa = 0
                    else:
                        C_aa = np.exp(
                            (
                                -np.pi
                                * rangef_EGF[f]
                                * (
                                    self.dict_station_name.R_sub2sta[i, j]
                                    - self.dict_station_name.R_hyp_gf
                                )
                            )
                            / (
                                self.dict_param["att_ane_Q0"].value
                                * (
                                    rangef_EGF[f]
                                    ** self.dict_param["att_ane_Qexp"].value
                                )
                                * self.dict_param["Vs"].value
                            )
                        )
                    EGF_FAS[f] = EGF_FAS[f] * C_aa

                EGF_adj = np.fft.irfft(EGF_FAS) / self.dict_param["dt"].value

                #                plt.plot(EGF_adj)
                #                plt.show()

                acc_ij_comp[i, j, :] = EGF_adj[0:len_time]

        return acc_ij_comp


def HighFrequencyFilter_fmax(f_max, order, fr_range):
    HFF_fmax = (1.0 + (fr_range / f_max) ** (2 * order)) ** (-1 / 2)

    return HFF_fmax


def corr_fmax(dict_param, time, acc):
    len_time = len(time)
    npw2 = int(2.0 ** (np.ceil(np.log10(2 * len_time) / np.log10(2.0))))
    frequency_range = np.fft.rfftfreq(npw2, dict_param["dt"].value)

    for i in range(0, 3):
        FAS = np.fft.rfft(acc[:, i], npw2) * dict_param["dt"].value

        HFF_egf = HighFrequencyFilter_fmax(
            dict_param["gf_HF_Fmax"].value,
            dict_param["gf_HF_slope"].value,
            frequency_range,
        )
        HFF_target = HighFrequencyFilter_fmax(
            dict_param["HF_Fmax"].value, dict_param["HF_slope"].value, frequency_range
        )

        FAS_corr = FAS * (HFF_target / HFF_egf)

        acc_corr = np.fft.irfft(FAS_corr) / dict_param["dt"].value
        acc_corr = acc_corr[0:len_time]

        acc[:, i] = acc_corr

    return acc


def Butterworth_filter(acc, dt, f_cut, btype="highpass"):
    df = 1 / dt
    nyq = df / 2
    b, a = signal.butter(10, f_cut / nyq, btype, output="ba")

    for i in range(0, 3):
        acc[:, i] = signal.filtfilt(b, a, acc[:, i])

    return acc
