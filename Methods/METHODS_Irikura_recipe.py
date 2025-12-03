#!/usr/bin/env python2
# -*- coding: utf-8 -*-

# Created in 2022 by Ludivine Saint-Mard


# ....................METHODS IRIKURA RECIPE
# ------------------------------------------------------------------------------
#
# This method allows to determine asperities and background parameters
# according to the Irikura recipe
#
# -------------------------------------------------------------------------------

import sys

import matplotlib.pyplot as plt
# Libraries
import numpy as np

from .METHODS_file_parameters import *
from .METHODS_source_parameters import *

# ------------------------------------------------------------------------ Functions


def A0_acceleration_level(M0):
    # Acceleration source spectral level
    # [M0] = Nm ; [A0] = Nm/s**2
    M0_Nm = M0 * (10**-7)
    A0 = 2.46 * (10**10) * ((M0_Nm * 10**7) ** (1 / 3))
    return A0


# ------------- Asperity stress drop
def asp_SD_from_A0_Madariaga1977(asp_surf_tot, A0, Vs, Vr):
    # [A_S] = km ; [A0] = Nm/s**2 ; [Vs] = [Vr] m/s ; [A_S] = m**2
    Vs = Vs * 10**3
    Vr = Vr * 10**3
    asp_surf_tot = asp_surf_tot * 10**6
    asp_SD_Pa = A0 / (4 * np.sqrt(np.pi) * Vs * Vr * np.sqrt(asp_surf_tot))
    asp_SD = asp_SD_Pa * 10 ** (-5)
    return asp_SD


def asp_SD_from_A0_Brune1970(asp_surf_tot, A0, Vs):
    # [A_S] = km ; [A0] = Nm/s**2 ; [Vs] = [Vr] m/s ; [A_S] = m**2
    Vs = Vs * 10**3
    asp_surf_tot = asp_surf_tot * 10**6
    asp_SD_Pa = A0 / (4 * np.sqrt(np.pi) * (Vs**2) * np.sqrt(asp_surf_tot))
    asp_SD = asp_SD_Pa * 10 ** (-5)
    return asp_SD


def asp_SD_from_ratio(SD, surf_rupt, asp_surf_tot):
    asp_SD = SD * (surf_rupt / asp_surf_tot)
    return asp_SD


# ------------- Asperity seismic Moment


def asp_M0(surf_rupt, asp_surf_tot, M0):
    asp_M0 = 2 * M0 * (asp_surf_tot / surf_rupt)
    return asp_M0


# ------------- Asperity Displacement


def asp_displacement(disp, asp_disp_ratio):
    asp_disp = asp_disp_ratio * disp
    return asp_disp


def sum_gamma_4disp(asp_Ni_Req, asp_Req, N_asp):
    gamma = [0] * int((N_asp))
    sum_gamma = 0
    for i in range(int(N_asp)):
        gamma[i] = asp_Ni_Req[i] / asp_Req
        sum_gamma += gamma[i] ** 3
    return sum_gamma


def asp_Ni_displacement(asp_disp, asp_Ni_Req, asp_Req, sum_gamma):
    gamma = asp_Ni_Req / asp_Req
    asp_Ni_disp = asp_disp * (gamma / sum_gamma)
    return asp_Ni_disp


# ------------- Asperity Surface


def asp_surf_from_A0_Madariaga1977(Vs, M0, surf_rupt, A0):
    # Total asperity surface [A0] = Nm/s**2 ; [M0] = Nm ; [Vs] = km/s ; [surf_rupt] = km**2
    M0_Nm = M0 * 10**-7
    asp_surf = (((7 * (np.pi**2) * Vs**2) / 4) ** 2) * (
        (M0_Nm**2) / (surf_rupt * (A0**2))
    )
    return asp_surf


def asp_surf_from_A0_Brune1970(Vs, Vr, M0, surf_rupt, A0):
    # Total asperity surface [A0] = Nm/s**2 ; [M0] = Nm ; [Vs] = [Vr] km/s ; [surf_rupt] = km**2
    M0_Nm = M0 * 10**-7
    asp_surf = (((7 * (np.pi**2) * Vs * Vr) / 4) ** 2) * (
        (M0_Nm**2) / (surf_rupt * (A0**2))
    )
    return asp_surf


def asp_surf_from_ratio_Somerville1999(asp_surf_ratio, surf_rupt):
    asp_surf = (asp_surf_ratio / 100) * surf_rupt
    return asp_surf


def asp_Ni(asp_surf_ratio, asp_surf):
    asp_Ni = (asp_surf_ratio / 100) * asp_surf
    return asp_Ni


# ------------- Background Stress drop
def background_SD_single(asp_surf, bg_surf, asp_SD, bg_disp, asp_disp):
    asp_width = np.sqrt(asp_surf)
    bg_width = np.sqrt(bg_surf)
    bg_SD = ((bg_disp / bg_width) / (asp_disp / asp_width)) * asp_SD  # bar
    return bg_SD


def background_SD_multiple(
    bg_M0, bg_surf, asp_Req, asp_Ni_Req, asp_disp, asp_SD, mu, N_asp, bg_disp
):
    bg_width = np.sqrt(bg_surf)
    sum_gamma = 0
    for i in range(int(N_asp)):
        sum_gamma += (asp_Ni_Req[i] / asp_Req) ** 3
    bg_SD = (
        (bg_disp / bg_width)
        * (np.sqrt(np.pi) / asp_disp)
        * asp_Req
        * sum_gamma
        * asp_SD
    )
    return bg_SD


# ------------------------------------------------------------------------ Class
class IR_recipe(Source_param):
    def __init__(self, dict_param):
        self.dict_param = dict_param
        self.asp_geometry()
        self.asp_location()
        self.asp_parameters()
        self.background_parameters()

        N_width = int(self.dict_param["N_width"].value)
        N_length = int(self.dict_param["N_length"].value)

        # Fault_array_param configuration
        fault_array_subtype = self.dict_param["fault_array_subtype"].value
        disp_array = self.dict_param["disp_array"].value
        for i in range(0, N_width):
            for j in range(0, N_length):
                if fault_array_subtype[i, j] == 0:
                    disp_array[i, j] = self.dict_param["bg_ij_disp"].value
                elif fault_array_subtype[i, j] == 1:
                    disp_array[i, j] = self.dict_param["asp_ij_Ni_disp"][0]
                elif fault_array_subtype[i, j] == 2:
                    disp_array[i, j] = self.dict_param["asp_ij_Ni_disp"][1]
                elif fault_array_subtype[i, j] == 3:
                    disp_array[i, j] = self.dict_param["asp_ij_Ni_disp"][2]
        self.replace("disp_array", disp_array, "None")

    def asp_geometry(self):
        """
        This function assess geometry of asperities such as surface and number of subfaults.
        Returns parameters array with ith components corresponds to the ith asperity.

        Args:
            N_asp (int) : number of asperity
            asp_surf_opt (string) : option to choose the methodology to assess asperity surface
            asp_surf_SR (float): amount of asperity surface compared to rupture surface when methodology SR is selected, in %
            asp_surf_A0 (string): option to choose the methodology to assess asperity surface when methodology A0 is selected
            asp_surf_ratio (float array) : surface ratio of ith asperity with total asperity surface
            asp_shape (string array (N_asp)) : defines the geometry of ith asperity (rectangular or square)


        Returns:
            asp_surf (float) : total asperity surface, in km²
            asp_Req (float) : total asperity equivalent radius, in km
            asp_Ni_surf (float array (N_asp)) : ith asperity surface, in km²
            asp_Ni_Req (float array (N_asp)) : ith asperity equivalent radius, in km
            asp_Ni_length (float array (N_asp)) : ith asperity length, in km
            asp_Ni_width (float array (N_asp)) : ith asperity width, in km
        """

        asp_Ni_surf = [0] * int(self.dict_param["N_asp"].value)
        asp_Ni_Req = [0] * int(self.dict_param["N_asp"].value)
        asp_Ni_length = [0] * int(self.dict_param["N_asp"].value)
        asp_Ni_width = [0] * int(self.dict_param["N_asp"].value)

        if self.dict_param["asp_surf_opt"].value == "SURFACE RATIO":
            asp_surf = asp_surf_from_ratio_Somerville1999(
                self.dict_param["asp_surf_SR"].value, self.dict_param["surf_rupt"].value
            )

        elif self.dict_param["asp_surf_opt"].value == "A0":
            if self.dict_param["asp_surf_A0"].value == "MADARIAGA":
                asp_surf = asp_surf_from_A0_Madariaga1977(
                    self.dict_param["Vs"].value,
                    self.dict_param["M0"].value,
                    self.dict_param["surf_rupt"].value,
                    self.dict_param["A0"].value,
                )

            elif self.dict_param["asp_surf_A0"].value == "BRUNE":
                asp_surf = asp_surf_from_A0_Madariaga1977(
                    self.dict_param["Vs"].value,
                    self.dict_param["Vr"].value,
                    self.dict_param["M0"].value,
                    self.dict_param["surf_rupt"].value,
                    self.dict_param["A0"].value,
                )

        self.replace("asp_surf", asp_surf, "km²")

        asp_Req = equivalent_radius(self.dict_param["asp_surf"].value)
        self.replace("asp_Req", asp_Req, "km")

        # Asperity_ij surface asp_Ni_surf
        for k in range(0, int(self.dict_param["N_asp"].value)):
            asp_Ni_surf[k] = asp_Ni(
                self.dict_param["asp_surf_ratio"][k], self.dict_param["asp_surf"].value
            )
            asp_Ni_Req[k] = np.sqrt(asp_Ni_surf[k] / np.pi)

            if self.dict_param["asp_shape"][k] == "RECTANGULAR_LENGTH":
                asp_Ni_length[k] = np.sqrt(asp_Ni_surf[k] * 2)
                asp_Ni_width[k] = np.sqrt(asp_Ni_surf[k] / 2)

            elif self.dict_param["asp_shape"][k] == "RECTANGULAR_WIDTH":
                asp_Ni_length[k] = np.sqrt(asp_Ni_surf[k] / 2)
                asp_Ni_width[k] = np.sqrt(asp_Ni_surf[k] * 2)

            elif self.dict_param["asp_shape"][k] == "SQUARE":
                asp_Ni_length[k] = np.sqrt(asp_Ni_surf[k])
                asp_Ni_width[k] = np.sqrt(asp_Ni_surf[k])

        self.replace("asp_Ni_surf", asp_Ni_surf, "km²")
        self.replace("asp_Ni_Req", asp_Ni_Req, "km")
        self.replace("asp_Ni_length", asp_Ni_length, "km")
        self.replace("asp_Ni_width", asp_Ni_width, "km")

        return

    def asp_location(self):
        """
        This function assess location of asperities over the fault within identifying which
        subfaults are assigned to the ith asperity. Returns parameters array with ith components
        corresponds to the ith asperity.

        Args:
            N_asp (int) : number of asperity
            asp_column (float or int array (N_asp)) : horizontal location of asperity within the fault, in km or column id
            asp_line (float or int array (N_asp)) : vertical location of asperity within the fault, in km or line id


        Returns:
            asp_Ni_line (int array (N_asp)) : vertical location of ith asperity within the fault array, line id
            asp_Ni_column (int array (N_asp)) : horizontal location of ith asperity within the fault array, column id
            asp_Ni_Nl (int array (N_asp)) : number of subfaults in length for ith asperity
            asp_Ni_Nw (int array (N_asp)) : number of subfaults in width for ith asperity
            asp_Ni_Nlw (int array (N_asp)) : number of subfaults for ith asperity
            asp_Nlw (int) : total subfaults associated with asperity
            fault_array_subtype (float array(Nl, Nw, type)) : array with subfaults identifying the
            subfault type. Type: 0=background, ith=ith asperity.

        """

        asp_Ni_line = [0] * int(self.dict_param["N_asp"].value)
        asp_Ni_column = [0] * int(self.dict_param["N_asp"].value)
        asp_Ni_Nl = [0] * int(self.dict_param["N_asp"].value)
        asp_Ni_Nw = [0] * int(self.dict_param["N_asp"].value)
        asp_Ni_width = [0] * int(self.dict_param["N_asp"].value)
        asp_Ni_Nlw = [0] * int(self.dict_param["N_asp"].value)

        asp_Nlw = 0

        fault_array_subtype = self.dict_param["fault_array_subtype"].value

        for k in range(0, int(self.dict_param["N_asp"].value)):
            if (
                self.dict_param["asp_column"].unity == "km"
                and self.dict_param["asp_line"].unity == "km"
            ):
                asp_Ni_line[k] = int(
                    self.dict_param["asp_line"][k] / self.dict_param["gf_width"].value
                )
                asp_Ni_column[k] = int(
                    self.dict_param["asp_column"][k]
                    / self.dict_param["gf_length"].value
                )

            elif (
                self.dict_param["asp_column"].unity == "j"
                and self.dict_param["asp_line"].unity == "i"
            ):
                asp_Ni_line[k] = self.dict_param["asp_line"][k] - 1
                asp_Ni_column[k] = self.dict_param["asp_column"][k] - 1

            else:
                print("Unity for asperity column and line should be same km or i/j")
                sys.exit()

            asp_Ni_Nl[k] = int(
                np.around(
                    self.dict_param["asp_Ni_length"][k]
                    / self.dict_param["gf_length"].value
                )
            )
            asp_Ni_Nw[k] = int(
                np.around(
                    self.dict_param["asp_Ni_width"][k]
                    / self.dict_param["gf_width"].value
                )
            )
            asp_Ni_width[k] = asp_Ni_Nw[k] * self.dict_param["gf_width"].value
            asp_Ni_Nlw[k] = asp_Ni_Nl[k] * asp_Ni_Nw[k]
            asp_Nlw += asp_Ni_Nlw[k]

            al = self.dict_param["N_length"].value - (asp_Ni_Nl[k] + asp_Ni_column[k])
            aw = self.dict_param["N_width"].value - (asp_Ni_Nw[k] + asp_Ni_line[k])
            if al <= 0:
                asp_Ni_column[k] = asp_Ni_column[k] + al
            if aw <= 0:
                asp_Ni_line[k] = asp_Ni_line[k] + aw

            for i in range(0, int(asp_Ni_Nw[k])):
                for j in range(0, int(asp_Ni_Nl[k])):
                    fault_array_subtype[
                        int(asp_Ni_line[k]) + i, int(asp_Ni_column[k]) + j
                    ] = (k + 1)

        self.replace("asp_Ni_line", asp_Ni_line, "i")
        self.replace("asp_Ni_column", asp_Ni_column, "j")
        self.replace("asp_Ni_Nl", asp_Ni_Nl, "Nj")
        self.replace("asp_Ni_Nw", asp_Ni_Nw, "Ni")
        self.replace("asp_Ni_width", asp_Ni_width, "km")
        self.replace("asp_Ni_Nlw", asp_Ni_Nlw, "Ni")
        self.replace("asp_Nlw", asp_Nlw, "Ni")
        self.replace("fault_array_subtype", fault_array_subtype, "None")

        return

    def asp_parameters(self):
        """
        This function assess source parameters for total asperities and each asperity such as
        seismic moment, stress drop, displacement.
        Uses functions from METHODS_source_parameters.
        Returns parameters array with ith components corresponds to the ith asperity.

        Args:
            asp_disp_ratio (float) : ratio of total asperity displacement with rupture displacement

        Returns:
            asp_disp (float) : total asperity displacement (km)
            asp_M0 (float) : total asperity seismic moment (dyn.cm)
            asp_SD (float) : asperity stress drop (bar)
            asp_Ni_disp (float array (N_asp)) : ith asperity displacement (km)
            asp_Ni_M0 (float array (N_asp)) : ith asperity seismic moment (dyn.cm)
            asp_ij_Ni_disp (float array (N_asp)) : ith asperity subfault displacement (km)
            asp_ij_Ni_M0 (float array (N_asp)) : ith asperity subfault seismic moment (dyn.cm)
            asp_Ni_Tr (float array (N_asp)): ith asperity rise time (sec)
            asp_Ni_Nd (int array (N_asp)) : ith asperity number of dislocation

        """

        # Parameters for total asperity
        asp_disp = asp_displacement(
            self.dict_param["disp"].value, self.dict_param["asp_disp_ratio"].value
        )
        self.replace("asp_disp", asp_disp, "km")

        asp_M0 = M0_from_Aki1966(
            self.dict_param["mu"].value,
            self.dict_param["asp_disp"].value,
            self.dict_param["asp_surf"].value,
        )
        self.replace("asp_M0", asp_M0, "dyne.cm")

        asp_SD = asp_SD_from_ratio(
            self.dict_param["SD"].value,
            self.dict_param["surf_rupt"].value,
            self.dict_param["asp_surf"].value,
        )
        self.replace("asp_SD", asp_SD, "bar")

        # Parameters for each asperity
        asp_Ni_disp = [0] * int(self.dict_param["N_asp"].value)
        asp_Ni_M0 = [0] * int(self.dict_param["N_asp"].value)
        asp_Ni_Nd = [0] * int(self.dict_param["N_asp"].value)
        asp_Ni_Tr = [0] * int(self.dict_param["N_asp"].value)

        # Parameters for each asperity subfault
        asp_ij_Ni_disp = [0] * int(self.dict_param["N_asp"].value)
        asp_ij_Ni_M0 = [0] * int(self.dict_param["N_asp"].value)

        sum_gamma = sum_gamma_4disp(
            self.dict_param["asp_Ni_Req"],
            self.dict_param["asp_Req"].value,
            self.dict_param["N_asp"].value,
        )

        for k in range(0, int(self.dict_param["N_asp"].value)):
            asp_Ni_disp[k] = asp_Ni_displacement(
                self.dict_param["asp_disp"].value,
                self.dict_param["asp_Ni_Req"][k],
                self.dict_param["asp_Req"].value,
                sum_gamma,
            )

            asp_Ni_M0[k] = M0_from_Aki1966(
                self.dict_param["mu"].value,
                asp_Ni_disp[k],
                self.dict_param["asp_Ni_surf"][k],
            )

            asp_ij_Ni_M0[k] = asp_Ni_M0[k] / self.dict_param["asp_Ni_Nlw"][k]

            asp_ij_Ni_disp[k] = disp_from_Aki1966(
                self.dict_param["mu"].value,
                asp_ij_Ni_M0[k],
                self.dict_param["gf_surf_rupt"].value,
            )

            asp_Ni_Nd[k] = int(
                np.around(
                    Dislocation_Number(
                        self.dict_param["gf_M0"].value,
                        asp_Ni_M0[k],
                        self.dict_param["gf_SD"].value,
                        self.dict_param["asp_SD"].value,
                        self.dict_param["asp_Ni_Nlw"].value[k],
                    )
                )
            )

            # Asperity rise time
            if self.dict_param["rise_time_opt"].value == "HERP 2008":
                asp_Ni_Tr[k] = rise_time_fromHERP2008(
                    self.dict_param["asp_Ni_width"].value[k],
                    self.dict_param["Vr"].value,
                    self.dict_param["rise_time_alpha"].value,
                )

            elif self.dict_param["rise_time_opt"].value == "SOMERVILLE ET AL 1999":
                asp_Ni_Tr[k] = rise_time_fromSOMERVILLE1999(asp_Ni_M0[k])

            elif self.dict_param["rise_time_opt"].value == "GELLER 1976":
                asp_Ni_Tr[k] = rise_time_fromGELLER1976(
                    self.dict_param["asp_Ni_surf"].value[k], self.dict_param["Vs"].value
                )

            elif self.dict_param["rise_time_opt"].value == "CHARACTERISTIC":
                asp_Ni_Tr[k] = rise_time_fromSOMERVILLE1999(asp_Ni_M0[k])

        self.replace("asp_Ni_Tr", asp_Ni_Tr, "sec")
        self.replace("asp_Ni_disp", asp_Ni_disp, "km")
        self.replace("asp_Ni_M0", asp_Ni_M0, "dyne.cm")
        self.replace("asp_Ni_Nd", asp_Ni_Nd, "Nd")
        self.replace("asp_ij_Ni_M0", asp_ij_Ni_disp, "dyne.cm")
        self.replace("asp_ij_Ni_disp", asp_ij_Ni_disp, "km")

        return

    def background_parameters(self):
        """
        This function assess source parameters for background such as
        seismic moment, stress drop, displacement.
        Uses functions from METHODS_source_parameters.

        Args:

        Returns:
            bg_surf (float) : background surface (km²)
            bg_width (float) : background width (km)
            bg_M0 (float) : background seismic moment (dyn.cm)
            bg_disp (float) : background displacement (km)
            bg_SD (float) : background stress drop (bar)
            bg_Nlw (int) : background subfaults number
            bg_ij_M0 (float) : background subfault seismic moment (dyn.cm)
            bg_ij_disp (float) : background subfault displacement (km)
            bg_Nd (int) : background displacement number
            bg_Tr (float) : background rise time (sec)

        """

        bg_surf = self.dict_param["surf_rupt"].value - self.dict_param["asp_surf"].value
        self.replace("bg_surf", bg_surf, "km²")

        bg_width = np.sqrt(
            self.dict_param["bg_surf"].value
            / self.dict_param["length_width_ratio"].value
        )
        self.replace("bg_width", bg_width, "km")

        bg_M0 = self.dict_param["M0"].value - self.dict_param["asp_M0"].value
        self.replace("bg_M0", bg_M0, "dyne.cm")

        bg_disp = disp_from_Aki1966(
            self.dict_param["mu"].value,
            self.dict_param["bg_M0"].value,
            self.dict_param["bg_surf"].value,
        )
        self.replace("bg_disp", bg_disp, "km")

        if self.dict_param["N_asp"].value == 1:
            bg_SD = background_SD_single(
                self.dict_param["asp_surf"].value,
                self.dict_param["bg_surf"].value,
                self.dict_param["asp_SD"].value,
                self.dict_param["bg_disp"].value,
                self.dict_param["asp_disp"].value,
            )

        elif self.dict_param["N_asp"].value > 1:
            bg_SD = background_SD_multiple(
                self.dict_param["bg_M0"].value,
                self.dict_param["bg_surf"].value,
                self.dict_param["asp_Req"].value,
                self.dict_param["asp_Ni_Req"].value,
                self.dict_param["asp_disp"].value,
                self.dict_param["asp_SD"].value,
                self.dict_param["mu"].value,
                self.dict_param["N_asp"].value,
                self.dict_param["bg_disp"].value,
            )

        self.replace("bg_SD", bg_SD, "bar")

        bg_Nlw = (
            self.dict_param["N_length"].value * self.dict_param["N_width"].value
        ) - np.sum(self.dict_param["asp_Nlw"].value)
        self.replace("bg_Nlw", bg_Nlw, "Ni")

        bg_ij_M0 = self.dict_param["bg_M0"].value / self.dict_param["bg_Nlw"].value
        self.replace("bg_ij_M0", bg_ij_M0, "dyne.cm")

        bg_ij_disp = disp_from_Aki1966(
            self.dict_param["mu"].value, bg_ij_M0, self.dict_param["gf_surf_rupt"].value
        )
        self.replace("bg_ij_disp", bg_ij_disp, "km")

        bg_Nd = int(
            Dislocation_Number(
                self.dict_param["gf_M0"].value,
                self.dict_param["bg_M0"].value,
                self.dict_param["gf_SD"].value,
                self.dict_param["bg_SD"].value,
                self.dict_param["bg_Nlw"].value,
            )
        )
        self.replace("bg_Nd", bg_Nd, "Nd")

        # Background rise time
        if self.dict_param["rise_time_opt"].value == "HERP 2008":
            bg_Tr = rise_time_fromHERP2008(
                self.dict_param["bg_width"].value,
                self.dict_param["Vr"].value,
                self.dict_param["rise_time_alpha"].value,
            )

        elif self.dict_param["rise_time_opt"].value == "SOMERVILLE ET AL 1999":
            bg_Tr = rise_time_fromSOMERVILLE1999(bg_M0)

        elif self.dict_param["rise_time_opt"].value == "GELLER 1976":
            bg_Tr = rise_time_fromGELLER1976(
                self.dict_param["bg_surf"].value, self.dict_param["Vs"].value
            )

        elif self.dict_param["rise_time_opt"].value == "CHARACTERISTIC":
            bg_Tr = rise_time_fromSOMERVILLE1999(bg_M0)

        self.replace("bg_Tr", bg_Tr, "sec")

        return


def plot_fault_array_subtype(dict_param):
    x = np.linspace(
        0, int(dict_param["length"].value), int(dict_param["N_length"].value)
    )
    y = np.linspace(0, int(dict_param["width"].value), int(dict_param["N_width"].value))

    for i in range(0, int(dict_param["N_width"].value)):
        for j in range(0, int(dict_param["N_length"].value)):
            if dict_param["fault_array_subtype"][i, j] == 0:
                plt.scatter(x[j], y[i], color="black", label="Background subfaults")
            elif dict_param["fault_array_subtype"][i, j] == 1:
                plt.scatter(x[j], y[i], color="red", label="Asperity 1")
            elif dict_param["fault_array_subtype"][i, j] == 2:
                plt.scatter(x[j], y[i], color="orange", label="Asperity 2")
            elif dict_param["fault_array_subtype"][i, j] == 3:
                plt.scatter(x[j], y[i], color="yellow", label="Asperity 3")

    plt.axis([min(x), max(x), max(y), min(y)])
    plt.xlabel("Length along strike direction (km)")
    plt.ylabel("Width along dip direction (km)")
    plt.title("Fault_array_subtype")

    plt.show()

    return


# def plot_fault_array_dsip(dict_param):
#
#    color=['black', 'orange', 'red']
#
##    x = np.linspace(0, int(dict_param['length'].value), int(dict_param['N_length'].value))
##    y = np.linspace(0, int(dict_param['width'].value), int(dict_param['N_width'].value))
#
#    fig, ax = plt.plot()
#    c = ax.pcolor(self.dict_param['dispa_array'].value)
#    plt.pcolor(self.dict_param['disp_array'].value, label='Background subfaults')
#
#
#    plt.axis([min(x),max(x),max(y),min(y)])
#    plt.xlabel('Length along strike direction (km)')
#    plt.ylabel('Width along dip direction (km)')
#    plt.title('Displacement over the fault')
#
#    plt.show()
#
#    return
