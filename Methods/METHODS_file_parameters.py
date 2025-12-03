#!/usr/bin/env python2
# -*- coding: utf-8 -*-


# Created in 2022 by Ludivine Saint-Mard


# ....................METHODS PARAMETER FILES
# ------------------------------------------------------------------------------
#
# This method class allows to access and convert parameters file
#
# -------------------------------------------------------------------------------


import csv

import matplotlib.pyplot as plt

# Libraries
import numpy as np

# from itertools import zip_longest


class UnityConversion:
    """
    This class convert parameters from one unity to another
    """

    def dd2rad(self, value):
        value = float(value * (np.pi / 180))
        return value

    def str2float(self, value):

        try:
            if type(value) == list:
                value = [
                    float(v.replace(",", ".")) if isinstance(v, str) else float(v)
                    for v in value
                ]
            else:
                value = float(value)
        except (ValueError, TypeError):
            pass
        return value

    def km2m(self, value):
        value = value * 10**3
        return value

    def m2km(self, value):
        value = value * 10**-3
        return value

    def bar2pa(self, value):
        value = value * 10**-5
        return value

    def pa2bar(self, value):
        value = value * 10**5
        return value

    def dyncm2nm(self, value):
        value = value * 10**-7
        return value

    def nm2dyncm(self, value):
        value = value * 10**7
        return value


# Opening and reading of the file associated to seismology parameters
class Parameter_Sismo(UnityConversion):
    """
    This class opens and reads FF_parameter.csv, then create dictionary containing all data.
    Dictionary key corresponds to code_name column, then gives access to the value and unity.

    Returns:
        dict_param (dictionary)
    """

    def __init__(
        self, parameter="PARAMETER", value="VALUE", unity="UNITY", code_name="CODE_NAME"
    ):

        self.name = parameter
        self.value = self.str2float(value)
        self.unity = unity
        self.code_name = code_name

        # Converts decimal angle to radian angle
        if unity == "DD":
            self.value = self.dd2rad(self.value)
            self.unity = "rad"

    def __repr__(self):
        """
        for print function
        """
        return (
            self.name
            + " "
            + self.code_name
            + " "
            + str(self.value)
            + " "
            + str(self.unity)
            + "\n"
        )

    def __getitem__(self, i):
        return self.value[i]


def getting_parameter_sismo(parameters_sismo_file_name):
    """
    open and reads FF_parameter.csv
    """

    dict_param = {}
    with open(parameters_sismo_file_name, "r") as f:
        data = csv.reader(f, delimiter=",")
        asp = {"column": [], "line": [], "surf_ratio": [], "shape": []}
        for line in data:
            if "#" in line[0]:
                continue

            try:
                key = line[3]
                key_split = key.split("_")
                if (
                    len(key_split) > 1
                    and key_split[0] == "asp"
                    and "_".join(key_split[2:]) in asp
                ):
                    for asp_type in asp:
                        for i in range(1, 4):
                            if key == "asp_" + str(i) + "_" + asp_type:
                                asp[asp_type].append((line[1], line[2], line[0]))

                                break

                else:
                    dict_param[key] = Parameter_Sismo(
                        parameter=line[0], value=line[1], unity=line[2], code_name=key
                    )

            except ValueError as e:
                print(
                    e, "error on column 3 CODE_NAME on file", parameters_sismo_file_name
                )

                continue

        for asp_type in asp:
            key = "asp_" + asp_type
            vector = [vec[0] for vec in asp[asp_type]]
            unity = [vec[1] for vec in asp[asp_type]]
            if len(set(unity)) > 1:
                raise
            name = [vec[2] for vec in asp[asp_type]]
            if len(set(name)) > 1:
                raise

            dict_param[key] = Parameter_Sismo(
                parameter=name[0], value=vector, unity=unity[0], code_name=key
            )

    return dict_param


# Opening and reading of the file associated to stations parameters


class Parameter_Station(UnityConversion):
    """
    This class opens and reads station_parameter.csv, then create dictionary containing all station data.

    Returns:
        dict_station (dictionary)
    """

    def __init__(
        self,
        station_name="NAME",
        station_lat="LAT",
        station_lon="LON",
        station_elev="ELEV",
        station_egf_file="EGF_FILE",
        station_egf_dt="dt",
    ):

        self.name = station_name
        self.egf_file = station_egf_file
        # Conversion for angle from degres to radian
        self.lat = self.dd2rad(self.str2float(station_lat))
        self.lon = self.dd2rad(self.str2float(station_lon))
        # Conversion from string to float
        self.dt = self.str2float(station_egf_dt)
        self.elev = self.str2float(station_elev)

    def __repr__(self):
        return (
            self.name
            + " "
            + str(self.lat)
            + " "
            + str(self.lon)
            + " "
            + str(self.elev)
            + " "
            + str(self.egf_file)
            + " "
            + str(self.dt)
            + "\n"
        )

    def getting_egf_acc(self):
        (self.egf_time, self.egf_NS, self.egf_EW, self.egf_Z) = getting_egf_acc(
            self.egf_file
        )


def getting_station(station_file_name):

    dict_station = {}
    with open(station_file_name, "r") as f:
        data = csv.reader(f)

        for i, line in enumerate(data):
            if i == 0:
                continue

            try:
                key = line[0]
                dict_station[key] = Parameter_Station(
                    station_lat=line[1],
                    station_lon=line[2],
                    station_elev=line[3],
                    station_egf_file=line[4],
                    station_egf_dt=line[5],
                )

            except ValueError as e:
                print(e, "error", station_file_name)
                continue

    return dict_station


def getting_egf_acc(station_egf_file):

    with open(station_egf_file, "r") as f:
        data = csv.reader(f, delimiter=",")
        data = list(data)
        n = len(data)

        egf_time = np.zeros(n)
        egf_NS = np.zeros(n)
        egf_EW = np.zeros(n)
        egf_Z = np.zeros(n)
        for i, line in enumerate(data):
            egf_time[i] = float(line[0])
            egf_NS[i] = float(line[1])
            egf_EW[i] = float(line[2])
            egf_Z[i] = float(line[3])

    return (egf_time, egf_NS, egf_EW, egf_Z)
