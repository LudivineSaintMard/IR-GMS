# READ ME
## _Irikura Recipe Ground Motion Simulation – IR-GMS_
_Developed by Ludivine SAINT-MARD in 2019_
_Developed in the framework of a partnership between EDF R&D and CRIEPI_

This tool generates seismic strong ground motion based on :
- Empirical Greens Function methodologies
- Irikura recipe

This readme is organized as follows:

- Description of the methodology
- Description of the tool
- Installation 
- Input
- Possible evolution
- References

## Description of methodology
Irikura recipe is a strong ground motion simulation methodology described in Irikura and Miyake (2011) and applied worldwide for large crustal earthquakes (Irikura et al. 2004).
It is also widely used in Japan for seismic safety for nuclear power plants (IAEA 2015).
The methodology is based on a kinematic description of the rupture (ie. the rupture is a function of space and time) and a recipe to characterize the source parameters.
This methodology introduces stress drop heterogeneity in the source description through multiple asperity area (Strong Motion Generation Area: SMGA) patches with a uniform slip velocity inside the rupture area. The introduction of asperity enriches high frequency content of ground motion and simulates large damage pulse.
The characterized source model in the Irikura recipe is particularly useful in prediction cases as we do not know the appropriate value of parameters. The methodology is built based on theoretical (Eshelby 1957 among others) and empirical scaling relations (Somerville et al. 1999 among others) and allows estimating three source parameters such as outer (total fault area), inner (asperity area / SMGA), and extra fault parameters. In these several decades, strong ground motion simulations using the recipe have also succeeded in reproducing observed broadband strong ground motion (e.g., Morikawa et al. 2008). Also, many researchers have investigated the kinematic source models and SMGA models for past large crustal earthquakes, and have validated the scaling relationships, which are used in the recipe.
For both past and future earthquakes, the empirical Green’s function (EGF) method has been often applied to simulate the ground motion based on the characterized source model. This method uses a record of the small event such as an aftershock as the EGF that contains useful information about the media from the source to site. The idea is to sum up the correct number of EGF in space and time, in order to obtain the acceleration from a larger event, following the self-similarity relations (Kanamori and Anderson, 1975) between a small and a large earthquake. This technic had limitations with artificial periodicity and intermediate-frequency underestimation due to a uniform time shift in the summation scheme. Irikura (1986) and Irikura and Kamae (1994) proposed a new summation scheme and subfaults repartition to avoid these numerical issues.

## Description of the tool
The tool is written in python 3, with a module in cython to speed up calcul.
The tool is made of:
- Main script: it is the script to execute in a console to do the calculation;
- Methods: it is the file containing all methods called by the main script;
- Input file generator: files in excel to easily generate input files in csv
- Input file "The Teil study": file containing an exemple case study on The Teil 2019 earthquake (Saint-Mard, 2023)

### Main script
The main script to execute the program is "Finite_Fault_SIM.py".
```sh
python Finite_Fault_SIM.py
```
This script will print all parameters value calculated within the program in the cnosole and generates plot and txt files for target acceleration.
At the beginning of the script, you have to inform the repertory of input files which are finite fault parameters file and stations files.
```sh
#------------------------------------------------- Input files
# Files for extended fault parameters
parameters_file_name = 'Parameter_file_TEIL/FF_parameter.csv'
# Files for stations parameters
station_file_name = 'Parameter_file_TEIL/Station_parameter.csv'
#------------------------------------------------- Input files
```

### Methods
The method files contains all script (made of functions and class) used in the main script to generate the target acceleration.

- METHODS_file_parameters.py : this method opens, reads and convert CSV parameter files in dictionary. Two dictionaries are used in the code: one on source parameter 'dict_param' common for all stations, one related to station 'dict_station'.
- METHODS_source_parameters.py: this method assesses the general source parameters such as seismic moment, displacement, number of subfaults, etc.
- METHODS_Irikura_recipe.py: this method assesses source parameters for asperity and background following the Irikura recipe.
- METHODS_hypocenter.py: this method localizes in space the hypocenter over the fault.
- METHODS_distance.py: this method calculates distance and time delay related to stations.
- METHODS_egf_correction.py: this method corrects Green Functions data to correspond to subfaults.
- METHODS_convolution.py: this method compute convolution to get total acceleration.
- METHODS_SVF.py: this method gives Slip Velocity Function
- svf.pyx: this method generates the Slip Velocity Function from cython to speed up calcul
- setup.py: compile the cython file


## Installation
IRGMS recquire python 3 and dependencies.

From the main repertory:
```sh
pip install -r recquirement.txt
```

Then execute the cython file in the METHODS repertory
```sh
cd Methods
python setup.py build_ext --inplace
```

## Input
All input files given in the main script must be given in csv format with comma (,) separator. 

3 input files are necessary.
- FF_parameter.csv : this file informs for all source parameters, and is informed in main script

| PARAMETER | VALUE | UNITY | CODE_NAME | COMMENT |
| ------ | ------ | ------ | ------ | ------ |
| Stress drop | 20 | bar | SD | "If not defined in input_def, estimated from Eshelby relation" |

- Station_parameter.csv: this file informs for stations parameters.

| STATION_NAME | STATION_LAT | STATION_LON | STATION_ELEVATION | STATION_EGF_FILE | STATION_EGF_DT |
| ------ | ------ | ------ | ------ | ------ | ------ |
| OGLP | 44.307 | 4.689 | 0 | /home/IRGMS/Parameter_file_TEIL/EGF_23112019_OGLP.csv | 0.01 |

- EGF_data.csv: this file informs for EGF acceleration. The directory for this input is informed in Station_Parameter.csv. The architecture for this file must be: First column: time, second column: NS-component, third column: EW-component, fourth column: Z-component. 

| TIME | NS data | EW data | Z data |
| ------ | ------ | ------ | ------ |
| 0.00 | 0.00067 | 0.00054 | 0.00002 |
| 0.01 | 0.00128 | 0.00097 | 0.0006 |
| 0.02 | 0.00524 | 0.00140 | 0.0009 |
| 0.03 | 0.00698 | 0.00456 | 0.00112 |

Some input recquires choice selection. To facilitate the generation of input files and avoid syntax errors, the "Input file generator" file contains the input files in excel. Just inform in this table and select the right options, and save the files in csv (comma separated).

## Possible evolution
The code has been written in order to be easily editable in order to do some evolutions.
Hereafter, we list a potential list of work to do in order to improve the tool.

- Stochastic Green Function: a method can be written to generate Stochastic Green Function (Boore,2003). Then the generated file replaces the Empirical Green Function.
- Slip Velocity Function: other slip velocity function can be coded in the METHODS_SVF.py.
- Sensibility analysis: inform FF_parameter.csv of distribution shape, mean and standard deviation and execute a loop with random generation in order to realise sensibility analysis.

## Licence

CC BY-NC 4.0
