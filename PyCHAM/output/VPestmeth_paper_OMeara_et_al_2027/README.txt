Welcome to the input of PyCHAM simulations for the O’Meara et al paper on vapour pressure implementation

General workflow:
i) Inside the mod_var… files of the Ehn2014 and Garmash2020 folders, provide the path to the chemical scheme and xml files, which are contained in the Garmash2020 folder, e.g.:
chem_sch_name = Garmash2020/AP_BZ_MCM_PRAMAP_autoAPRAMBZ_scheme.dat
xml_name = Garmash2020/MCM_PRAM_autoAPRAMfw_xml_corrected.xml

ii) Note that with respect to varying the effective absorbing mass of wall, used the eff_abs_wall_massC model variable, e.g., for 1x10-2 g m^{-3}:
eff_abs_wall_massC = 1.e-2

iii) open the PyCHAM GUI and run PyCHAM with the prepared simulation

iv) new results will, by default, be stored in /PyCHAM/output/ AP_BZ_MCM_PRAMAP_autoAPRAMBZ_scheme


v) to generate and analyse vapour pressure estimation method implementation intercomparison, and/or generate aerosol chamber results see the files at https://github.com/simonom/vapour_pressure_implementation/releases/tag/v1
