########################################################################
#                                                                      #
# Copyright (C) 2018-2026                                              #
# Simon O'Meara : simon.omeara@manchester.ac.uk                        #
#                                                                      #
# All Rights Reserved.                                                 #
# This file is part of PyCHAM                                          #
#                                                                      #
# PyCHAM is free software: you can redistribute it and/or modify it    #
# under the terms of the GNU General Public License as published by    #
# the Free Software Foundation, either version 3 of the License, or    #
# (at  your option) any later version.                                 #
#                                                                      #
# PyCHAM is distributed in the hope that it will be useful, but        #
# WITHOUT ANY WARRANTY; without even the implied warranty of           #
# MERCHANTABILITY or## FITNESS FOR A PARTICULAR PURPOSE.  See the GNU  #
# General Public License for more details.                             #
#                                                                      #
# You should have received a copy of the GNU General Public License    #
# along with PyCHAM.  If not, see <http://www.gnu.org/licenses/>.      #
#                                                                      #
########################################################################
'''module to estimate component volatilities and liquid densities'''
# This module is responsible for
# setting key properties of components, including liquid-phase 
# saturation vapour pressures
# and liquid-phase densities.  It does this using either UManSysProp 
#(default), or with
# user settings

import numpy as np
import sys
import os
from git import Repo
import shutil
import scipy.constants as si
import errno
import stat
from water_calc import water_calc
import group_indices
from rdkit.Chem import rdMolDescriptors

def prop_calc(H2Oi, num_comp, vol_Comp, 
		volP, testf, corei, umansysprop_update, 
		core_dens,
		ode_gen_flag, nuci, dens_comp, dens,
		y_mw, tempt_cnt, self):

	# inputs: ------------------------------------------------------
	# self.rel_SMILES - array of SMILE strings for components 
	# (omitting water and core, if present)
	# self.mol_objects - list of molecule objects representing 
	# the components in self.rel_SMILES
	# (omitting water and core, if present)
	# self.TEMP - temperature (K) in chamber at all times
	# vol_Comp - names of components (corresponding to those in chemical scheme file)
	# 			that have vapour pressures manually set in volP
	# testf - flag for whether in normal mode (0) or testing mode (1)
	# corei - index of seed particle component
	# umansysprop_update - marker for cloning UManSysProp so that 		
	#	the latest version is used
	# core_dens - density of core material (g/cm^3 
	#	(liquid/solid density))
	# self.comp_namelist - list of component names from the 
	# 	chemical equation file
	# ode_gen_flag - whether or not called from middle or ode_gen
	# nuci - index of nucleating component
	# self.nuc_comp - name of nucleating component
	# self.num_asb - number of actual size bins (excluding wall)
	# dens_comp - chemical scheme names of components with 
	# 	manually assigned densities
	# dens - manually assigned densities (g/cm^3)
	# y_mw - molar mass of components (g/mol)
	# self - reference to PyCHAM
	# tempt_cnt - count on temperatures
	# ------------------------------------------------------------
		
	if (testf == 1):
		return(0, 0, 0) # return dummies
	
	# default values for error message and error flag
	err_mess = ''
	erf = 0
	
	# if using archived reference temperature
	# vapour pressure (Pa), which has EVAPORATION
	# vapour pressures for MCM species and EVAPORATION
	# for HOMs, then get vapour pressures at the current
	# temperature and then return to middle so that
	# other variables (like y_dens and group_indices) 
	# are carried over from previous simulation 
	if (self.pars_skip == 3 or self.pars_skip == 4):

		# get reference vapour pressures at various 
		# temperatures for these components

		# start and finish index for chemical scheme name
		sti = self.sch_name[::-1].index('/')
		fii = self.sch_name.index('.')
		
		# path to reference vapour pressures for components with this
		# chemical scheme
		load_path = str(self.PyCHAM_path + '/PyCHAM/prop_store/VPs_' +
		self.sch_name[-sti:fii])
		
		# get list of files in this directory and sort alphabetically
		# (ensures ascending temperatures)
		file_list = sorted(os.listdir(load_path))

		# prepare to hold reference vapour pressures (molecules/cm^3),
		# temperatures in rows and components in columns
		ref_vp_molecpcc = np.zeros((0, num_comp))

		# prepare to hold reference temperatures (K)
		temp_list = np.zeros((0))

		fcnt = 0 # count on valid files

		# loop through temperatures to get reference vapour pressures
		for fi in range(len(file_list)):

			if '.DS_Store' in file_list[fi]: # skip this file
				continue

			# prepare to hold values
			ref_vp_molecpcc = np.concatenate((ref_vp_molecpcc, 
				np.zeros((1, num_comp))), axis=0)
			temp_list = np.concatenate((temp_list, 
				np.zeros((1))), axis=0)
			
			# get reference vapour pressures
			ref_vp_molecpcc[fcnt, :] = np.load(str(load_path + '/' 
				+ file_list[fi]), allow_pickle=True)

			# remember temperature for this file (K)
			Tstr = file_list[fi][file_list[fi].index('_T')+2:
				file_list[fi].index('.npy')]
			temp_list[fcnt] = float(Tstr.replace('p', '.'))

			fcnt += 1 # count on valid files			

		# create cubic spline functions for all vapour pressures
		# (molecules/cm^3) as a function of temperature
		# note that scipy.CubicSpline function gave negative values,
		# so used linear interpolation (np.interp) instead
		
		# get vapour pressure estimate at the current temperature
		# (molecules/cm3)
		self.Psat = np.zeros((num_comp))
		for ci in range(num_comp): # loop through components
			self.Psat[ci] = np.interp(self.TEMP[tempt_cnt], temp_list, 
				ref_vp_molecpcc[:, ci])
		
		# ensure any component named core has zero vapour pressure
		self.Psat[corei[0]] = 0.
		
		# in preparation for ode solver, tile over size and 
		# wall bins if present
		if (self.num_asb+self.wall_on > 0):
			self.Psat = np.tile(self.Psat, 
			(self.num_asb+self.wall_on, 1))

		return(self, err_mess, erf) # return to middle.py


	cwd = os.getcwd() # address of current working directory
	
	# if update required, note this update flag is set when model variables are checked
	if (umansysprop_update == 1):
		# download latest version of umansysprop
		
		# check if there is an existing umansysprop folder
		if os.path.isdir(self.PyCHAM_path + '/umansysprop'): 
			def handleRemoveReadonly(func, path, exc):
				excvalue = exc[1]
				if not os.access(path, os.W_OK):
					# Is the error an access error ?
					os.chmod(path, stat.S_IWUSR)
					func(path)
				else:
					raise
			# remove existing folder, on error will change permission of 
			# directory if needed
			shutil.rmtree(self.PyCHAM_path + '/umansysprop', 
				ignore_errors=False, onerror=handleRemoveReadonly)
		
		git_url = 'https://github.com/loftytopping/UManSysProp_public.git'
		Repo.clone_from(git_url, (self.PyCHAM_path + '/umansysprop'))
		

	# if any of umansysprop or aerosysprop paths occur in path already, e.g.
	# because PyCHAM has already done a simulation that past this point,
	# then remove these paths
	for sysi in sys.path:
		if ('umansysprop' in sysi or 'aerosysprop' in sysi):
			sys.path.remove(sysi)
	print(self.prop_calc_path)
	if (self.prop_calc_path == 'AeroSysProp'):
		# point to aerosysprop folder
		sys.path.insert(1, (self.PyCHAM_path + '/aerosysprop'))
		from aerosysprop.methods import boiling_points
		from aerosysprop.methods import vapour_pressures
		from aerosysprop.methods import liquid_densities

	NA = si.Avogadro # Avogadro's number (molecules/mol)

	
	# components' liquid density (kg/m^3)
	self.y_dens = np.zeros((num_comp, 1))
	# vapour pressures of components, ensures any seed component called 
	# core has zero vapour pressure
	self.Psat = np.zeros((1, num_comp))
	# oxygen:carbon ratio of components
	self.OC = np.zeros((1, num_comp))
	# hydrogen:carbon ratio of components
	self.HC = np.zeros((1, num_comp))
	# nominal molar mass of components
	self.nom_mass = np.zeros((1, num_comp))
	# prepare indices of groups
	self.RO2_indices = np.zeros((0, 2)) # peroxy radicals
	self.HOM_RO2_indx = [] # HOM peroxy radicals
	self.RO_indx = [] # empty list for holding indices of alkoxy components
	self.HOMs_indx = [] # HOMs
	self.ROOR_indx = [] # HOMs accretion products
	self.OOH = [] # hydroperoxides
	self.HOM_OOH = [] # HOMs hydroperoxides
	self.OH = [] # alcohols
	self.HOM_OH = [] # HOMs alcohols
	self.carbonyl = [] # carbonyls
	self.HOM_carbonyl = [] # HOMs carbonyls
	self.NO3 = [] # nitrates	
	self.HOM_NO3 = [] # HOMs nitrates
	# Ademipo start --------------------------------
	self.ROORBaker_indx = [] # HOM accretion products as defined in Baker 2024
	self.HOMFragBaker_indx = [] # HOM fragment products as defined in Baker 2024
	self.HOMRO2Baker_indx = [] # HOM peroxyradical products as defined in Baker 2024
	self.HOMMonBaker_indx = [] # HOM monomer products as defined in Baker 2024
	# Ademipo finish -------------------------------
	# PRAM start (https://doi.org/10.1038/s41467-019-12338-8) -----------
	self.PRAM_indx = [] # all PRAM components
	self.PRAMpr_indx = [] # PRAM HOM peroxy radicals
	self.PRAMcsmon_indx = [] # PRAM HOM closed-shell monomers
	self.PRAMcsfrag_indx = [] # PRAM HOM closed-shell fragments
	self.PRAMcsacc_indx = [] # PRAM HOM closed-shell accretion products
	# PRAM finish ----------------------------------

	# index for HO2, used in identifying components with 
	# functional groups in group_indices.py
	try:
		self.HO2i = self.comp_namelist.index('HO2')	
	except: # in case HO2 not present in scheme
		self.HO2i = []

	# for records (e.g. plotting volatility basis set), 
	# estimate and list the pure component saturation vapour 
	# pressures (Pa) at standard temperature (298.15 K), though note that
	# any manually assigned vapour pressures overwrite these later in
	# this module
	self.Psat_Pa_rec = np.zeros((num_comp))
	
	# prepare carbon and oxygen atom count
	self.Cnum = np.zeros((num_comp, 1))
	self.Onum = np.zeros((num_comp, 1))
	
	self.Hn_list = [] # prepare for storing hydrogen numbers of components

	# if using vapour pressures saved to file
	if (self.pars_skip == 2):
		# get vapour pressure at first temperature (# molecules/cm3)
		load_path = str(self.pars_skip_path + 
		'/pure_component_saturation_vp_at_startT_molec_percm3.npy') # path
		self.Psat_rec0 = (np.load(load_path, allow_pickle=True))
		self.Psat = (np.load(load_path, allow_pickle=True))
		
		# get vapour pressures at 298.15 K (Pa)
		load_path = str(self.pars_skip_path + 
		'/pure_component_saturation_vapour_pressures_at_298p15K_Pa.npy') # path
		self.Psat_Pa_rec = (np.load(load_path, allow_pickle=True))

	# estimate condensed-phase densitites (kg/m^3), vapour pressures 
	# (log10(atm)), and O:C ratio
	# note when the O:C ratio and vapour pressure at 298.15 K are
	# combined, one can produce the two-dimensional volatility
	# basis set, as shown in 
	# Fig. 1 of https://doi.org/10.5194/acp-20-1183-2020
	# also get indices of components that can be categorised by 
	# functional group
	for i in range (num_comp):
	
		# note, rec_now_flag is only changed below if alternative 
		# vapour pressure estimation 
		# method uncommented for HOMs
		rec_now_flag = 0
			
		if (i == corei[0]): # if this component is 'core'
			# core component not included in self.mol_objects
			self.y_dens[i] = core_dens*1.e3 # core density (kg/m^3 (particle))
			# assign an assumed O:C ratio of 0.
			self.OC[0, i] = 0.
			self.HC[0, i] = 0.
			self.nom_mass[0, i] = 132.
			# continuing
			# here means its vapour pressure is 0 Pa, which is fine; if a 
			# different vapour pressure is specified it is accounted for below
			continue
		
		# water vapour pressure already given by self.Psat_water (log10(atm))
		# and water not included in self.mol_objects
		if (i == H2Oi):
			self.y_dens[i] = 1.*1.e3 # (kg/m3 (particle))
			if (self.pars_skip != 2):
				self.Psat[0, i] = self.Psat_water
				if (self.TEMP[tempt_cnt] == 298.15):
					self.Psat_Pa_rec[i] = self.Psat[0, i]
				else:
					[_, _, self] = water_calc(
					298.15, 0.5, si.N_A, self)
					self.Psat_Pa_rec[i] = self.Psat_water
			self.OC[0, i] = 0.
			self.HC[0, i] = 0.
			self.nom_mass[0, i] = 2.*1.+1.*16.
			continue
		
		if  (self.ac_by_cs == 0): # if SMILES considered
			# H2 density stated manually as unliked by liquid density code
			if (self.rel_SMILES[i] == '[HH]'):
				# liquid density code does not like H2, 
				# so manually input kg/m3
				self.y_dens[i] = 1.e3

			# potassium nitrate density stated manually to be sure
			# it agrees with internet
			if (self.rel_SMILES[i] == '[K+].[O-][N+]([O-])=O'):
				self.y_dens[i] = 2.11e3

			# benzalkonium chloride density stated manually to be 
			# sure it agrees with internet
			if (self.rel_SMILES[i] == '[Cl-].CCCCCCCCCCCCCC[N+](C)(C)Cc1ccccc1'):
				self.y_dens[i] = 0.8613842553191489e3
			
			# black carbon density stated manually to be sure
			# it agrees with internet
			if (self.rel_SMILES[i] == '[C]'):
				self.y_dens[i] = 2.26e3

			# get density of components from UManSysProp
			if (i != corei[0] and i != H2Oi and 
				self.rel_SMILES[i] != '[HH]'and 
				self.rel_SMILES[i] != '[K+].[O-][N+]([O-])=O' and
				self.rel_SMILES[i] != '[Cl-].CCCCCCCCCCCCCC[N+](C)(C)Cc1ccccc1' and 
				self.rel_SMILES[i] != '[C]'):
				# density (convert from g/cm^3 to kg/m^3)
				self.y_dens[i] = liquid_densities.girolami(
						self.mol_objects[i])*1.e3
			
		if (self.comp_namelist[i] == 'O3'):
			if (self.pars_skip != 2 and self.ac_by_cs == 0):
				# vapour pressure of ozone from 
				# https://doi.org/10.1063/1.1700683
				self.Psat[0, i] =  np.log10((8.25313-
				(814.941587/self.TEMP[tempt_cnt])
				-0.001966943*self.TEMP[tempt_cnt])
				*1.31579e-3)
				if (self.TEMP[tempt_cnt] == 298.15):
					self.Psat_Pa_rec[i] = self.Psat[0, i]
				else:
					self.Psat_Pa_rec[i] =  np.log10((8.25313-
					(814.941587/298.15)-0.001966943*298.15)*1.31579e-3)
			self.OC[0, i] = 0.
			self.HC[0, i] = 0.
			self.nom_mass[0, i] = 0.*1.+3.*16.
			continue

		if (self.comp_namelist[i] == 'AMM_NIT' or self.comp_namelist[i] == 
			'amm_nit' or self.comp_namelist[i] == 'NH4NO3' or 
			self.comp_namelist[i] == 'HNO3' and 
			self.inorg_part_flag == 1):
			
			if (self.pars_skip != 2 and self.ac_by_cs == 0):
				# effective vapour pressure of ammonium nitrate from 
				# diurnal_est.py on Simon O'Meara OneDrive
				# (Pa converted to log10(atm))
				self.Psat[0, i] = np.log10(
				(9.9e-07*self.TEMP[tempt_cnt]-2.5e-4)*9.869e-6)
				if (self.TEMP[tempt_cnt] == 298.15):
					self.Psat_Pa_rec[i] = self.Psat[0, i]
				else:
					self.Psat_Pa_rec[i] = np.log10(
					(9.9e-07*self.TEMP[tempt_cnt]-2.5e-4)*9.869e-6)
			self.OC[0, i] = 0.
			self.HC[0, i] = 0.
			self.nom_mass[0, i] = 4.*1.+3.*16.+2.*14.
			continue

		if (self.comp_namelist[i] == 'NH4' or self.comp_namelist[i] == 
			'NH3' and self.inorg_part_flag == 1):
			
			if (self.pars_skip != 2 and self.ac_by_cs == 0):
				# effective vapour pressure of ammonia from 
				# diurnal_est.py on Simon O'Meara OneDrive
				self.Psat[0, i] =  np.log10(
				(4.5e-04*self.TEMP[tempt_cnt]-1.2e-1)*9.869e-6)
				
				if (self.TEMP[tempt_cnt] == 298.15):
					self.Psat_Pa_rec[i] = self.Psat[0, i]
				else:
					self.Psat_Pa_rec[i] = np.log10(
					(4.5e-04*self.TEMP[tempt_cnt]-1.2e-1)*9.869e-6)
			self.OC[0, i] = 0.
			self.HC[0, i] = 0.
			self.nom_mass[0, i] = 4.*1.+0.*16.+1.*14.
			continue

		if ('VaPOrS' in self.HOMs_vp):
			# get VaPOrS implementation of SIMPOL.1 vapour pressure at 
			# experiment temperature (log10(atm))
			load_path = str(self.HOMs_vp) # path
			Psatnow = (np.load(load_path, allow_pickle=True))
			Psatnow = Psatnow[i] # ready for allocation to self.Psat array below
			# if an organic peroxy or alkoxy radical, for sensitivity test
			# set vapour pressure to make volatile (log10(atm))
			#if ('[' in self.rel_SMILES[i] and (self.rel_SMILES[i].count('C')+self.rel_SMILES[i].count('c')>0)):
				# volatile radical option
				#Psatnow = 10
				# using ASP SIMPOL estimation
				#Psatnow = ((vapour_pressures.simpol2(
				#							self.mol_objects[i],
				#							self.TEMP[tempt_cnt])))



		if ('rbisa' in self.HOMs_vp):
			# if an organic peroxy or alkoxy radical, which RBISA rejects, 
			# use AeroSysProp implementation of EVAPORATION (log10(atm))
			if ('[' in self.rel_SMILES[i] and (self.rel_SMILES[i].count('C')+self.rel_SMILES[i].count('c')>0)):
				# ready for allocation to self.Psat array below (log10(atm))
				Psatnow = ((vapour_pressures.evaporation3(
							self.mol_objects[i],
							self.TEMP[tempt_cnt])))
				
			# get RBISA implementation of EVAPORATION vapour pressure at 
			# experiment temperature (log10(atm))
			else:
				load_path = str(self.HOMs_vp) # path
				Psatnow = (np.load(load_path, allow_pickle=True))
				Psatnow = Psatnow[i] # ready for allocation to self.Psat array below

		# possibly use different method for vapour pressure 
		# (log10(atm)) of HOMs compared to non-HOMs

		# if HOMs component
		if (self.ac_by_cs == 0 and 'VaPOrS' not in self.HOMs_vp and 'rbisa' not in self.HOMs_vp): # if using SMILES
			if (self.rel_SMILES[i].count('O') + 
			self.rel_SMILES[i].count('o') >= 6):

				# tell recording section we are dealing 
				# with a HOM		
				rec_now_flag = 1
			
				if ('Nannoolal' in self.HOMs_vp or 
				'nannoolal' in self.HOMs_vp or
				'NANNOOLAL' in self.HOMs_vp):
					# if Nannoolal method wanted for HOMs
					Psatnow = ((vapour_pressures.nannoolal(
						self.mol_objects[i],
						self.TEMP[tempt_cnt], 
						boiling_points.nannoolal(
						self.mol_objects[i]))))

				# if Mohr et al. 2019 method wanted for HOMs
				if ('Mohr' in self.HOMs_vp or 'mohr' in self.HOMs_vp or 
				'MOHR' in self.HOMs_vp):
			
					# log(C* (ug/m3)) (natural logarithm of effective 
					# saturation concentration) of component 
					# (Eq. 1 Mohr et al. 2019)
					nC = (self.rel_SMILES[i].count('C') + 
					self.rel_SMILES[i].count('c'))
					nO = (self.rel_SMILES[i].count('O') + 
					self.rel_SMILES[i].count('o'))
					nN = (self.rel_SMILES[i].count('N') + 
						self.rel_SMILES[i].count('n'))
					if (self.pars_skip != 2):
						Psatnow = ((25.-nC)*0.475-
						(nO-3.*nN)*0.2-2.*(((nO-3.*nN)*nC)/
						(nC+nO-3.*nN))*0.9-nN*2.5)
						# convert to vapour pressure (log10(atm))
						# (eq. 1 O'Meara et al. 2014)
						# first raise to the natural logarithm
						Psatnow = np.exp(Psatnow) # ug/m3
						# now convert ug/m3 to atm and take log10
						# (log10(atm))
						Psatnow = np.log10((Psatnow*8.2057e-5*
						self.TEMP[tempt_cnt])/(1.e6*y_mw[i]))

				if (self.HOMs_vp == 'EVAPORATION'):
					if (self.pars_skip != 2):
						# if EVAPORATION method wanted for HOMs
						Psatnow = ((vapour_pressures.evaporation(
							self.mol_objects[i],
							self.TEMP[tempt_cnt])))

				if (self.HOMs_vp == 'EVAPORATION2'):
					if (self.pars_skip != 2):
						# if EVAPORATION2 method wanted for HOMs
						Psatnow = ((vapour_pressures.evaporation2(
							self.mol_objects[i],
							self.TEMP[tempt_cnt])))

				if (self.HOMs_vp == 'EVAPORATION3'):
					if (self.pars_skip != 2):
						# if EVAPORATION3 method wanted for HOMs
						Psatnow = ((vapour_pressures.evaporation3(
							self.mol_objects[i],
							self.TEMP[tempt_cnt])))

				if (self.HOMs_vp == 'MY'):
					if (self.pars_skip != 2):
						# if Myrdal and Yalkowsky method wanted for HOMs
						Psatnow = ((
							vapour_pressures.myrdal_and_yalkowsky(
							self.mol_objects[i],
							self.TEMP[tempt_cnt], 
							boiling_points.nannoolal(
							self.mol_objects[i]))))
			
				if (self.HOMs_vp == 'SIMPOL'):
					if (self.pars_skip != 2):
						# if SIMPOL method wanted for HOMs
						Psatnow = ((vapour_pressures.simpol(
							self.mol_objects[i],
							self.TEMP[tempt_cnt])))

				if (self.HOMs_vp == 'SIMPOL2'):
					if (self.pars_skip != 2):
						# if SIMPOL2 method wanted for HOMs
						Psatnow = ((vapour_pressures.simpol2(
							self.mol_objects[i],
							self.TEMP[tempt_cnt])))
			
			# vapour pressure (log10(atm)) (eq. 6 of Nannoolal 
			# et al. (2008), with dB of 
			# that equation given by eq. 7 of same reference)
			else: # if not HOMs component
				if (self.pars_skip != 2):

					if ('Nannoolal' in self.nonHOMs_vp or 
						'nannoolal' in self.nonHOMs_vp or
						'NANNOOLAL' in self.nonHOMs_vp):
						# if Nannoolal method wanted for nonHOMs
						Psatnow = ((vapour_pressures.nannoolal(
							self.mol_objects[i],
							self.TEMP[tempt_cnt], 
							boiling_points.nannoolal(
							self.mol_objects[i]))))

					if (self.nonHOMs_vp == 'EVAPORATION'):
						# if EVAPORATION method wanted for nonHOMs
						Psatnow = ((vapour_pressures.evaporation(
							self.mol_objects[i],
							self.TEMP[tempt_cnt])))
					
					if (self.nonHOMs_vp == 'EVAPORATION2'):
						# if EVAPORATION2 method wanted for nonHOMs
						Psatnow = ((vapour_pressures.evaporation2(
							self.mol_objects[i],
							self.TEMP[tempt_cnt])))
						
					if (self.nonHOMs_vp == 'EVAPORATION3'):
						# if EVAPORATION3 method wanted for nonHOMs
						Psatnow = ((vapour_pressures.evaporation3(
							self.mol_objects[i],
							self.TEMP[tempt_cnt])))

					# if Myrdal and Yalkowsky method wanted for nonHOMs
					if (self.nonHOMs_vp == 'MY'):
						# Myrdal and Yalkowsky method in UManSysProp
						# cannot deal with bimolecular hydrogen as it
						# gives a 0 mass, so assign an arbitrarilly high
						# vapour pressure here
						if (self.comp_namelist[i] == 'H2'):
							Psatnow = 10. # log10(atm)
						else:
							Psatnow = ((
							vapour_pressures.myrdal_and_yalkowsky(
							self.mol_objects[i],
							self.TEMP[tempt_cnt], 
							boiling_points.nannoolal(
							self.mol_objects[i]))))
			
					if (self.nonHOMs_vp == 'SIMPOL'):
						# if SIMPOL method wanted for nonHOMs
						Psatnow = ((vapour_pressures.simpol(
							self.mol_objects[i],
							self.TEMP[tempt_cnt])))

					if (self.nonHOMs_vp == 'SIMPOL2'):
						# if SIMPOL2 method wanted for nonHOMs
						Psatnow = ((vapour_pressures.simpol2(
							self.mol_objects[i],
							self.TEMP[tempt_cnt])))

		if (self.pars_skip != 2 and self.pars_skip != 3 and self.pars_skip != 4 and self.ac_by_cs == 0):
			
			try: # in case array
				self.Psat[0, i] = Psatnow[0]
			except: # in case float
				self.Psat[0, i] = Psatnow
	
			if (self.TEMP[tempt_cnt] == 298.15 or rec_now_flag == 1):
				try: # in case array
					# note transfer to Pa is below
					self.Psat_Pa_rec[i] = Psatnow[0]
				except: # in case float
					# note transfer to Pa is below
					self.Psat_Pa_rec[i] = Psatnow
			else: # get vapour pressures at 298.15 K for reference
				if  (self.ac_by_cs == 0):
					Psatnow = ((vapour_pressures.nannoolal(
						self.mol_objects[i], 298.15,  
						boiling_points.nannoolal(
						self.mol_objects[i]))))

				try: # in case array
					self.Psat_Pa_rec[i]  = Psatnow[0]
				except: # in case float
					self.Psat_Pa_rec[i] = Psatnow
			
		if (self.ac_by_cs == 0):

			# if component is chlorine, then H:C is 0 and can continue
			if (self.rel_SMILES[i] == 'ClCl'):
				self.HC[0, i] = 0.
				self.nom_mass[0, i] = 70.
				continue

			# get formula of this molecule
			molec_formula = rdMolDescriptors.CalcMolFormula(self.mol_objects[i])
		
			# if hydrogen is present in this molecule
			if ('H' in molec_formula):

				Hindx_start = molec_formula.index('H')+1
				Hindx_end = Hindx_start
				for Hnum_test in molec_formula[Hindx_start::]:
					try:
						# only continue if this character is a number
						float(Hnum_test)
						Hindx_end += 1
						if (Hindx_end == len(molec_formula)):
							Hcount = float(
								molec_formula[Hindx_start:Hindx_end])
					except:
						if (Hindx_end != Hindx_start):
							Hcount = float(
								molec_formula[Hindx_start:Hindx_end])
						else:
							# if no number then Hydrogen 
							# must be alone
							Hcount = 1.
						break

			else: # if no hydrocarbons
				Hcount = 0.
				self.HC[0, i] = 0.
		
			# list hydrgogen numbers per component
			self.Hn_list.append(Hcount)	

			self.nom_mass[0, i] = (Hcount*1.+self.rel_SMILES[i].count('O')*16.+
			self.rel_SMILES[i].count('C')*12.+self.rel_SMILES[i].count('N')*14.+
			self.rel_SMILES[i].count('S')*32.)

			# carbon and oxygen numbers in this component
			self.Cnum[i, 0] = (self.rel_SMILES[i].count('C')
				+self.rel_SMILES[i].count('c'))
			self.Onum[i, 0] = (self.rel_SMILES[i].count('O')
				+self.rel_SMILES[i].count('o'))

			# O:C ratio determined from SMILES string
			if (self.Cnum[i, 0] > 0):
			 
				self.OC[0, i] = self.Onum[i, 0]/self.Cnum[i, 0] 
				self.HC[0, i] = Hcount/self.Cnum[i, 0] 
				# get indices of components with particular 
				# functional groups
				group_indices.group_indices(Hcount, 
				self.rel_SMILES[i], i, self)
		
			else: # if no carbons in this component
				self.OC[0, i] = 0.
		
		# account for any manually assigned component densities (kg/m3)
		if (len(dens_comp) > 0  and ode_gen_flag == 0):
			for i in range (len(dens_comp)):
				# index of component in list of components
				dens_indx = self.comp_namelist.index(
				dens_comp[i])
				self.y_dens[dens_indx] = dens[i]

	# in case not parsing
	if (self.pars_skip != 2):
		# in case not using archived vapour pressures
		if (self.pars_skip != 3 and self.pars_skip != 4):
			# convert to Pa from log10(atm)
			self.Psat_Pa_rec = (10.**self.Psat_Pa_rec)*101325.

		ish = (self.Psat == 0.) # non-volatiles
		# convert to Pa from log10(atm)
		self.Psat = (10.**self.Psat)*101325.

		# retain low volatility where wanted following unit 
		# conversion
		self.Psat[ish] = 0.

	if (self.ac_by_cs == 0):
		# get group indices in correct format
		self.RO2_indices = np.asarray(self.RO2_indices, dtype=int)
		self.HOM_RO2_indx = np.asarray(self.HOM_RO2_indx, dtype=int)
		self.RO_indx = np.asarray(self.RO_indx, dtype=int)	
		self.OOH = np.asarray(self.OOH, dtype=int)
		self.HOM_OOH = np.asarray(self.HOM_OOH, dtype=int)
		self.OH = np.asarray(self.OH, dtype=int)
		self.HOM_OH = np.asarray(self.HOM_OH, dtype=int)
		self.carbonyl = np.asarray(self.carbonyl, dtype=int)
		self.HOM_carbonyl = np.asarray(self.HOM_carbonyl, dtype=int)
		self.NO3 = np.asarray(self.NO3, dtype=int)
		self.HOM_NO3 = np.asarray(self.HOM_NO3, dtype=int)
	
	if (self.pars_skip != 2):
		# in preparation for ode solver, tile over size and 
		# wall bins if present
		if (self.num_asb+self.wall_on > 0):
			self.Psat = np.tile(self.Psat, 
			(self.num_asb+self.wall_on, 1))
		else:
			self.Psat = np.tile(self.Psat, (1, 1))
		
		# list to remember which components have vapour 
		# pressures specified
		vi_rec = []
		
		# list to remember which walls affected by 
		# wall-specific vapour pressures
		self.P_wfunc_wi = []
		# list to remember which components affected by 
		# wall-specific vapour pressures
		self.P_wfunc_ci = []
		# list to remember the user-defined vapour pressure
		self.P_wfunc = []

		# manually assigned vapour pressures (Pa)
		if (len(vol_Comp) > 0 and ode_gen_flag == 0):
			for i in range (len(vol_Comp)):
				# this is specific to a wall
				if '_wall' in vol_Comp[i]:
					# get wall number
					# get location of wall number
					wn = vol_Comp[i].rfind('l')
					wn = int(float(vol_Comp[i]
					[wn+1::]))
					# first see if an individual 
					# component has been named
					try:
						vol_indx = [self.
						comp_namelist.index(
						vol_Comp[i][0:-6])]
					# could be a group of components
					except: 
						group_name = (vol_Comp[i][0:-6])

						# check if an inequality
						# present
						if '<' or '>' or '==' in group_name:
							# get locations of underscores
							us_indx = group_name.rfind('_') 
							# get inequality
							inequal =  group_name[us_indx+1::]

							# get index of components in this group
							if '<' in inequal:
								# less than or equal to
								if '=' in inequal:
									# get index of all 
									# components in this 
									# group
									vol_indx = self.Psat[
									0, :] <= float(
									inequal[2::])
								else: # just less than
									# get index of all 
									# components in this 
									# group
									vol_indx = self.Psat[
									0, :] < float(
									inequal[1::])
									
							if '>' in inequal:
								# greater than or equal to
								if '=' in inequal:
									# get index of all 
									# components in this 
									#group
									vol_indx = self.Psat[
										0, :] >= float(
										inequal[2::])
								else: # just greater than
									# get index of all 
									# components in this 
									# group
									vol_indx = self.Psat[
									0, :] > float(
									inequal[1::])
							if '==' in inequal:
								# get index of all components 
								# in this group
								vol_indx = self.Psat[
									0, :] == float(
									inequal[2::])
						
						# if RO2, as categorised by the SMILES string in
						# group_indices.py
						if ('RO2' in group_name):
							vol_indx = self.RO2_indices[:, 1]
						# if HOMs
						if ('HOM' in group_name):
							vol_indx = self.HOMs_indx
						# if the HOM subset of RO2
						if ('HOMRO2' in group_name or 
							'HOM_RO2' in group_name):
							vol_indx = self.HOM_RO2_indx
						# if all PRAM components
						if (group_name == 'PRAM'):
							vol_indx = self.PRAM_indx

						# if PRAM closed-shell monomers components
						if (group_name == 'PRAMcsmon'):
							vol_indx = self.PRAMcsmon_indx
					
						# if PRAM closed-shell accretion products
						if (group_name == 'PRAMcsacc'):
							vol_indx = self.PRAMcsacc_indx

						# if PRAM peroxy radicals
						if (group_name == 'PRAMpr'):
							vol_indx = self.PRAMpr_indx

			

					# assign user-defined vapour pressure for this wall (Pa)
					self.Psat[(self.num_asb-1)+wn, vol_indx] = volP[i]

					# remember which components affected
					self.P_wfunc_ci.append(vol_indx)

					# remember which walls affected
					self.P_wfunc_wi.append([wn*i for i in 
						[1]*len(vol_indx)])
					# remember the user-defined vapour pressure
					self.P_wfunc.append(volP[i])
					
				else: # not specific to a wall

					# index of component in list of components
					# first see if an individual component 
						#has been named
					try:
						
						vol_indx = self.comp_namelist.index(
							vol_Comp[i])	
						
					except: # could be a group of components
						group_name = vol_Comp[i]
						
						# check if an inequality present
						if '<' or '>' or '==' in group_name:
							# get locations of underscores
							us_indx = group_name.rfind('_') 
							# get inequality
							inequal =  group_name[us_indx+1::]
							
							# get index of components in 
							# this group
							if '<' in inequal:
								# less than or equal to
								if '=' in inequal:
									# get index of all components in this group
									vol_indx = self.Psat[0, :] <= float(inequal[2::])
								else: # just less than
									# get index of all components in this group
									vol_indx = self.Psat[0, :] < float(inequal[1::])
							if '>' in inequal:
								if '=' in inequal: # greater than or equal to
									# get index of all components in this group
									vol_indx = self.Psat[0, :] >= float(inequal[2::])
								else: # just greater than
									# get index of all 
									# components in this 
									# group
									vol_indx = self.Psat[
									0, :] > float(
									inequal[1::])
							if '==' in inequal:
								# get index of all components 
								# in this group
								vol_indx = self.Psat[
								0, :] == float(inequal[2::])
						# if RO2, as categorised by the chemical scheme
						if ('RO2' in group_name):
							vol_indx = self.RO2_indices[:, 1]
						if ('HOMRO2' in group_name or 
							'HOM_RO2' in group_name):
							vol_indx = self.HOM_RO2_indx
						if ('HOM' in group_name):
							vol_indx = self.HOMs_indx

					# assign user-defined vapour pressure (Pa)
					self.Psat[:, vol_indx] = volP[i]
					self.Psat_Pa_rec[vol_indx] = volP[i]
					vi_rec.append(vol_indx)

		# ensure if nucleating component is core that it is 
		# involatile
		if (self.nuc_comp == 'core'):
			self.Psat[0, nuci] = 0.
	
		# for storing vapour pressures in Pa (Pa)	
		self.Psat_Pa = np.zeros((1, self.num_comp)) 
		self.Psat_Pa[0, :] = self.Psat[0, :]
		
		# convert saturation vapour pressures from Pa to 
		# # molecules/cm^3 (air) using ideal
		# gas law, R has units cm3.Pa/K.mol (after multiplying by 1.e6)
		self.Psat = self.Psat*(NA/((si.R*1.e6)*self.TEMP[tempt_cnt]))
		
		# remember Psat (# molecules/cm^3) in case it is altered 
		# by user-defined inputs in partit_var.py
		self.Psat_num_rec = np.zeros((self.Psat.shape))
		self.Psat_num_rec[:, :] = self.Psat[:, :]

		# remember this first set of component vapour 
		# pressures for saving, which can
		# speed up initiation time in following simulations
		self.Psat_rec0 = np.zeros((self.Psat.shape))
		self.Psat_rec0[:, :] = self.Psat[:, :]

	# in case you want to
	# save the standard temperature (298.15 K) vapour pressure (Pa)
	# prepare component names
	#array_names = np.array(self.comp_namelist).reshape(-1, 1)
	#Psat_Pa_rec_saving = self.Psat_Pa_rec.reshape(-1, 1)
	#Psat_Pa_rec_saving = np.concatenate((array_names, Psat_Pa_rec_saving), axis=1)
	#save_path = str(self.PyCHAM_path + '/PyCHAM/prop_store/' + 
	# 'pure_component_saturation_vapour_pressures_at_298p15K_Pa') # path
	#np.save(save_path, Psat_Pa_rec_saving, allow_pickle=True)
	
	# if vapour pressure plot requested then make this now ---------
	if (self.testf == 3.2): 
		
		import matplotlib.pyplot as plt
		# show results to screen and turn on interactive mode
		plt.ion()
		
		# prepare plot
		fig, (ax0) = plt.subplots(1, 1, figsize=(14, 7))
		
		# get indices of vapour pressure in descending order
		des_ind = np.flip(np.argsort(self.Psat_Pa_rec, axis = 0))
		
		array_names = np.squeeze(np.array(self.comp_namelist))

		# plot vapour pressures against component names in 
		# descending order of volatility
		ax0.semilogy(np.arange(len(self.Psat_Pa_rec)), 
		self.Psat_Pa_rec[des_ind], '+')
		
		ax0.set_ylabel(str('Pure Component Saturation Vapour\n' +			'Pressure at 298.15 K (Pa)'), fontsize = 14)
		ax0.set_xlabel(r'Component name', fontsize = 14)
		# set location of x ticks
		ax0.set_xticks(np.arange(len(self.comp_namelist)))
		ax0.set_xticklabels(array_names[des_ind], rotation = 45)
		ax0.yaxis.set_tick_params(labelsize = 14, direction = 
		'in', which = 'both')
		ax0.xaxis.set_tick_params(labelsize = 14, direction = 
		'in', which = 'both')
		ax0.set_title(str('Pure Component Saturation Vapour ' +
		'Pressures at 298.15 K of All Components'), 
		fontsize = 14)
		
		# tell middle that plot made and need to stop running
		# code now
		err_mess = 'Stop'
		erf = 1
	# end of plotting section -----------------------------------------------

	return(self, err_mess, erf)
