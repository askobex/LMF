#!/usr/bin/python
import numpy as np

from scipy.optimize import least_squares, nnls
from scipy.interpolate import interp1d
import scipy as sp
import scipy.signal as sig
import lmfit
import math
import sys
from os.path import isfile
import time
import subprocess
import platform
from .cases.utils.slater_integrals import get_slater_integrals

from multiprocessing import Process
import pickle

import matplotlib.pyplot as plt

from importlib import resources as impresources
from . import cases

class QuantyLF:

    def __init__(self):
        self.edge_jump_interp = None
        self.quanty_command = {"default": "Quanty"}
        self.platform = platform.system()
        self.par_list = []
        self.par_file = 'ParVals.txt'
        self.file_par_dict = {}
        self.__read_par_file__()

    def __read_par_file__(self):
        # check if the file exists
        if not isfile(self.par_file):
            return

        with open(self.par_file) as f:
            lines = f.readlines()
            for line in lines:
                line = line.split(maxsplit=1)
                self.file_par_dict[line[0]] = line[1].strip()

    '''
    Search through all parameters for alls matches for given name.

    Parameters
    ----------
    name: str
        Name of parameter(s) to be searched
    required: boolean, optional
        If true, exception is raised if parameter is not present at least once. Default False

    Returns
    -------
    List of parameter values that match the given name
    '''
    def __get_pars__(self, name, required = False):
        par = [par[1] for par in self.par_list if par[0] == name]
        if required and len(par) == 0:
            raise ValueError(f'No parameter found for name {name}')
        return par

    ####### Model the XAS edge jump and add it to the calculated output ###########

    def __edge_jump__(self, e, pos, jump, slope):
        return jump/np.pi * (np.arctan((e-pos)*slope) + np.pi/2)

    def __get_quanty_command__(self):
        if self.platform in self.quanty_command.keys():
            return self.quanty_command[self.platform]
        else:
            return self.quanty_command["default"]
        

    #A function to read in the edge jump in XAS as interpolated from experiment
    # def edge_jump(self, EdgeJumpObject):
    #     with open(str(EdgeJumpObject),'rb') as f:
    #         return pickle.load(f)

    def __add_edge_jump__(self, energy_scale,calcSpec):
        if self.edge_jump_interp is None:
            raise ValueError("Configure edge jump first, before running calculation with edge jump")
        edge_jump_calc = self.edge_jump_interp(energy_scale)
        calc_edge = edge_jump_calc+calcSpec
        
        return calc_edge

    ###############################################################################
    #A function which shifts a spectrum in energy by amount par[0],
    #then interpolates it to the energy spacing of the second spectrum,
    #then scales it by factor par[1], and then returns the difference
    #between the spectra

    #With edge jump fitting
    def __e_shift_res_edge_jump__(self, pars,calcSpec,expSpec):

        #shift calc by par, then interp, add edge jump and subtract
        calcSpecNew = pars[1]*np.interp(expSpec[:,0],calcSpec[:,0]+pars[0],calcSpec[:,1])
        calcSpecNewJump = self.__add_edge_jump__(expSpec[:,0],calcSpecNew)
        return calcSpecNewJump - expSpec[:,1]

    #Similar as above but now without edge jump fitting
    def __e_shift_res__(self, pars,calcSpec,expSpec):

        #shift calc by par, then interp and subtract
        calcSpecNew = pars[1]*np.interp(expSpec[:,0],calcSpec[:,0]+pars[0],calcSpec[:,1])
        return calcSpecNew - expSpec[:,1]


    #Similar to above, but now returns error in derivatives - better for peak matching?
    def __e_shift_res_deriv__(self, pars,calcSpec,expSpec):

    #shift calc by par, then interp and subtract
        calcSpecNew = pars[1]*np.interp(expSpec[:,0],calcSpec[:,0]+pars[0],calcSpec[:,1])
        atanerr = np.zeros_like(calcSpecNew)
        
        for i in range(len(atanerr)):
            if(i>0):
                atanerr[i] = np.arctan2(calcSpecNew[i]-calcSpecNew[i-1],expSpec[i,0]-expSpec[i-1,0]) - np.arctan2(expSpec[i,1]-expSpec[i-1,1],expSpec[i,0]-expSpec[i-1,0])        
        return atanerr

    
    #A function which runs a Quanty calculation for a given set of parameters,
    #then compares the resulting spectrum against an experimental spectrum
    #read from file, and returns the difference between the spectra
    def __quanty_res__(self, pars,allPars,type):

        global lsiter
        
        #create a list of the names of the pars being fitted and the other pars which are not
        parNames = [x[0] for x in allPars if x[4] <= 0]
        parVals = [x[1] for x in allPars if x[4] <= 0]

        for k,v in pars.items():
            parNames.append(v.name)
            parVals.append(v.value)

        #Write the current parameters to file, so Quanty can read
        #them and do the calculation. Note for this part we make
        #sure not to write any RIXS energy parameters, because the
        #RIXS is fitted later. Here just XAS calculation is done.
        f = open("ParVals.txt","w")
        for i in range(len(parNames)):
            if(parNames[i] != "RIXS"):
                f.write(parNames[i])
                f.write(" ")
                f.write(str(parVals[i]))
                f.write("\n")   
        f.write("XAS 0\n")
        f.close()
        

        #Print out current values of parameters, so they can be tracked
        print("=====================")
        for i in range(len(parNames)):
            print(parNames[i],parVals[i])
        print("=====================")


        #run Quanty - it will read the parameters from file, calculate 
        #the XAS, and write the new spectrum/spectra to file XAS_Calc.dat
        # subprocess.call([self.__get_quanty_command__(), self.quanty_file],stdout=subprocess.DEVNULL)
        subprocess.call([self.__get_quanty_command__(), self.quanty_file])#,stdout=None)

        
        #load spectra and experiment to compare
        calcSpec = np.loadtxt("XAS_Calc.dat")        
        
        #find the energy of largest peak in calculated and
        #experiment, to give a first rough shift for aligning energy
        calcPeak = calcSpec[calcSpec[:,1].argmax(),0]
        expPeak = self.expXAS[self.expXAS[:,1].argmax(),0]
        
        #parameters for the least squares function to fit the shift
        #and amplitude of the calculated XAS to compare to experiment
        dE = np.array([expPeak-calcPeak, 1]) #need to give it a close guess for energy shift
        amp = np.array([1])
        lowlim = np.array([-1e5,0])
        highlim = np.array([1e5,np.inf])
        
        #perform a non-linear least squares fit of the energy shift and amplitude of the 
        #calculated XAS, in order to compare it to experiment
        #Two versions are below - one using regular difference for least squares, and one using derivatives
        
        res_fn = self.__e_shift_res_edge_jump__ if self.edge_jump_interp is not None else self.__e_shift_res__

        res = least_squares(res_fn,dE,bounds=(lowlim,highlim),max_nfev=200,args=(calcSpec,self.expXAS),verbose=0)#

        #Get the difference between calculated and experiment
        diff = res.fun
        diff_XAS = np.true_divide(diff,len(self.expXAS))
        
        #Write the XAS to file (this is on the calculated energy grid)
        calcSpec[:,0] = calcSpec[:,0] + res.x[0]
        calcSpec[:,1] = calcSpec[:,1] * res.x[1]
        
        if self.edge_jump_interp is not None:
            calcSpec[:,1] = self.__add_edge_jump__(calcSpec[:,0],calcSpec[:,1])
        
        np.savetxt("XAS_Fit.dat",calcSpec)


        #If requested by the user, now do a fit of parameters based
        #on RIXS spectra
        if(type == "RIXS"):

            #rewrite the par file now with RIXS energies included, shifted appropriately
            f = open("ParVals.txt","w")
            RIXSEner = []
            for i in range(len(parNames)):
                f.write(parNames[i])
                f.write(" ")
                if(parNames[i]=="RIXS"):
                    print(parNames[i],parVals[i])
                    f.write(str(parVals[i]-res.x[0])) #shifted resonance energy according to XAS shift determined above
                    RIXSEner.append(parVals[i])
                else:
                    f.write(str(parVals[i])) #other parameter (non RIXS)      
                f.write("\n")
            f.close()    
            
            #call Quanty to do the RIXS calculation with the current set of parameters
            subprocess.call([self.__get_quanty_command__(), self.quanty_file])#,stdout=subprocess.DEVNULL)

            #load the calculated RIXS spectra
            calcRIXS = np.loadtxt("RIXS_Calc.dat")
            
            
            #fit scaling of the RIXS spectra to get best agreement
            #with experiment (linear least squares fit, single scaling for all)
            #to do this, concatenate all the RIXS spectra
            calcRIXS2 = np.copy(self.expRIXS)
            for i in range(len(calcRIXS2[0,:])-1):
                calcRIXS2[:,i+1] = np.interp(self.expRIXS[:,0],calcRIXS[:,0],calcRIXS[:,i+1])
            calcRIXSCat = np.copy(calcRIXS2[:,1])
            expRIXSCat = np.copy(self.expRIXS[:,1])
            for i in range(len(calcRIXS[0,:])-2):
                calcRIXSCat = np.hstack((calcRIXSCat,calcRIXS2[:,i+2]))
                expRIXSCat = np.hstack((expRIXSCat,self.expRIXS[:,i+2]))
            
            #do the linear least squares fit
            amp,res = nnls(np.array(calcRIXSCat[:,None]),expRIXSCat)

            print(amp, res)
            
            #Apply the scaling factor to the calculated RIXS
            #(Both the interpolated and the original calculated)
            for i in range(len(calcRIXS2[0,:])-1):
                calcRIXS2[:,i+1] = amp[0] * calcRIXS2[:,i+1]
                calcRIXS[:,i+1] = amp[0] * calcRIXS[:,i+1]

            #save RIXS, return concatenated differences
            np.savetxt("RIXS_Fit.dat",calcRIXS)
            np.savetxt("RIXS_Exp_Trimmed.dat",self.expRIXS)
            diff = calcRIXS2[:,1] - self.expRIXS[:,1]
            for i in range(len(calcRIXS2[0,:])-2):
                diff = np.hstack((diff,calcRIXS2[:,i+2] - self.expRIXS[:,i+2]))
            print("Chi2: ",np.dot(diff,diff))
            sys.stdout.flush()
            
            diff_RIXS = np.true_divide(abs(calcRIXS2[:,1] - self.expRIXS[:,1]),len(self.expRIXS))
            counter = 1
            for i in range(len(calcRIXS2[0,:])-2):
                diff_RIXS = np.hstack((diff_RIXS,np.true_divide(abs(calcRIXS2[:,i+2] - self.expRIXS[:,i+2]),len(self.expRIXS))))
                counter += 1
            
            diff_RIXS2 = np.dot(diff_RIXS,diff_RIXS)/counter
            diff_XAS2 = np.dot(diff_XAS,diff_XAS)
            
            if lsiter == 1:
                global initialXAS
                global initialRIXS
                
                initialXAS = diff_XAS2
                initialRIXS = diff_RIXS2
                                
            diff_weighted = 0.5*(diff_XAS2/initialXAS) + 0.5*(diff_RIXS2/initialRIXS)
                                    
            print("Diff XAS",diff_XAS2)
            print("Diff RIXS",diff_RIXS2)
            print("Diff weighted",diff_weighted)
            lsiter +=1
                                    
            return diff_weighted

            
        #XAS fitting, so return XAS error
        print("Chi2: ",np.dot(diff,diff))
        sys.stdout.flush()
        
        return  diff #should be able to return something like res.error? 

    
    def __fit_pars__(self,type):
        params = lmfit.Parameters()
        for i in self.par_list:
            if i[4] == 1:
                params.add(i[0],value=i[1],min=i[2],max=i[3])

    #QuantyRes(pars,type)
        global lsiter
        lsiter = 1

        minimizer = lmfit.Minimizer(self.__quanty_res__,params,fcn_args=(self.par_list,type))
        res = minimizer.minimize(method='powell',params=params,options={'xtol': 1e-12})

        print("Final values: ")
        print(res.params)



    """
    Configure the edge jump for the XAS calculation. The edge jump is modelled as a arctan function.

    Parameters
    ----------
    edge_jumps: list of 3-element lists
        List of edge jumps. Each element in the list is a list of 3 elements: [position, jump, slope]
    x_range: list of floats
        The range of x values to model the edge jump over
    y_offset: float, optional
        The y offset of the edge jump
    display: bool, optional
        If True, the edge jump will be displayed along with the experimental XASs
    """
    def config_edge_jump(self, edge_jumps, x_range, y_offset=0, display=False):
        x_range = np.linspace(x_range[0], x_range[1], math.ceil((max(x_range)-min(x_range))/0.1))
        edge_jump_y = [y_offset] * len(x_range)
        for i in range(len(edge_jumps)):
            cur_jump = edge_jumps[i]
            edge_jump_y += self.__edge_jump__(x_range, cur_jump[0], cur_jump[1], cur_jump[2])
        
        self.edge_jump_interp = interp1d(x_range, edge_jump_y, kind='cubic', fill_value="extrapolate")

        if display:
            print("Displaying edge jump, this option has to be disabled for batch runs!")
            if self.expXAS is None:
                print("To display edge jump with experimental XAS, load the experimental XAS first")
            else:
                plt.plot(self.expXAS[:,0], self.expXAS[:,1])
            plt.plot(x_range, edge_jump_y)
            plt.show()

    """
    Return the available cases for which the Quanty calculations are available

    Returns
    -------
    List of available cases
    """
    def available_cases(self):
        base_path = impresources.files(cases)
        available_cases = []
        for file in base_path.iterdir():
            if file.suffix == '.lua':
                available_cases.append(file.stem)

        return available_cases
    

    """
    Load a Quanty case

    Parameters
    ----------
    case: str
        Name of the case to load (pattern: {point_group}_{orbitals})
    manual: bool, optional
        If True, the manual for the case is displayed (list of parameters available for fitting)
    """    
    def load_case(self, case, manual=False):
        base_path = impresources.files(cases)
        case_path = base_path / f"{case}.lua"
        if not case_path.exists():
            raise ValueError(f"Case {case} not found")
        self.quanty_file = case_path

        if manual:
            manual_path = base_path / f"{case}.txt"
            if manual_path.exists():
                print(f"Case {case} loaded")
                print(f'The following parameters are available for fitting of {case}')
                with open(manual_path) as f:
                    print(f.read())
            else:
                print(f"Case {case} loaded, but no manual available")
            


    """
    Load a custom Quanty case from a file

    Parameters
    ----------
    case_file: str
        Path to the Quanty case file
    """
    def load_custom_case(self, case_file):
        if not isfile(case_file):
            raise ValueError(f"File {case_file} not found")
        self.quanty_file = case_file



    """
    Add a parameter to the model

    Parameters
    ----------
    name: str
        Name of the parameter
    init_val: float
        Initial value of the parameter
    interv: list of 2 floats, optional
        List of two values, lower and upper bounds of the parameter
    from_file: bool, optional
        If True (default True), the parameter is read from a file (file value overrides init_val)
    """
    def add_par(self, name, init_val, interv = None, from_file = True):
        if interv and (interv[1] - interv[0]) < 0:
            raise ValueError("Upper bound of parameter should be greater than lower bound")
        if interv and (init_val < interv[0] or init_val > interv[1]):
            raise ValueError("Initial value of parameter should be within the bounds")

        low = 0
        high = 0
        if interv:
            low = interv[0]
            high = interv[1]
            if name in self.file_par_dict.keys():
                init_val = float(self.file_par_dict[name]) if from_file else init_val
        else:
            if name in self.file_par_dict.keys():
                init_val = self.file_par_dict[name] if from_file else init_val
        self.par_list.append([name, init_val, low, high, 1 if interv else 0])


    """
    Add broadening to the XAS or RIXS data

    Parameters
    ----------
    type: str
        "XAS" or "RIXS"
    lorenzians: list of 2-element lists
        List of lorenzian broadening parameters (center, width)
    gamma: float, optional
        Guassian broadening parameter
    """
    def add_broadening(self, type, lorenzians, gamma=0):
        self.add_par(type + "_Gamma", gamma)
        for lorenzian in lorenzians:
            val = f'{lorenzian[0]} {lorenzian[1]}'
            self.add_par(type + "_Broad", val, from_file=False)

    """
    Fit the parameters of the model to the experimental data

    Parameters
    ----------
    mode: str
        "XAS" or "RIXS". If "XAS", only the XAS data is fitted. If "RIXS", both XAS and RIXS data is fitted
    """
    def fit(self, type):        
        self.__fit_pars__(type)

    """
    Load the experimental XAS data from a file (no header, two columns: energy, intensity)

    Parameters
    ----------
    path: str
        Path to the file containing the experimental XAS data
    """
    def load_exp_xas(self, path):
        self.expXAS = np.loadtxt(path)


    """
    Load the experimental RIXS data from a file (no header, first row: resonance energies, rest of the rows: energy, intensity)

    Parameters
    ----------
    path: str   
        Path to the file containing the experimental RIXS data
    RIXS_energies: list of floats, optional
        List of resonance energies for which the RIXS data is available (if not provided, the first row of the file is used to extract the resonance energies)
    """
    def load_exp_rixs(self, path, RIXS_energies=None):        
        #load exp RIXS. For experimental, the first row are the resonance energies
        expRIXS = np.loadtxt(path)
        energies = expRIXS[0,:]
        if energies[0] != 0:
            raise ValueError("First value of the first row should be 0, as it is the energy axis for the RIXS data")        
        if RIXS_energies is None:
            RIXS_energies = energies[1:]
        else:
            # check if number rixs energies is equal to number of columns in expRIXS
            if len(RIXS_energies) != len(expRIXS[1,:])-1:
                raise ValueError("Number of RIXS energies does not match the number of columns in the experimental RIXS data")
            # check if the rixs energies match energies in the first row of the expRIXS
            for i in range(len(RIXS_energies)):
                if RIXS_energies[i] != energies[i+1]:
                    raise ValueError(f"Resonant energy {RIXS_energies[i]} not found in the experimental RIXS data. First row should contain the resonance energies")

        for RIXS_energy in RIXS_energies:
            self.add_par("RIXS",RIXS_energy,from_file=False)
        
        #trim the exp RIXS just to have the columns with resonant energies we are calculating
        indices = [0] #0th column is energy, which we will keep
        for i in range(len(RIXS_energies)):
            for j in range(len(expRIXS[0,:])):
                if(abs(RIXS_energies[i]-expRIXS[0,j]) < 0.1):
                    indices.append(j)
            
        self.expRIXS = expRIXS[1:,indices] #this removes the first row as well, which had the energy values (which we no longer need)


    """
    Set the path to the Quanty executable (default is 'Quanty' added to path)

    Parameters
    ----------
    command: str
        Path to the Quanty executable
    platform: str, optional
        Platform for which the path is being set (if not set the current platform is used)
    """
    def set_quanty_command(self, command, for_platform=None):
        if for_platform is None:
            for_platform = platform.system()
        self.quanty_command[for_platform] = command


    """
    Set custom path to the parameter file (default: ParVals.txt)
    !Warning: Should not be changed for default cases!

    Parameters
    ----------
    par_file: str
        Path to the parameter file
    """
    def set_par_file(self, par_file):
        self.par_file = par_file



    """
    Exports all parameters to a csv file. All scaling factors will be applied.

    Parameters
    ----------
    path: str, optional
        Path and filename to be saved to, default './ExportedPars.csv'
    ignore_pars: list of str, optional
        List of parameters to ignore for export, default set to ['XAS_Gamma', 'XAS_Broad', 'RIXS_Gamma', 'RIXS_Broad', 'RIXS', 'VfScale', 'Gamma1']
    """
    def export_pars(self, path='ExportedPars.csv', ignore_pars = ['XAS_Gamma', 'XAS_Broad', 'RIXS_Gamma', 'RIXS_Broad', 'RIXS', 'VfScale', 'Gamma1']):
        ion = self.__get_pars__('ion', required=True)[0]
        oxy = self.__get_pars__('oxy', required=True)[0]

        zeta_3d, F2dd, F4dd, zeta_2p, F2pd, G1pd, G3pd, Xzeta_3d, XF2dd, XF4dd = get_slater_integrals(ion, oxy)

        export_par_list = []
        for par in self.par_list:
            name = par[0]
            val = par[1]
            if name in ignore_pars:
                continue

            # apply scaling factors
            match name:
                case 'tenDqF':
                    tenDq = self.__get_pars__('tenDq', required=True)[0]
                    export_par_list.append([name, float(val) * float(tenDq)])
                case 'zeta_2p':
                    export_par_list.append([name, float(val) * float(zeta_2p)])
                case 'zeta_3d':
                    export_par_list.append([name, float(val) * float(zeta_3d)])
                case 'Xzeta_3d':
                    export_par_list.append([name, float(val) * float(Xzeta_3d)])
                case 'Fdd':
                    export_par_list.append(['F2dd', float(val) * float(F2dd)])
                    export_par_list.append(['F4dd', float(val) * float(F4dd)])
                case 'XFdd':
                    export_par_list.append(['XF2dd', float(val) * float(XF2dd)])
                    export_par_list.append(['XF4dd', float(val) * float(XF4dd)])               
                case 'Fpd':
                    export_par_list.append(['F2pd', float(val) * float(F2pd)])
                case 'Gpd':
                    export_par_list.append(['G1pd', float(val) * float(G1pd)])
                    export_par_list.append(['G3pd', float(val) * float(G3pd)])
                case _:
                    export_par_list.append([name, val])

        export_par_list = np.asarray(export_par_list)
        np.savetxt('ExportedPars.csv', export_par_list, delimiter=',', fmt="%s")
        
# Independent original single-state optimizers, synchronized after each
# Quanty evaluation. Each worker uses the ORIGINAL __quanty_res__ unchanged.
import os as _os
import csv as _csv
import copy as _copy
import shutil as _shutil
import queue as _queue
import multiprocessing as _mp
from pathlib import Path as _Path
from scipy.optimize import minimize as _minimize, least_squares as _least_squares, linprog as _linprog

class _StopSynchronizedFit(Exception):
    pass

class _SynchronizedSingle(QuantyLF):
    """Hook after the original single-state objective has written its spectra."""
    def __quanty_res__(self, pars, allPars, type):
        residual = super().__quanty_res__(pars, allPars, type)
        # All the original single calculation outputs are now complete.
        current = {row[0]: row[1] for row in allPars if row[4] <= 0}
        current.update({k: v.value for k, v in pars.items()})
        self._events.put(('ready', self._oxy, current, None))
        if self._commands.get() != 'continue':
            raise _StopSynchronizedFit()
        return residual


def _single_worker(config, oxy, folder, events, commands, max_nfev):
    """Run the actual original single LFMT Powell optimizer in its own process."""
    try:
        _os.chdir(folder)
        q = _SynchronizedSingle()
        q.edge_jump_interp = config['edge_jump_interp']
        q.quanty_command = config['quanty_command']
        q.platform = config['platform']
        q.quanty_file = config['quanty_file']
        q.expXAS = config['expXAS']
        if config['expRIXS'] is not None:
            q.expRIXS = config['expRIXS']
        q.par_list = _copy.deepcopy(config['par_list'])
        q.par_file = 'ParVals.txt'
        q.file_par_dict = {}
        q._oxy = oxy
        q._events = events
        q._commands = commands
        # Exactly the same parameter registration and Powell method as single.py.
        # Its own Delta, oxy, and every shared-configuration parameter are in this
        # state's independent optimizer vector.
        params = lmfit.Parameters()
        for name, val, low, high, vary in q.par_list:
            if vary:
                params.add(name, value=val, min=low, max=high)
        global lsiter
        lsiter = 1
        minimizer = lmfit.Minimizer(q.__quanty_res__, params,
                                    fcn_args=(q.par_list, config['mode']))
        options = {'xtol': 1e-12}
        if max_nfev is not None:
            options['maxfev'] = max_nfev
        result = minimizer.minimize(method='powell', params=params, options=options)
        print(f'oxy {oxy} final single-state Hamiltonian parameters:', result.params, flush=True)
        events.put(('done', oxy, {k: p.value for k, p in result.params.items()}, None))
    except _StopSynchronizedFit:
        events.put(('stopped', oxy, {}, None))
    except Exception as exc:
        import traceback
        events.put(('error', oxy, {}, traceback.format_exc()))


class MultiQuantyLF(QuantyLF):
    """Run multiple original single-state fits, pausing after each evaluation.

    Every state optimizes ALL its own Hamiltonian parameters with the original
    Powell objective, just like running QuantyLF.fit separately by hand.
    Only the mixture weights are optimized by the coordinator.
    """
    def __init__(self, output_dir='MultiLFMT_output'):
        super().__init__()
        self.states = []
        self.output_dir = _Path(output_dir).resolve()

    def add_oxidation_state(self, oxy, delta, delta_bounds=None,
                            weight=None, weight_bounds=None, interv=None):
        if interv is not None:
            if delta_bounds is not None:
                raise ValueError('Specify delta_bounds or interv, not both')
            delta_bounds = interv
        if not np.isfinite(oxy) or int(oxy) != oxy:
            raise ValueError('Oxidation state must be an integer')
        oxy = int(oxy)
        if any(s['oxy'] == oxy for s in self.states):
            raise ValueError(f'Duplicate oxidation state {oxy}')
        if delta_bounds is not None and (len(delta_bounds) != 2 or not delta_bounds[0] <= delta <= delta_bounds[1]):
            raise ValueError('Delta outside bounds')
        if weight is None:
            weight_bounds = [0., 1.] if weight_bounds is None else weight_bounds
            weight = (weight_bounds[0] + weight_bounds[1]) / 2
        if not np.isfinite(weight) or not 0 <= weight <= 1:
            raise ValueError('Weight must be in [0,1]')
        if weight_bounds is not None and (len(weight_bounds) != 2 or not (0 <= weight_bounds[0] <= weight <= weight_bounds[1] <= 1)):
            raise ValueError('Weight outside bounds')
        self.states.append(dict(oxy=oxy, delta=float(delta), delta_bounds=delta_bounds,
                                weight=float(weight), weight_bounds=weight_bounds))

    def add_par(self, name, init_val, interv=None, from_file=True):
        if name in ('oxy', 'Delta'):
            raise ValueError('Configure oxy and Delta using add_oxidation_state')
        # Preserve original repeated broadening and RIXS energy lines.
        super().add_par(name, init_val, interv, from_file)

    def _weights(self, xmat, target, rmat=None, rtarget=None):
        fixed = [i for i,s in enumerate(self.states) if s['weight_bounds'] is None]
        free = [i for i,s in enumerate(self.states) if s['weight_bounds'] is not None]
        w = np.array([s['weight'] for s in self.states], dtype=float)
        remain = 1.0 - w[fixed].sum()
        bounds = [self.states[i]['weight_bounds'] for i in free]
        if remain < -1e-9 or sum(b[0] for b in bounds) > remain + 1e-9 or sum(b[1] for b in bounds) < remain - 1e-9:
            raise ValueError('Weight bounds/fixed values cannot sum to 1')
        def amp(mat, y, weights):
            v = mat @ weights
            return max(0., float(np.dot(v,y) / max(np.dot(v,v),1e-30)))
        def loss(weights):
            a = amp(xmat,target,weights)
            ex = np.mean((a*(xmat@weights)-target)**2)
            if rmat is None:
                return float(ex)
            b = amp(rmat,rtarget,weights)
            er = np.mean((b*(rmat@weights)-rtarget)**2)
            return float(.5*ex/max(np.mean(target**2),1e-30) +
                         .5*er/max(np.mean(rtarget**2),1e-30))
        if not free:
            if abs(remain) > 1e-8:
                raise ValueError('Fixed weights must sum to 1')
        elif len(free) == 1:
            w[free[0]] = remain
        else:
            feasible = _linprog(np.zeros(len(free)), A_eq=np.ones((1,len(free))),
                                b_eq=[remain], bounds=bounds, method='highs')
            if not feasible.success:
                raise ValueError('Weight bounds infeasible')
            initial = w[free]
            if abs(initial.sum()-remain) > 1e-8:
                initial = feasible.x
            def objective(v):
                trial = w.copy()
                trial[free] = v
                return loss(trial)
            fit = _minimize(objective, initial, method='SLSQP', bounds=bounds,
                            constraints=[{'type':'eq','fun':lambda v:v.sum()-remain}],
                            options={'ftol':1e-12,'maxiter':500})
            if not fit.success:
                raise RuntimeError(f'Weight optimization: {fit.message}')
            w[free] = fit.x
        return w, amp(xmat,target,w), (amp(rmat,rtarget,w) if rmat is not None else None), loss(w)

    def _blend(self, round_number, latest, mode):
        # Use the actual XAS_Calc.dat from each ORIGINAL single-state evaluation.
        spectra = [np.loadtxt(self.output_dir / f'oxy{s["oxy"]}' / 'XAS_Calc.dat')
                   for s in self.states]
        grid = self.expXAS[:,0]
        observed = self.expXAS[:,1]
        edge = self.edge_jump_interp(grid) if self.edge_jump_interp is not None else np.zeros_like(observed)
        target = observed-edge
        def matrix(shift):
            return np.column_stack([np.interp(grid,sp[:,0]+shift,sp[:,1]) for sp in spectra])
        shift0 = grid[np.argmax(observed)] - np.mean([sp[np.argmax(sp[:,1]),0] for sp in spectra])
        def residual(shift):
            m = matrix(shift[0])
            w, a, _, _ = self._weights(m,target)
            return a*(m@w)-target
        shift = float(_least_squares(residual,[shift0],max_nfev=100).x[0])
        xm = matrix(shift)
        rm = rt = None
        if mode == 'RIXS':
            rs = [np.loadtxt(self.output_dir / f'oxy{s["oxy"]}' / 'RIXS_Calc.dat')
                  for s in self.states]
            if any(sp.shape[1] != self.expRIXS.shape[1] for sp in rs):
                raise ValueError('RIXS columns differ from experiment')
            rt = self.expRIXS[:,1:].ravel()
            rm = np.column_stack([np.column_stack([
                np.interp(self.expRIXS[:,0],sp[:,0],sp[:,j])
                for j in range(1,sp.shape[1])]).ravel() for sp in rs])
        weights, ax, ar, chi2 = self._weights(xm,target,rm,rt)
        xfit = np.column_stack((grid, ax*(xm@weights)+edge))
        np.savetxt(self.output_dir/'XAS_Fit.dat',xfit)
        if rm is not None:
            rfit = np.column_stack((self.expRIXS[:,0],
                                    (ar*(rm@weights)).reshape(self.expRIXS[:,1:].shape)))
            np.savetxt(self.output_dir/'RIXS_Fit.dat',rfit)
        with (self.output_dir/'Fit_History.csv').open('a',newline='') as f:
            writer = _csv.writer(f)
            if f.tell()==0:
                writer.writerow(['round','chi2','shift','XAS_scale','RIXS_scale']+
                                [f'weight_oxy{s["oxy"]}' for s in self.states])
            writer.writerow([round_number,chi2,shift,ax,ar]+list(weights))
        with (self.output_dir/'ParVals.txt').open('w') as f:
            f.write(f'# Round {round_number} chi2 {chi2}\n')
            for state,w in zip(self.states,weights):
                oxy=state['oxy']
                f.write(f'oxy = {oxy}\nWeight {w:.16g}\n')
                for name,val in latest[oxy].items():
                    f.write(f'{name} {val}\n')
        print(f'\nROUND {round_number}: weights={dict(zip([s["oxy"] for s in self.states],weights))}, Chi2={chi2}',flush=True)
        return chi2, weights, xfit, (rfit if rm is not None else None)

    def fit(self, type):
        # All coordination is internal. The user calls fit('XAS') or fit('RIXS')
        # exactly as with the original single-state class.
        max_workers = len(self.states)
        max_nfev = None
        chi2_target = None
        patience = None
        min_improvement = 1e-8
        if type not in ('XAS','RIXS') or not self.states:
            raise ValueError('Set oxidation states and fit mode XAS/RIXS')
        if max_workers is not None and max_workers < len(self.states):
            raise ValueError('Synchronized calculations require max_workers >= number of oxidation states')
        if chi2_target is not None and chi2_target < 0:
            raise ValueError('chi2_target must be nonnegative')
        if patience is not None and patience < 1:
            raise ValueError('patience must be positive')
        # Validate weight feasibility without performing a numerical fit.
        fixed_sum = sum(s['weight'] for s in self.states if s['weight_bounds'] is None)
        free_bounds = [s['weight_bounds'] for s in self.states if s['weight_bounds'] is not None]
        remain = 1.0 - fixed_sum
        if remain < -1e-9 or sum(b[0] for b in free_bounds) > remain + 1e-9 or sum(b[1] for b in free_bounds) < remain - 1e-9:
            raise ValueError('Fixed weights and weight bounds cannot sum to 1')
        self.output_dir.mkdir(parents=True,exist_ok=True)
        history=self.output_dir/'Fit_History.csv'
        if history.exists():history.unlink()
        source = _Path(str(self.quanty_file)).resolve()
        if not source.is_file():
            raise FileNotFoundError(f'Quanty case missing: {source}')
        command = self.__get_quanty_command__()
        if '/' in str(command) or '\\' in str(command):
            command = str(_Path(command).resolve())
        commands = dict(self.quanty_command)
        commands[self.platform] = command
        configs = {}
        for state in self.states:
            oxy=state['oxy']
            folder=self.output_dir/f'oxy{oxy}'
            folder.mkdir(parents=True,exist_ok=True)
            _shutil.copy2(source,folder/source.name)
            if (source.parent/'utils').is_dir():
                _shutil.copytree(source.parent/'utils',folder/'utils',dirs_exist_ok=True)
            pars = _copy.deepcopy(self.par_list)
            pars.append(['oxy',oxy,0,0,0])
            bounds=state['delta_bounds']
            pars.append(['Delta',state['delta'],bounds[0] if bounds else 0,
                         bounds[1] if bounds else 0,int(bounds is not None)])
            configs[oxy] = dict(par_list=pars,quanty_file=source.name,
                                quanty_command=commands,platform=self.platform,
                                edge_jump_interp=self.edge_jump_interp,
                                expXAS=self.expXAS,
                                expRIXS=getattr(self,'expRIXS',None),mode=type)
        # Independent processes ensure original single.py cwd and global lsiter
        # cannot interfere with another oxidation state.
        # Linux HPC: fork avoids re-importing the caller's top-level script.
        # This preserves the original script style without a __main__ guard.
        # macOS/Windows spawn still require a guarded entry point.
        if _os.name == 'posix' and _os.uname().sysname == 'Linux':
            ctx = _mp.get_context('fork')
        else:
            ctx = _mp.get_context('spawn')
        events=ctx.Queue()
        controls={s['oxy']:ctx.Queue() for s in self.states}
        processes={}
        for state in self.states:
            oxy=state['oxy']
            proc=ctx.Process(target=_single_worker,
                             args=(configs[oxy],oxy,str(self.output_dir/f'oxy{oxy}'),
                                   events,controls[oxy],max_nfev))
            proc.start()
            processes[oxy]=proc
        active=set(processes)
        latest={}
        pending={}
        round_number=0
        best=float('inf')
        stale=0
        stop_reason=None
        try:
            while active:
                # Synchronization barrier: one complete evaluation from EACH
                # still-active single optimizer, then weight optimization.
                while not all(oxy in pending or oxy not in active for oxy in processes):
                    try:
                        event,oxy,values,error=events.get(timeout=10)
                    except _queue.Empty:
                        dead=[oxy for oxy in active if not processes[oxy].is_alive() and oxy not in pending]
                        if dead:
                            raise RuntimeError(f'Worker exited unexpectedly: {dead}')
                        continue
                    if event=='error':
                        raise RuntimeError(f'oxy {oxy} single fit failed:\n{error}')
                    if event=='ready':
                        pending[oxy]=values
                    elif event in ('done','stopped'):
                        active.discard(oxy)
                        if values:
                            latest[oxy]=values
                latest.update(pending)
                pending.clear()
                if len(latest)==len(self.states):
                    round_number+=1
                    score,weights,xfit,rfit=self._blend(round_number,latest,type)
                    if score < best-min_improvement:
                        best=score
                        stale=0
                        np.savetxt(self.output_dir/'XAS_Best.dat',xfit)
                        if rfit is not None:
                            np.savetxt(self.output_dir/'RIXS_Best.dat',rfit)
                        with (self.output_dir/'Best_Parameters.txt').open('w') as f:
                            f.write(f'chi2 {score}\n')
                            for state,w in zip(self.states,weights):
                                f.write(f'oxy {state["oxy"]} weight {w}\n')
                                for k,v in latest[state['oxy']].items():
                                    f.write(f'{k} {v}\n')
                    else:
                        stale+=1
                    if chi2_target is not None and score<=chi2_target:
                        stop_reason='chi2 target reached'
                    elif patience is not None and stale>=patience:
                        stop_reason='no significant improvement'
                if stop_reason:
                    break
                for oxy in active:
                    controls[oxy].put('continue')
            if stop_reason:
                for oxy in active:
                    controls[oxy].put('stop')
            print('Stopped:',stop_reason or 'all independent single fits converged',flush=True)
            return {'rounds':round_number,'best_chi2':best,'reason':stop_reason or 'single fits converged'}
        finally:
            for oxy in active:
                controls[oxy].put('stop')
            for proc in processes.values():
                proc.join(timeout=5)
                if proc.is_alive():
                    proc.terminate()
                    proc.join()
