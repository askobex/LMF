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
from concurrent.futures import ProcessPoolExecutor, as_completed
import pickle
import tempfile
import os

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
        self.file_par_dict_oxy = {}  # Per-oxidation-state parameter overrides
        
        # Multi-oxidation-state support
        self.oxidation_states = []  # List of (oxy_value, weight) tuples
        self.num_oxy_states = 1     # Number of oxidation states
        self.use_multi_oxy = False  # Flag for multi-oxy mode
        
        # Broadening parameters storage (not in par_list, written directly to ParVals.txt)
        self.broadening_pars = {}  # {type: {'gamma': float, 'lorentzians': [(center, width), ...]}}
        
        self.__read_par_file__()

    def __read_par_file__(self):
        """
        Load parameters from ParVals.txt if available.
        
        Supported formats:
        
        1. Single oxidation state (backward compatible):
        ----
        Udd 6.5
        F2dd 12.0
        Delta 2.5
        XAS 0
        ----
        
        2. Multi-oxidation state (new format with oxy markers):
        ----
        # Global parameters
        Udd 6.5
        F2dd 12.0
        XAS 0
        
        oxy = 2
        Delta 2.5
        
        oxy = 3
        Delta 2.3
        ----
        
        Global parameters (before first oxy marker) apply to all oxidation states.
        Per-oxidation-state parameters override global ones for that specific oxy.
        
        File is updated after each iteration (same as single-oxidation mode).
        """
        
        if not isfile(self.par_file):
            return
        
        print(f">>> Loading parameters from: {self.par_file}")
        
        # Parse file with support for "oxy = X" markers
        self.file_par_dict = {}  # Global/default parameters
        self.file_par_dict_oxy = {}  # {oxy_value: {param_name: value}} for per-oxy params
        
        current_oxy = None  # Track which oxidation state we're parsing
        
        with open(self.par_file) as f:
            lines = f.readlines()
            for line in lines:
                line = line.strip()
                
                # Skip comments and empty lines
                if not line or line.startswith('#'):
                    continue
                
                # Check for oxidation state marker
                if line.startswith("oxy"):
                    parts = line.split('=')
                    if len(parts) == 2:
                        try:
                            current_oxy = float(parts[1].strip())
                            if current_oxy not in self.file_par_dict_oxy:
                                self.file_par_dict_oxy[current_oxy] = {}
                            continue
                        except ValueError:
                            pass
                
                # Parse parameter line
                parts = line.split(maxsplit=1)
                if len(parts) >= 2:
                    param_name = parts[0]
                    param_val = parts[1].strip()
                    
                    # Store in appropriate dictionary
                    if current_oxy is not None:
                        # Store in oxidation-state-specific dict
                        self.file_par_dict_oxy[current_oxy][param_name] = param_val
                    else:
                        # Store in global dict (applies to all oxy states)
                        self.file_par_dict[param_name] = param_val
        
        # Debug output
        if self.file_par_dict:
            for name, val in sorted(self.file_par_dict.items()):
                print(f"    {name} = {val}")
        
        if self.file_par_dict_oxy:
            for oxy_val in sorted(self.file_par_dict_oxy.keys()):
                print(f">>> Oxidation state oxy={oxy_val} overrides:")
                for name, val in sorted(self.file_par_dict_oxy[oxy_val].items()):
                    print(f"    {name} = {val}")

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
    def __quanty_res__(self, pars, allPars, type):
        
        # Route to appropriate path based on mode
        if self.use_multi_oxy:
            return self.__quanty_res_multi_oxy__(pars, allPars, type)
        else:
            return self.__quanty_res_single_oxy__(pars, allPars, type)

    
    def __quanty_res_single_oxy__(self, pars, allPars, type):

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
        
        # Write broadening parameters
        self.__write_broadening_to_file__(f, "XAS")
        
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
            
            # Write broadening parameters
            self.__write_broadening_to_file__(f, "XAS")
            self.__write_broadening_to_file__(f, "RIXS")
            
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

    def _run_single_oxidation_state(self, idx, oxy_val, parNames, parVals, type, use_rixs, xas_shift=None):
        """
        Run Quanty calculation for a single oxidation state.
        This method is designed to run in parallel using ProcessPoolExecutor.
        
        Parameters
        ----------
        idx : int
            Index of this oxidation state
        oxy_val : float
            Oxidation state value
        parNames : list
            Parameter names
        parVals : list
            Parameter values
        type : str
            "XAS" or "RIXS"
        use_rixs : bool
            Whether to process RIXS
        xas_shift : float, optional
            XAS energy shift to apply to RIXS resonance energy (from Phase 2 alignment)
        
        Returns
        -------
        dict
            Dictionary containing results for this oxidation state
        """
        import os
        import tempfile
        
        # Create temporary directory for this process
        temp_dir = tempfile.mkdtemp(prefix=f"quantylf_oxy{int(oxy_val)}_")
        orig_dir = os.getcwd()
        
        try:
            # Save current working directory and create unique temp area
            os.chdir(temp_dir)
            
            # Copy quanty file to temp directory
            import shutil
            # Convert Path object to string and get the absolute path
            quanty_src = str(self.quanty_file)
            if not os.path.isabs(quanty_src):
                quanty_src = os.path.join(orig_dir, quanty_src)
            
            # Get just the filename for the destination
            quanty_filename = os.path.basename(quanty_src)
            quanty_dst = os.path.join(temp_dir, quanty_filename)
            
            if os.path.exists(quanty_src) and quanty_src != quanty_dst:
                shutil.copy(quanty_src, quanty_dst)
            
            # Copy the utils directory (required by Lua scripts)
            quanty_dir = os.path.dirname(quanty_src)
            utils_src = os.path.join(quanty_dir, "utils")
            utils_dst = os.path.join(temp_dir, "utils")
            if os.path.exists(utils_src) and not os.path.exists(utils_dst):
                shutil.copytree(utils_src, utils_dst)
            
            # Write parameter file (Lua script expects ParVals.txt)
            # For multi-oxidation mode, apply per-oxy-state overrides (e.g., Delta)
            par_file = "ParVals.txt"
            with open(par_file, "w") as f:
                for i, name in enumerate(parNames):
                    # Skip RIXS parameters when not in RIXS mode
                    if name == "RIXS" and not use_rixs:
                        continue
                    if not name.startswith('OxyWeight_'):
                        # If calculating RIXS with an XAS shift, apply shift to RIXS resonance energy
                        if use_rixs and xas_shift is not None and name == "RIXS":
                            shifted_rixs = parVals[i] - xas_shift
                            f.write(f"{name} {shifted_rixs}\n")
                        # Apply per-oxy-state Delta override if available
                        elif name == "Delta" and oxy_val in self.file_par_dict_oxy:
                            if "Delta" in self.file_par_dict_oxy[oxy_val]:
                                f.write(f"{name} {self.file_par_dict_oxy[oxy_val]['Delta']}\n")
                            else:
                                f.write(f"{name} {parVals[i]}\n")
                        else:
                            f.write(f"{name} {parVals[i]}\n")
                # Write broadening parameters
                self.__write_broadening_to_file__(f, "XAS")
                # Only write RIXS broadening if in RIXS mode
                if use_rixs:
                    self.__write_broadening_to_file__(f, "RIXS")
                # Always enable XAS calculation (Quanty needs this parameter to calculate XAS)
                f.write("XAS 0\n")
            
            # Debug: Show what parameters were written
            with open(par_file, "r") as f:
                par_content = f.read()
            print(f"    DEBUG: ParVals.txt for oxy={oxy_val}:")
            for line in par_content.strip().split('\n'):
                print(f"      {line}")
            sys.stdout.flush()
            
            # Verify quanty script exists before running
            quanty_path = os.path.join(temp_dir, quanty_filename)
            if not os.path.exists(quanty_path):
                raise FileNotFoundError(
                    f"Quanty script not found at {quanty_path}\n"
                    f"Source was: {quanty_src}\n"
                    f"Temp dir contents: {os.listdir(temp_dir)}"
                )
            
            # Run Quanty - output goes to stdout (captured in py*.out)
            print(f"    >>> Running Quanty for oxy={oxy_val}...")
            sys.stdout.flush()
            
            result = subprocess.call(
                [self.__get_quanty_command__(), quanty_filename]
            )
            
            if result != 0:
                print(f"\n    WARNING: Quanty failed for oxy={oxy_val} with exit code {result}")
                sys.stdout.flush()
            
            # Load results
            results_dict = {
                'idx': idx,
                'oxy_val': oxy_val,
                'xas_calc': None,
                'rixs_calc': None,
                'error': None,
                'temp_dir': temp_dir
            }
            
            try:
                results_dict['xas_calc'] = np.loadtxt(os.path.join(temp_dir, "XAS_Calc.dat"))
            except Exception as e:
                results_dict['error'] = f"Failed to load XAS for oxy={oxy_val}: {e}"
                return results_dict
            
            # Load RIXS if needed
            if use_rixs:
                try:
                    results_dict['rixs_calc'] = np.loadtxt(os.path.join(temp_dir, "RIXS_Calc.dat"))
                except Exception as e:
                    results_dict['error'] = f"Failed to load RIXS for oxy={oxy_val}: {e}"
            
            return results_dict
        
        except Exception as e:
            return {
                'idx': idx,
                'oxy_val': oxy_val,
                'error': str(e),
                'temp_dir': temp_dir,
                'xas_calc': None,
                'rixs_calc': None
            }
        
        finally:
            # List what files were created in temp_dir for debugging
            try:
                if os.path.exists(temp_dir):
                    files_created = os.listdir(temp_dir)
                    print(f"    DEBUG: Quanty output for oxy={oxy_val}:")
                    if files_created:
                        for fname in sorted(files_created):
                            fpath = os.path.join(temp_dir, fname)
                            if os.path.isfile(fpath):
                                fsize = os.path.getsize(fpath)
                                print(f"      - {fname} ({fsize} bytes)")
                    else:
                        print(f"      - (no files created)")
            except Exception as debug_e:
                print(f"    Note: Could not list files: {debug_e}")
            
            os.chdir(orig_dir)

    def __quanty_res_multi_oxy__(self, pars, allPars, type):
        """
        Multi-oxidation-state calculation with PARALLEL execution.
        Runs Quanty for multiple oxidation states simultaneously, blends results, and fits.
        """
        global lsiter
        
        # Update par_list with current fitted parameter values from optimizer
        # This ensures that each iteration uses the latest optimized values
        for k, v in pars.items():
            for i, par in enumerate(allPars):
                if par[0] == v.name and par[4] == 1:  # Only update fitted parameters
                    allPars[i] = (par[0], v.value, par[2], par[3], par[4])
        
        # Get weights for each oxidation state
        weights = self._get_oxidation_state_weights(pars)
        
        print(f"\n{'='*70}")
        print(f"Multi-oxidation-state calculation (iteration {lsiter})")
        print(f"Parallel mode: {self.num_oxy_states} oxidation states")
        print(f"{'='*70}")
        for (oxy_val, _), weight in zip(self.oxidation_states, weights):
            print(f"  Oxidation state {oxy_val}: weight = {weight:.6f}")
        print(f"{'='*70}\n")
        
        # Build parameter list (common for all oxidation states)
        parNames = [x[0] for x in allPars if x[4] <= 0]
        parVals = [x[1] for x in allPars if x[4] <= 0]
        
        # Add fitted parameters (excluding weight parameters)
        for k, v in pars.items():
            if not v.name.startswith('OxyWeight_'):
                parNames.append(v.name)
                parVals.append(v.value)
        
        # Print current global fitted parameters
        print(f"\n>>> Global fitted parameters (iteration {lsiter}):")
        for k, v in pars.items():
            if not v.name.startswith('OxyWeight_'):
                print(f"    {v.name:20s} = {v.value:.6f}")
        print()
        
        # Save parameter checkpoint for recovery (overwrites previous)
        # Format: Multi-oxidation checkpoint with per-oxy-state parameters
        import os
        # Save parameters to ParVals.txt (overwrites after each iteration, same as single mode)
        par_file = os.path.join(os.getcwd(), "ParVals.txt")
        with open(par_file, "w") as f:
            f.write(f"# Iteration {lsiter} - Multi-Oxidation-State Fit\n")
            f.write(f"# Global parameters (apply to all oxidation states)\n\n")
            
            # Write global parameters (apply to all oxidation states)
            # Note: Delta is handled per-oxidation-state if multi-oxy mode
            # Find Delta parameter index before writing
            delta_idx = None
            if self.use_multi_oxy:
                try:
                    delta_idx = parNames.index("Delta")
                except ValueError:
                    pass
            
            for i, name in enumerate(parNames):
                # Skip Delta in global section if using multi-oxy (write per-oxy instead)
                if self.use_multi_oxy and name == "Delta":
                    continue
                # Skip weight parameters - they go in per-oxy sections
                if name.startswith('OxyWeight_'):
                    continue
                f.write(f"{name} {parVals[i]}\n")
            
            # Write per-oxidation-state parameters (Delta and weights for each oxy)
            if self.use_multi_oxy:
                f.write(f"\n# Per-oxidation-state parameters (override global)\n")
                
                for idx, (oxy_val, _) in enumerate(self.oxidation_states):
                    f.write(f"\noxy = {oxy_val}\n")
                    # Write Delta for this oxidation state if it exists
                    if delta_idx is not None:
                        f.write(f"Delta {parVals[delta_idx]}\n")
                    # Write weight for this oxidation state
                    f.write(f"Weight {weights[idx]:.6f}\n")
                
            f.write(f"\n# Oxidation State Info (reference only)\n")
            for idx, (oxy_val, _) in enumerate(self.oxidation_states):
                f.write(f"# oxy={oxy_val}: Weight={weights[idx]:.6f}\n")
        
        print(f">>> Saved parameters to: {par_file}")
        print(f"    Iteration {lsiter} parameters updated")
        
        # ========== TWO-PHASE EXECUTION FOR MULTI-OXIDATION ==========
        # Phase 1: Calculate XAS for all oxidation states in parallel
        # Phase 2: Align and blend XAS
        # Phase 3: Calculate RIXS for all oxidation states in parallel (if needed)
        # Phase 4: Blend RIXS
        
        print(f">>> PHASE 1: Running XAS calculations in parallel...\n")
        
        # Prepare XAS-only tasks
        xas_tasks = []
        for idx, (oxy_val, static_weight) in enumerate(self.oxidation_states):
            parNames_oxy = parNames.copy()
            parVals_oxy = parVals.copy()
            
            if 'oxy' in parNames_oxy:
                oxy_idx = parNames_oxy.index('oxy')
                parVals_oxy[oxy_idx] = oxy_val
            else:
                parNames_oxy.append('oxy')
                parVals_oxy.append(oxy_val)
            
            xas_tasks.append((idx, oxy_val, parNames_oxy, parVals_oxy, "XAS", False))
        
        # Execute XAS calculations in parallel
        results_dict = {}
        max_workers = min(self.num_oxy_states, os.cpu_count() or 2)
        print(f"Using {max_workers} parallel workers...")
        
        with ProcessPoolExecutor(max_workers=max_workers) as executor:
            futures = {
                executor.submit(
                    self._run_single_oxidation_state,
                    idx, oxy_val, parNames_oxy, parVals_oxy, calc_type, use_rixs
                ): oxy_val
                for idx, oxy_val, parNames_oxy, parVals_oxy, calc_type, use_rixs in xas_tasks
            }
            
            for future in as_completed(futures):
                oxy_val = futures[future]
                try:
                    result = future.result()
                    results_dict[oxy_val] = result
                    if result['error'] is None:
                        print(f"  ✓ Oxidation state {oxy_val}: XAS calculation completed")
                    else:
                        print(f"  ✗ Oxidation state {oxy_val}: {result['error']}")
                except Exception as e:
                    print(f"  ✗ Oxidation state {oxy_val}: Exception - {e}")
                    results_dict[oxy_val] = {'error': str(e), 'xas_calc': None, 'rixs_calc': None}
        
        print()  # Blank line for readability
        
        # ========== PHASE 2: PROCESS XAS RESULTS ==========
        print(f">>> PHASE 2: Processing XAS results...")
        print()
        
        # Storage for results from each oxidation state
        calc_specs_xas = []
        shifts_and_amps = []
        
        # Sort by original index to maintain order
        sorted_results = sorted(
            [(idx, oxy_val) for idx, (oxy_val, static_weight) in enumerate(self.oxidation_states)],
            key=lambda x: x[0]
        )
        
        for idx, oxy_val in sorted_results:
            print(f">>> Processing XAS for oxidation state {idx+1}/{self.num_oxy_states}: oxy={oxy_val}")
            
            if oxy_val not in results_dict or results_dict[oxy_val]['error'] is not None:
                err_msg = results_dict.get(oxy_val, {}).get('error', 'Unknown error')
                print(f"ERROR: {err_msg}")
                raise RuntimeError(f"Failed to calculate oxy={oxy_val}: {err_msg}")
            
            result = results_dict[oxy_val]
            calcSpec = result['xas_calc']
            
            print(f"    Loaded XAS spectrum (shape: {calcSpec.shape})")
            
            # Align calculated spectrum to experimental
            calcPeak = calcSpec[calcSpec[:, 1].argmax(), 0]
            expPeak = self.expXAS[self.expXAS[:, 1].argmax(), 0]
            dE = np.array([expPeak - calcPeak, 1.0])
            lowlim = np.array([-1e5, 0])
            highlim = np.array([1e5, np.inf])
            
            res_fn = (self.__e_shift_res_edge_jump__ 
                     if self.edge_jump_interp is not None 
                     else self.__e_shift_res__)
            
            res = least_squares(res_fn, dE, bounds=(lowlim, highlim),
                              max_nfev=200, args=(calcSpec, self.expXAS), verbose=0)
            
            shifts_and_amps.append(res.x)
            calcSpec_shifted = calcSpec.copy()
            calcSpec_shifted[:, 0] = calcSpec_shifted[:, 0] + res.x[0]
            calcSpec_shifted[:, 1] = calcSpec_shifted[:, 1] * res.x[1]
            
            if self.edge_jump_interp is not None:
                calcSpec_shifted[:, 1] = self.__add_edge_jump__(calcSpec_shifted[:, 0], 
                                                               calcSpec_shifted[:, 1])
            
            calc_specs_xas.append(calcSpec_shifted)
            
            # Save intermediate result
            np.savetxt(f"XAS_Fit_oxy{int(oxy_val)}.dat", calcSpec_shifted)
            print(f"    XAS energy shift: {res.x[0]:.4f}, amplitude: {res.x[1]:.4f}")
        
        print()
        sys.stdout.flush()
        
        # ========== PHASE 3: CALCULATE RIXS (if requested) ==========
        calc_specs_rixs = []
        print(f">>> DEBUG: type={type}, checking if RIXS phase should run...")
        sys.stdout.flush()
        
        if type == "RIXS":
            print(f">>> PHASE 3: Running RIXS calculations in parallel...\n")
            sys.stdout.flush()
            print(f"    Using XAS shifts from Phase 2 to adjust RIXS resonance energies...")
            sys.stdout.flush()
            
            # Prepare RIXS-only tasks with XAS shifts
            rixs_tasks = []
            for idx, (oxy_val, static_weight) in enumerate(self.oxidation_states):
                parNames_oxy = parNames.copy()
                parVals_oxy = parVals.copy()
                
                if 'oxy' in parNames_oxy:
                    oxy_idx = parNames_oxy.index('oxy')
                    parVals_oxy[oxy_idx] = oxy_val
                else:
                    parNames_oxy.append('oxy')
                    parVals_oxy.append(oxy_val)
                
                # Pass the XAS shift for this oxidation state so it can be applied to RIXS
                xas_shift = shifts_and_amps[idx][0]  # shifts_and_amps was populated in Phase 2
                
                # Find and display RIXS parameter with shift
                for i, name in enumerate(parNames_oxy):
                    if name == "RIXS":
                        shifted_val = parVals_oxy[i] - xas_shift
                        print(f"    oxy={oxy_val}: RIXS resonance {parVals_oxy[i]:.4f} -> {shifted_val:.4f} (shift: {xas_shift:.4f})")
                        break
                
                rixs_tasks.append((idx, oxy_val, parNames_oxy, parVals_oxy, "RIXS", True, xas_shift))
            
            # Execute RIXS calculations in parallel
            print(f"\nUsing {max_workers} parallel workers...")
            sys.stdout.flush()
            
            with ProcessPoolExecutor(max_workers=max_workers) as executor:
                futures = {
                    executor.submit(
                        self._run_single_oxidation_state,
                        idx, oxy_val, parNames_oxy, parVals_oxy, calc_type, use_rixs, xas_shift
                    ): oxy_val
                    for idx, oxy_val, parNames_oxy, parVals_oxy, calc_type, use_rixs, xas_shift in rixs_tasks
                }
                
                for future in as_completed(futures):
                    oxy_val = futures[future]
                    try:
                        result = future.result()
                        # Update results_dict with RIXS data
                        if oxy_val in results_dict:
                            results_dict[oxy_val]['rixs_calc'] = result.get('rixs_calc')
                            if result['error'] is not None:
                                results_dict[oxy_val]['error'] = result['error']
                        else:
                            results_dict[oxy_val] = result
                        
                        if result['error'] is None:
                            print(f"  ✓ Oxidation state {oxy_val}: RIXS calculation completed")
                            sys.stdout.flush()
                        else:
                            print(f"  ✗ Oxidation state {oxy_val}: {result['error']}")
                            sys.stdout.flush()
                    except Exception as e:
                        print(f"  ✗ Oxidation state {oxy_val}: Exception - {e}")
                        sys.stdout.flush()
                        if oxy_val in results_dict:
                            results_dict[oxy_val]['error'] = str(e)
            
            print()
            sys.stdout.flush()
            
            # ========== PHASE 4: PROCESS RIXS RESULTS ==========
            print(f">>> PHASE 4: Processing RIXS results...")
            sys.stdout.flush()
            print()
            
            for idx, oxy_val in sorted_results:
                print(f">>> Processing RIXS for oxidation state {idx+1}/{self.num_oxy_states}: oxy={oxy_val}")
                
                result = results_dict.get(oxy_val, {})
                if result.get('error') is not None:
                    print(f"WARNING: RIXS calculation failed for oxy={oxy_val}: {result['error']}")
                    continue
                
                if result.get('rixs_calc') is not None:
                    calcRIXS = result['rixs_calc'].copy()
                    calc_specs_rixs.append(calcRIXS)
                    print(f"    Loaded RIXS spectrum (shape: {calcRIXS.shape})")
                    
                    # Save intermediate RIXS result
                    np.savetxt(f"RIXS_Fit_oxy{int(oxy_val)}.dat", calcRIXS)
                else:
                    print(f"    WARNING: RIXS spectrum not available for oxy={oxy_val}")
            
            print()
        
        # ========== BLEND SPECTRA ACROSS OXIDATION STATES ==========
        print(f">>> Blending {self.num_oxy_states} oxidation state spectra...")
        
        # Blend XAS spectra
        blended_xas = self._blend_spectra(calc_specs_xas, weights)
        np.savetxt("XAS_Fit_Blended.dat", blended_xas)
        
        # Interpolate blended spectrum to experimental energy grid
        blended_xas_interp = np.copy(self.expXAS)
        blended_xas_interp[:, 1] = np.interp(self.expXAS[:, 0], blended_xas[:, 0], blended_xas[:, 1])
        
        # Compute XAS residual
        diff = blended_xas_interp[:, 1] - self.expXAS[:, 1]
        diff_xas = np.true_divide(diff, len(self.expXAS))
        
        # Blend RIXS if present
        if type == "RIXS" and len(calc_specs_rixs) == self.num_oxy_states:
            print(f"    Blending RIXS spectra...")
            
            # For RIXS, we need to interpolate to experimental energy grid
            blended_rixs_interp = []
            
            for calcRIXS in calc_specs_rixs:
                # Create interpolated version on experimental energy grid
                calcRIXS_interp = np.copy(self.expRIXS)
                for i in range(len(calcRIXS_interp[0, :]) - 1):
                    calcRIXS_interp[:, i + 1] = np.interp(
                        self.expRIXS[:, 0], calcRIXS[:, 0], calcRIXS[:, i + 1]
                    )
                blended_rixs_interp.append(calcRIXS_interp)
            
            # Blend interpolated RIXS (but preserve energy column from experimental grid)
            blended_rixs = self._blend_spectra(blended_rixs_interp, weights)
            
            # Restore energy column to experimental grid (don't blend the energy axis)
            blended_rixs[:, 0] = self.expRIXS[:, 0]
            
            # Concatenate all RIXS columns for fitting
            calcRIXSCat = np.copy(blended_rixs[:, 1])
            expRIXSCat = np.copy(self.expRIXS[:, 1])
            
            for i in range(len(blended_rixs[0, :]) - 2):
                calcRIXSCat = np.hstack((calcRIXSCat, blended_rixs[:, i + 2]))
                expRIXSCat = np.hstack((expRIXSCat, self.expRIXS[:, i + 2]))
            
            # Linear least squares for amplitude scaling
            amp, res_nnls = nnls(np.array(calcRIXSCat[:, None]), expRIXSCat)
            print(f"    RIXS amplitude scaling: {amp[0]:.4f}")
            
            # Apply scaling to blended RIXS
            for i in range(len(blended_rixs[0, :]) - 1):
                blended_rixs[:, i + 1] = amp[0] * blended_rixs[:, i + 1]
            
            np.savetxt("RIXS_Fit_Blended.dat", blended_rixs)
            np.savetxt("RIXS_Exp_Trimmed.dat", self.expRIXS)
            
            # Compute RIXS residual
            diff_rixs_data = blended_rixs[:, 1] - self.expRIXS[:, 1]
            for i in range(len(blended_rixs[0, :]) - 2):
                diff_rixs_data = np.hstack(
                    (diff_rixs_data, blended_rixs[:, i + 2] - self.expRIXS[:, i + 2])
                )
            
            print(f"    Chi2 (RIXS): {np.dot(diff_rixs_data, diff_rixs_data):.6e}")
            
            diff_rixs = np.true_divide(abs(blended_rixs[:, 1] - self.expRIXS[:, 1]),
                                       len(self.expRIXS))
            counter = 1
            for i in range(len(blended_rixs[0, :]) - 2):
                diff_rixs = np.hstack(
                    (diff_rixs, 
                     np.true_divide(abs(blended_rixs[:, i + 2] - self.expRIXS[:, i + 2]),
                                   len(self.expRIXS)))
                )
                counter += 1
            
            diff_rixs2 = np.dot(diff_rixs, diff_rixs) / counter
            diff_xas2 = np.dot(diff_xas, diff_xas)
            
            # Weighted combination of XAS and RIXS
            if lsiter == 1:
                global initialXAS, initialRIXS
                initialXAS = diff_xas2
                initialRIXS = diff_rixs2
            
            diff_weighted = 0.5 * (diff_xas2 / initialXAS) + 0.5 * (diff_rixs2 / initialRIXS)
            
            print(f"    Normalized XAS difference: {diff_xas2/initialXAS:.6e}")
            print(f"    Normalized RIXS difference: {diff_rixs2/initialRIXS:.6e}")
            print(f"    Weighted difference: {diff_weighted:.6e}")
            
            lsiter += 1
            sys.stdout.flush()
            
            return diff_weighted
        
        else:
            # XAS only
            print(f"    Chi2 (XAS): {np.dot(diff, diff):.6e}")
            sys.stdout.flush()
            return diff_xas

    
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
        
        # Update self.par_list with the final fitted parameter values
        # This ensures that subsequent iterations or restarts use the optimized values
        for k, v in res.params.items():
            for i, par in enumerate(self.par_list):
                if par[0] == v.name and par[4] == 1:  # Only update fitted parameters
                    self.par_list[i] = (par[0], v.value, par[2], par[3], par[4])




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
    Add an oxidation state for multi-state blending.
    
    Parameters
    ----------
    oxy : float or int
        Oxidation state value (e.g., 2, 3, 4)
    weight : float, optional
        Relative weight/population of this oxidation state.
        If None, will be fitted as a parameter named 'OxyWeight_{oxy}'
        If provided, weight is fixed during fitting
    """
    def add_oxidation_state(self, oxy, weight=None):
        if oxy in [o[0] for o in self.oxidation_states]:
            raise ValueError(f"Oxidation state {oxy} already added")
        
        self.oxidation_states.append((oxy, weight))
        self.use_multi_oxy = True
        self.num_oxy_states = len(self.oxidation_states)
        
        # If weight is None, add it as a fittable parameter
        if weight is None:
            weight_name = f"OxyWeight_{int(oxy)}"
            # Default to equal weighting
            default_weight = 1.0 / self.num_oxy_states
            # Allow weights from 0.001 to 1.0 (1.0 is needed when only 1 state is present)
            self.add_par(weight_name, default_weight, 
                        interv=[0.001, 1.0], from_file=False)
            print(f"Added fittable parameter: {weight_name} (initial value: {default_weight:.4f})")
        else:
            # Validate static weight
            if weight <= 0 or weight > 1:
                raise ValueError(f"Weight must be between 0 and 1, got {weight}")
            print(f"Added oxidation state {oxy} with fixed weight {weight:.4f}")

    """
    Reset all oxidation states and return to single-state mode.
    """
    def reset_oxidation_states(self):
        # Remove any OxyWeight parameters from par_list
        self.par_list = [p for p in self.par_list if not p[0].startswith('OxyWeight_')]
        
        self.oxidation_states = []
        self.use_multi_oxy = False
        self.num_oxy_states = 1
        print("Reset to single oxidation state mode")

    """
    Get list of configured oxidation states.
    
    Returns
    -------
    list
        List of (oxy_value, weight) tuples
    """
    def get_oxidation_states(self):
        return self.oxidation_states

    """
    Blend multiple spectra with specified weights.
    
    Parameters
    ----------
    spectra_list : list of np.ndarray
        List of spectra to blend (same energy grid assumed)
    weights : list of float, optional
        Weights for each spectrum. If None, equal weighting.
        Will be normalized to sum to 1.
    
    Returns
    -------
    np.ndarray
        Weighted average of input spectra
    """
    def _blend_spectra(self, spectra_list, weights=None):
        if len(spectra_list) == 0:
            raise ValueError("No spectra to blend")
        
        if len(spectra_list) == 1:
            return spectra_list[0].copy()
        
        # Default to equal weights
        if weights is None:
            weights = [1.0] * len(spectra_list)
        
        # Ensure weights are numpy array
        weights = np.array(weights, dtype=float)
        
        # Normalize weights to sum to 1
        weights_sum = np.sum(weights)
        if weights_sum <= 0:
            raise ValueError(f"Sum of weights must be positive, got {weights_sum}")
        weights = weights / weights_sum
        
        # Blend: element-wise weighted average
        blended = np.zeros_like(spectra_list[0], dtype=float)
        for spec, weight in zip(spectra_list, weights):
            if spec.shape != blended.shape:
                raise ValueError(f"Spectrum shape mismatch: {spec.shape} vs {blended.shape}")
            blended += spec * weight
        
        return blended

    """
    Extract oxidation state weights from parameter dictionary.
    If any weight parameters are being fitted, retrieve their current values.
    
    Parameters
    ----------
    pars : lmfit.Parameters
        Current parameter set from optimizer
    
    Returns
    -------
    list
        Weights for each oxidation state (normalized to sum to 1)
    """
    def _get_oxidation_state_weights(self, pars):
        """
        Get weights for each oxidation state.
        Priority:
        1. Weight parameters from ParVals.txt per-oxy sections (highest priority - loaded from file)
        2. Fitted OxyWeight_X parameters (from lmfit)
        3. Static weights provided at initialization
        4. Equal weighting (fallback)
        """
        weights = []
        
        for oxy_val, static_weight in self.oxidation_states:
            # Check if weight was loaded from ParVals.txt per-oxy section (HIGHEST PRIORITY)
            if oxy_val in self.file_par_dict_oxy and "Weight" in self.file_par_dict_oxy[oxy_val]:
                try:
                    weights.append(float(self.file_par_dict_oxy[oxy_val]["Weight"]))
                    continue
                except (ValueError, KeyError):
                    pass
            
            # Then check fitted parameters
            weight_name = f"OxyWeight_{int(oxy_val)}"
            if weight_name in pars:
                weights.append(pars[weight_name].value)
            # Then check static weight from initialization
            elif static_weight is not None:
                weights.append(static_weight)
            else:
                # Fallback to equal weighting
                weights.append(1.0 / self.num_oxy_states)
        
        # Normalize to sum to 1
        total = sum(weights)
        if total <= 0:
            raise ValueError(f"Sum of weights must be positive, got {total}")
        weights = [w / total for w in weights]
        
        return weights
    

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
    oxy_val: float, optional
        Oxidation state value. If provided, looks for parameter in oxidation-state-specific file first.
        For example, if oxy_val=2.0 and looking for "Vt2g", checks ParVals_oxy2.txt first.
    """
    def __get_par_value__(self, name, init_val, from_file=True, is_numeric=True):
        """
        Helper method to get parameter value from ParVals.txt or script default
        
        Returns: (value, source_description)
        """
        if from_file and name in self.file_par_dict:
            val = self.file_par_dict[name]
            return (float(val) if is_numeric else val, "ParVals.txt")
        
        # Return script default
        return (init_val, "script default")
    
    def add_par(self, name, init_val, interv = None, from_file = True):
        if interv and (interv[1] - interv[0]) < 0:
            raise ValueError("Upper bound of parameter should be greater than lower bound")

        low = 0
        high = 0
        
        # Get the actual value from ParVals.txt if available
        actual_val, source = self.__get_par_value__(name, init_val, from_file, is_numeric=True)
        
        if interv:
            low = interv[0]
            high = interv[1]
            init_val = actual_val
        else:
            init_val = actual_val
        
        # Validate bounds AFTER determining the actual value to use
        if interv and (init_val < interv[0] or init_val > interv[1]):
            raise ValueError(f"Initial value {init_val} of parameter '{name}' should be within the bounds [{interv[0]}, {interv[1]}]")
        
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
        """
        Add broadening to the XAS or RIXS data

        Parameters
        ----------
        type: str
            "XAS" or "RIXS"
        lorenzians: list of 2-element lists
            List of lorentzian broadening parameters (center, width)
        gamma: float, optional
            Gaussian broadening parameter
        """
        # Validate inputs
        if gamma < 0:
            raise ValueError(f"Gamma must be non-negative, got {gamma}")
        
        for idx, (center, width) in enumerate(lorenzians):
            if width <= 0:
                raise ValueError(f"Lorentzian width must be positive, got {width}")
        
        # Store in broadening_pars dict (not in par_list)
        self.broadening_pars[type] = {
            'gamma': gamma,
            'lorentzians': lorenzians
        }
        
        print(f"Added broadening for {type}: gamma={gamma}, {len(lorenzians)} lorentzians")

    def __write_broadening_to_file__(self, f, type):
        """
        Write broadening parameters for a given type to ParVals.txt file.
        Writes in Lua-compatible format: one line per lorentzian with two values.
        """
        if type not in self.broadening_pars:
            return
        
        broad_config = self.broadening_pars[type]
        
        # Write Gamma (Gaussian broadening)
        f.write(f"{type}_Gamma {broad_config['gamma']}\n")
        
        # Write each lorentzian on its own line with center and width
        for center, width in broad_config['lorentzians']:
            f.write(f"{type}_Broad {center} {width}\n")

    """
    Fit the parameters of the model to the experimental data

    Parameters
    ----------
    mode: str
        "XAS" or "RIXS". If "XAS", only the XAS data is fitted. If "RIXS", both XAS and RIXS data is fitted
    """
    def fit(self, type):
        # Reload parameters from ParVals.txt to continue from previous optimization
        # This ensures that if fit() is called multiple times, each call uses the
        # optimized values from the previous fit as starting point
        self.__read_par_file__()
        
        # Update par_list with loaded values from ParVals.txt
        # This allows restart from optimized parameters across multiple fit() calls
        for i, par in enumerate(self.par_list):
            name = par[0]
            
            # Check for oxidation-state-specific override first
            current_oxy = None
            for j, p in enumerate(self.par_list):
                if p[0] == 'oxy':
                    current_oxy = p[1]
                    break
            
            if current_oxy is not None and current_oxy in self.file_par_dict_oxy:
                if name in self.file_par_dict_oxy[current_oxy]:
                    try:
                        new_val = float(self.file_par_dict_oxy[current_oxy][name])
                        self.par_list[i] = (par[0], new_val, par[2], par[3], par[4])
                        continue
                    except (ValueError, TypeError):
                        pass
            
            # Fall back to global parameter value
            if name in self.file_par_dict:
                try:
                    new_val = float(self.file_par_dict[name])
                    self.par_list[i] = (par[0], new_val, par[2], par[3], par[4])
                except (ValueError, TypeError):
                    pass
        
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
        """
        Exports all parameters to a csv file. All scaling factors will be applied.
        For multi-oxidation-state fits, exports parameters for each oxidation state.

        Parameters
        ----------
        path: str, optional
            Path and filename to be saved to
        ignore_pars: list of str, optional
            List of parameters to ignore for export
        """
        # Get oxidation state(s) - handle both single and multi-oxy
        oxy_values = self.__get_pars__('oxy', required=True)
        
        # For each oxidation state, export parameters
        for oxy_idx, oxy_val in enumerate(oxy_values):
            export_par_list = []
            
            # Get Slater integrals for this oxidation state
            ion = self.__get_pars__('ion', required=True)[0]
            zeta_3d, F2dd, F4dd, zeta_2p, F2pd, G1pd, G3pd, Xzeta_3d, XF2dd, XF4dd = get_slater_integrals(ion, oxy_val)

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
            
            # For multi-oxy, append oxidation state to filename
            if len(oxy_values) > 1:
                export_path = path.replace('.csv', f'_oxy{int(oxy_val)}.csv')
            else:
                export_path = path
            
            np.savetxt(export_path, export_par_list, delimiter=',', fmt="%s")
            print(f">>> Exported parameters for oxy={oxy_val} to: {export_path}")
        