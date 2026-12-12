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
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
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
        
        # Multi-oxidation-state support
        self.oxidation_states = []  # List of (oxy_value, weight) tuples
        self.num_oxy_states = 1     # Number of oxidation states
        self.use_multi_oxy = False  # Flag for multi-oxy mode
        self.max_oxy_workers = None  # None: one Quanty process per oxidation state
        self.quanty_extra_files = []  # Optional Lua support files copied into each worker
        
        self.__read_par_file__()

    def __read_par_file__(self):
        # check if the file exists
        if not isfile(self.par_file):
            return

        with open(self.par_file) as f:
            lines = f.readlines()
            for line in lines:
                line = line.split(maxsplit=1)
                if len(line) >= 2 and not line[0].startswith('#'):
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

    def convert_broadening(self, parNames, parVals):

        newNames = []
        newVals = []

        broadening = {}

        for name, value in zip(parNames, parVals):

            if "_Broad_center_" in name:

                prefix, idx = name.split("_Broad_center_")

                key = (prefix, int(idx))

                broadening.setdefault(key, {})["center"] = value

            elif "_Broad_width_" in name:

                prefix, idx = name.split("_Broad_width_")

                key = (prefix, int(idx))

                broadening.setdefault(key, {})["width"] = value

            else:
                newNames.append(name)
                newVals.append(value)

        for (prefix, idx), values in sorted(broadening.items()):

            if "center" not in values or "width" not in values:
                raise ValueError(
                    f"Incomplete broadening parameters: {prefix}, {idx}"
                )

            newNames.append(prefix + "_Broad")

            newVals.append(
                f"{values['center']} {values['width']}"
            )

        return newNames, newVals
   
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
        #parNames, parVals = self.convert_broadening(parNames,parVals)
        #create a list of the names of the pars being fitted and the other pars which are not
        parNames = [x[0] for x in allPars if x[4] <= 0]
        parVals = [x[1] for x in allPars if x[4] <= 0]

        for k,v in pars.items():
            parNames.append(v.name)
            parVals.append(v.value)
        parNames, parVals = self.convert_broadening(parNames,parVals)
        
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

    def _run_single_oxidation_state(self, idx, oxy_val, parNames, parVals, type, use_rixs):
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
            quanty_src = os.path.join(orig_dir, self.quanty_file)
            quanty_dst = os.path.join(temp_dir, self.quanty_file)
            if os.path.exists(quanty_src):
                shutil.copy(quanty_src, quanty_dst)
            
            # Write parameter file with oxy value
            par_file = f"ParVals_oxy{int(oxy_val)}.txt"
            with open(par_file, "w") as f:
                for i, name in enumerate(parNames):
                    if name != "RIXS" and not name.startswith('OxyWeight_'):
                        f.write(f"{name} {parVals[i]}\n")
                f.write("XAS 0\n")
            
            # Run Quanty
            result = subprocess.call([self.__get_quanty_command__(), self.quanty_file])
            if result != 0:
                print(f"WARNING: Quanty failed for oxy={oxy_val}")
            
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
            os.chdir(orig_dir)

    def __quanty_res_multi_oxy__(self, pars, allPars, type):
        """One Powell trial: state XAS -> XAS weights -> optional state RIXS."""
        import shutil
        from scipy.optimize import minimize, minimize_scalar
        root = os.getcwd()
        states = [oxy for oxy, _ in self.oxidation_states]
        if not states:
            raise ValueError('No oxidation states configured')
        def key(oxy):
            return str(int(oxy)) if float(oxy).is_integer() else str(oxy)
        raw = [(p[0], p[1]) for p in allPars if p[4] <= 0]
        raw += [(v.name, v.value) for v in pars.values() if not v.name.startswith('OxyWeight_')]
        # Powell parameters are the only source of current Hamiltonian values.
        def quanty_lines(oxy, shift=None):
            entries = []
            centers = {}
            widths = {}
            for name, value in raw:
                if name in ('oxy', 'XAS') or name.startswith('oxy_'):
                    continue
                if name == 'RIXS':
                    if shift is not None:
                        entries.append((name, float(value) - shift))
                    continue
                for suffix, dest in (('_Broad_center_', centers), ('_Broad_width_', widths)):
                    if suffix in name:
                        typ, idx = name.split(suffix, 1)
                        dest[(typ, int(idx))] = float(value)
                        break
                else:
                    entries.append((name, value))
            for k in sorted(set(centers) | set(widths)):
                if k not in centers or k not in widths:
                    raise ValueError('Incomplete Lorentzian broadening pair: ' + str(k))
                entries.append((k[0] + '_Broad', f'{centers[k]} {widths[k]}'))
            entries.append(('oxy', oxy))
            if shift is None:
                entries.append(('XAS', 0))
            return entries
        workdirs = []
        def write(directory, oxy, shift=None):
            with open(os.path.join(directory, 'ParVals.txt'), 'w') as f:
                for name, value in quanty_lines(oxy, shift):
                    f.write(f'{name} {value}\n')
        def execute(directory, oxy, mode):
            # subprocess cwd is isolated per worker; never os.chdir() in threads.
            print(f'\n{"="*65}\nQuanty {mode} calculation | oxidation state {oxy}\n{"="*65}', flush=True)
            rc = subprocess.call([quanty_command, os.path.basename(os.fspath(self.quanty_file))], cwd=directory)
            if rc:
                raise RuntimeError(f'Quanty {mode} failed for oxy={oxy}: exit {rc}')

        def calculate(oxy, directory, mode, shift=None):
            write(directory, oxy, shift)
            execute(directory, oxy, mode)
            filename = 'XAS_Calc.dat' if mode == 'XAS' else 'RIXS_Calc.dat'
            return np.atleast_2d(np.loadtxt(os.path.join(directory, filename)))

        quanty_command = shutil.which(self.__get_quanty_command__())
        if quanty_command is None:
            raise FileNotFoundError('Quanty executable not found: ' + self.__get_quanty_command__())
        workers = min(len(states), max(1, int(self.max_oxy_workers or len(states))))
        try:
            for oxy in states:
                directory = tempfile.mkdtemp(prefix='quantylf_oxy_', dir=root)
                workdirs.append(directory)
                shutil.copy2(os.path.abspath(os.fspath(self.quanty_file)),
                             os.path.join(directory, os.path.basename(os.fspath(self.quanty_file))))
                for extra in self.quanty_extra_files:
                    source = os.path.abspath(os.fspath(extra))
                    target = os.path.join(directory, os.path.basename(source))
                    if os.path.isdir(source):
                        shutil.copytree(source, target, dirs_exist_ok=True)
                    else:
                        shutil.copy2(source, target)
            # All state calculations use the same current Powell parameters.
            with ThreadPoolExecutor(max_workers=workers) as executor:
                futures = [executor.submit(calculate, oxy, directory, 'XAS')
                           for oxy, directory in zip(states, workdirs)]
                spectra = [future.result() for future in futures]
            for oxy, spec in zip(states, spectra):
                np.savetxt(os.path.join(root, f'XAS_Calc_{key(oxy)}.dat'), spec)
            grid = spectra[0][:, 0]
            if any(a.shape != spectra[0].shape or not np.allclose(a[:,0], grid, rtol=0, atol=1e-8) for a in spectra[1:]):
                raise ValueError('Oxidation-state XAS energy grids must match')
            intensities = np.column_stack([s[:,1] for s in spectra])
            exp = self.expXAS
            fn = self.__e_shift_res_edge_jump__ if self.edge_jump_interp is not None else self.__e_shift_res__
            def fit_xas(weights):
                blended = np.column_stack((grid, intensities @ weights))
                guess = exp[np.argmax(exp[:,1]),0] - grid[np.argmax(blended[:,1])]
                fit = least_squares(fn, [guess, 1.], bounds=([-1e5,0],[1e5,np.inf]),
                                    max_nfev=200, args=(blended,exp))
                return np.dot(fit.fun, fit.fun), fit, blended
            initial = np.array([float(self.file_par_dict.get('oxy_'+key(o), w if w is not None else 1.))
                                for o,w in self.oxidation_states], dtype=float)
            initial = np.maximum(initial, 0)
            initial = initial/initial.sum() if initial.sum() else np.ones(len(states))/len(states)
            if len(states) == 1:
                weights = np.ones(1)
            elif len(states) == 2:
                solution = minimize_scalar(lambda x: fit_xas(np.array([x,1-x]))[0],
                                           bounds=(0,1), method='bounded')
                candidates = [0., 1., float(initial[0]), float(solution.x)]
                x = min(candidates, key=lambda x: fit_xas(np.array([x,1-x]))[0])
                weights = np.array([x,1-x])
            else:
                def expand(x):
                    return np.append(x, 1-np.sum(x))
                solution = minimize(lambda x: fit_xas(expand(x))[0], initial[:-1],
                                    method='SLSQP', bounds=[(0,1)]*(len(states)-1),
                                    constraints=[{'type':'ineq','fun':lambda x:1-np.sum(x)}])
                candidates = [initial] + list(np.eye(len(states)))
                if solution.success and min(expand(solution.x)) >= -1e-9:
                    candidates.append(np.maximum(expand(solution.x),0))
                weights = min(candidates, key=lambda w: fit_xas(w)[0])
                weights = weights/weights.sum()
            chi_xas, fit, blended = fit_xas(weights)
            shift, amp = fit.x
            fitted = blended.copy()
            fitted[:,0] += shift
            fitted[:,1] *= amp
            if self.edge_jump_interp is not None:
                fitted[:,1] = self.__add_edge_jump__(fitted[:,0], fitted[:,1])
            diff_xas = fit.fun/len(exp)
            rb = None
            rixs_error = None
            if type == 'RIXS':
                with ThreadPoolExecutor(max_workers=workers) as executor:
                    futures = [executor.submit(calculate, oxy, directory, 'RIXS', shift)
                               for oxy, directory in zip(states, workdirs)]
                    rixs = [future.result() for future in futures]
                for oxy, spec in zip(states, rixs):
                    np.savetxt(os.path.join(root, f'RIXS_Calc_{key(oxy)}.dat'), spec)
                rg = rixs[0][:,0]
                if any(a.shape != rixs[0].shape or not np.allclose(a[:,0],rg,rtol=0,atol=1e-8) for a in rixs[1:]):
                    raise ValueError('Oxidation-state RIXS energy grids must match')
                rb = rixs[0].copy()
                rb[:,1:] = sum(w*s[:,1:] for w,s in zip(weights,rixs))
                calc = np.column_stack([np.interp(self.expRIXS[:,0], rg, rb[:,j]) for j in range(1,rb.shape[1])])
                exp_rixs = self.expRIXS[:,1:]
                if calc.shape != exp_rixs.shape:
                    raise ValueError('Experimental and calculated RIXS column counts differ')
                scale, _ = nnls(calc.reshape(-1,1), exp_rixs.reshape(-1))
                rb[:,1:] *= scale[0]
                residual = (calc*scale[0] - exp_rixs)/len(self.expRIXS)
                rixs_error = float(np.dot(residual.ravel(),residual.ravel())/residual.shape[1])
                if self._initial_errors is None:
                    self._initial_errors = (max(float(np.dot(diff_xas,diff_xas)),1e-30),max(rixs_error,1e-30))
                objective = .5*float(np.dot(diff_xas,diff_xas))/self._initial_errors[0] + .5*rixs_error/self._initial_errors[1]
            else:
                objective = float(chi_xas)
            # Save current trial and all associated output spectra together.
            self._evaluation_count += 1
            destination = os.path.abspath(os.path.join(root,self.par_file))
            tmp = destination + '.tmp'
            with open(tmp,'w') as f:
                for name,value in raw:
                    if name not in ('oxy','XAS') and not name.startswith('oxy_'):
                        f.write(f'{name} {value}\n')
                f.write('XAS 0\n')
                for oxy, weight in zip(states, weights):
                    f.write(f'oxy_{key(oxy)} {weight:.16g}\n')
                f.flush()
                os.fsync(f.fileno())
            os.replace(tmp,destination)
            np.savetxt(os.path.join(root,'XAS_Blended.dat'),fitted)
            if type == 'RIXS':
                np.savetxt(os.path.join(root,'RIXS_Blended.dat'),rb)
                np.savetxt(os.path.join(root,'RIXS_Fit.dat'),rb)
                np.savetxt(os.path.join(root,'RIXS_Exp_Trimmed.dat'),self.expRIXS)
            print('Diff XAS',float(np.dot(diff_xas,diff_xas)),flush=True)
            if type == 'RIXS':
                print('Diff RIXS',rixs_error,flush=True)
                print('Diff weighted',objective,flush=True)
            print('=====================',flush=True)
            for name,value in raw:
                print(name,value,flush=True)
            for oxy,weight in zip(states,weights):
                print('oxy_'+key(oxy),weight,flush=True)
            print('=====================',flush=True)
            print('Chi2:',objective,flush=True)
            print('Completed Powell evaluation:',self._evaluation_count,flush=True)
            print('ParVals.txt updated:',destination,flush=True)
            return objective if type == 'RIXS' else fit.fun
        finally:
            for directory in workdirs:
                shutil.rmtree(directory,ignore_errors=True)

    def __fit_pars__(self, type):
        params = lmfit.Parameters()
        for p in self.par_list:
            if p[4] == 1 and not p[0].startswith('OxyWeight_'):
                params.add(p[0], value=p[1], min=p[2], max=p[3])
        global lsiter
        lsiter = 1
        self._evaluation_count = 0
        self._initial_errors = None
        minimizer = lmfit.Minimizer(self.__quanty_res__, params, fcn_args=(self.par_list, type))
        #result = minimizer.minimize(method='powell', params=params, options={'xtol':1e-12})
        result = minimizer.minimize(method='powell',params=params,options={'xtol': 1e-4,'ftol': 1e-4,'maxiter': 200,'maxfev': 2000})
        #result = minimizer.minimize(method='least_squares',params=params,max_nfev=500,ftol=1e-5,xtol=1e-5,gtol=1e-5)
        print('Final values:', result.params, flush=True)
        return result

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
        if oxy in [o for o, _ in self.oxidation_states]:
            raise ValueError('Duplicate oxidation state')
        if weight is not None and not 0 <= float(weight) <= 1:
            raise ValueError('Initial weight must be between 0 and 1')
        self.oxidation_states.append((oxy, weight))
        self.num_oxy_states = len(self.oxidation_states)
        self.use_multi_oxy = True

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
        weights = []
        
        for oxy_val, static_weight in self.oxidation_states:
            if static_weight is not None:
                # Static weight provided
                weights.append(static_weight)
            else:
                # Weight is being fitted
                weight_name = f"OxyWeight_{int(oxy_val)}"
                if weight_name in pars:
                    weights.append(pars[weight_name].value)
                else:
                    # Fallback to equal weighting (should not happen)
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
    """
    def add_par(self, name, init_val, interv = None, from_file = True):
        if interv and (interv[1] - interv[0]) < 0:
            raise ValueError("Upper bound of parameter should be greater than lower bound")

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
        # Validate and add Gamma (Gaussian broadening)
        if gamma < 0:
            raise ValueError(f"Gamma must be non-negative, got {gamma}")
        
        self.add_par(type + "_Gamma", gamma, interv=[0, 10], from_file=False)
        
        # Add Lorentzian broadenings with UNIQUE names
        for idx, (center, width) in enumerate(lorenzians):
            # Validate width (must be positive)
            if width <= 0:
                raise ValueError(f"Lorentzian width must be positive, got {width}")
            
            # Center can be any value (negative, zero, or positive)
            # It's the position on the energy axis
            
            # Create unique parameter names for each lorentzian
            center_name = f"{type}_Broad_center_{idx}"
            width_name = f"{type}_Broad_width_{idx}"
            
            # Add as separate parameters
            # Center: allow wide range on energy axis (-100 to 100 eV typical)
            self.add_par(center_name, center, interv=[-100, 100], from_file=False)
            # Width: positive, reasonable range
            self.add_par(width_name, width, interv=[0.001, 20], from_file=False)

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
        self.file_par_dict = {}
        self.__read_par_file__()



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
        