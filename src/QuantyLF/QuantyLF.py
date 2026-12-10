#!/usr/bin/env python3
"""Single-state LFMT and independent multi-state population fitting.

Dependencies: numpy, scipy, lmfit, and a working Quanty Lua case.
The single-state engine uses the same Powell -> ParVals.txt -> Quanty ->
XAS/RIXS objective workflow as the supplied original single-state code.
"""
import os
import sys
import platform
import subprocess
from pathlib import Path

import numpy as np
import lmfit
from scipy.optimize import least_squares, nnls
from scipy.interpolate import interp1d

lsiter = 1
initialXAS = None
initialRIXS = None


class QuantyLF:
    def __init__(self):
        self.par_list = []
        self.par_file = 'ParVals.txt'
        self.quanty_command = {'default': 'Quanty'}
        self.platform = platform.system()
        self.quanty_file = None
        self.edge_jump_interp = None
        self.file_par_dict = {}
        self.__read_par_file__()

    def __read_par_file__(self):
        self.file_par_dict = {}
        if not os.path.isfile(self.par_file):
            return
        with open(self.par_file) as f:
            for line in f:
                parts = line.split()
                if len(parts) >= 2 and not parts[0].startswith('#') and parts[0] not in ('oxy', 'Weight'):
                    self.file_par_dict[parts[0]] = ' '.join(parts[1:])

    def set_quanty_command(self, command, for_platform=None):
        self.quanty_command[for_platform or self.platform] = str(command)

    def __get_quanty_command__(self):
        return self.quanty_command.get(self.platform, self.quanty_command['default'])

    def set_par_file(self, par_file):
        self.par_file = str(par_file)
        self.__read_par_file__()

    def load_case(self, case, manual=False):
        # Use the original QuantyLF package's case resources when installed.
        import importlib.resources as resources
        import QuantyLF.cases as cases
        path = resources.files(cases).joinpath(case + '.lua')
        if not path.is_file():
            raise ValueError(f'Case not found: {case}')
        self.quanty_file = str(path)
        if manual:
            manual_file = resources.files(cases).joinpath(case + '.txt')
            if manual_file.is_file():
                print(manual_file.read_text())

    def available_cases(self):
        import importlib.resources as resources
        import QuantyLF.cases as cases
        return sorted(p.name[:-4] for p in resources.files(cases).iterdir() if p.name.endswith('.lua'))

    def load_custom_case(self, case_file):
        path = Path(case_file).resolve()
        if not path.is_file():
            raise FileNotFoundError(path)
        self.quanty_file = str(path)

    def add_par(self, name, init_val, interv=None, from_file=True):
        if interv is not None and (len(interv) != 2 or interv[0] > interv[1]):
            raise ValueError('Invalid parameter bounds')
        if from_file and name in self.file_par_dict:
            saved = self.file_par_dict[name]
            if name not in ('XAS_Broad', 'RIXS_Broad', 'RIXS'):
                try:
                    init_val = float(saved)
                except ValueError:
                    init_val = saved
        if interv is not None and not interv[0] <= init_val <= interv[1]:
            raise ValueError(f'{name} initial value outside bounds')
        self.par_list.append([name, init_val,
                              interv[0] if interv is not None else 0,
                              interv[1] if interv is not None else 0,
                              int(interv is not None)])

    def add_broadening(self, type, lorenzians, gamma=0):
        if type not in ('XAS', 'RIXS'):
            raise ValueError('Broadening type must be XAS or RIXS')
        self.add_par(type + '_Gamma', gamma, from_file=False)
        for center, width in lorenzians:
            self.add_par(type + '_Broad', f'{center} {width}', from_file=False)

    def load_exp_xas(self, path):
        self.expXAS = np.loadtxt(path)
        if self.expXAS.ndim != 2 or self.expXAS.shape[1] != 2:
            raise ValueError('XAS requires energy and intensity columns')

    def load_exp_rixs(self, path, RIXS_energies=None):
        data = np.loadtxt(path)
        if data[0, 0] != 0:
            raise ValueError('First RIXS header entry must be 0')
        available = data[0, 1:]
        energies = available if RIXS_energies is None else np.asarray(RIXS_energies)
        indices = [0]
        for energy in energies:
            matches = np.where(np.abs(available - energy) < 0.1)[0]
            if len(matches) != 1:
                raise ValueError(f'RIXS excitation energy not unique/found: {energy}')
            indices.append(int(matches[0]) + 1)
            self.add_par('RIXS', float(energy), from_file=False)
        self.expRIXS = data[1:, indices]

    @staticmethod
    def __edge_jump__(e, pos, jump, slope):
        return jump / np.pi * (np.arctan((e - pos) * slope) + np.pi / 2)

    def config_edge_jump(self, edge_jumps, x_range, y_offset=0, display=False):
        xx = np.linspace(x_range[0], x_range[1], 2000)
        yy = np.full_like(xx, float(y_offset))
        for pos, jump, slope in edge_jumps:
            yy += self.__edge_jump__(xx, pos, jump, slope)
        self.edge_jump_interp = interp1d(xx, yy, bounds_error=False,
                                         fill_value=(yy[0], yy[-1]))
        if display:
            import matplotlib.pyplot as plt
            plt.plot(self.expXAS[:, 0], self.expXAS[:, 1], label='XAS experiment')
            plt.plot(xx, yy, label='Edge jump')
            plt.legend()
            plt.show()

    def __add_edge_jump__(self, energies, values):
        return values + self.edge_jump_interp(energies)

    def __e_shift_res__(self, pars, calcSpec, expSpec):
        interp = np.interp(expSpec[:, 0], calcSpec[:, 0] + pars[0], calcSpec[:, 1])
        return pars[1] * interp - expSpec[:, 1]

    def __e_shift_res_edge_jump__(self, pars, calcSpec, expSpec):
        interp = np.interp(expSpec[:, 0], calcSpec[:, 0] + pars[0], calcSpec[:, 1])
        return self.__add_edge_jump__(expSpec[:, 0], pars[1] * interp) - expSpec[:, 1]

    def __quanty_res__(self, pars, allPars, type):
        global lsiter, initialXAS, initialRIXS
        # Preserve repeated entries (RIXS excitation energies and broadening).
        entries = [(p[0], p[1]) for p in allPars if p[4] <= 0]
        entries += [(name, p.value) for name, p in pars.items()]
        def write_params(rixs=False, shift=0):
            with open(self.par_file, 'w') as f:
                for name, value in entries:
                    if name == 'RIXS':
                        if rixs:
                            f.write(f'RIXS {float(value)-shift}\n')
                    else:
                        f.write(f'{name} {value}\n')
                if not rixs:
                    f.write('XAS 0\n')
        write_params()
        print('=====================', flush=True)
        for name, value in entries:
            print(name, value, flush=True)
        print('=====================', flush=True)
        self._execute_quanty()
        calc = np.loadtxt('XAS_Calc.dat')
        peak_shift = (self.expXAS[np.argmax(self.expXAS[:, 1]), 0] -
                      calc[np.argmax(calc[:, 1]), 0])
        fn = self.__e_shift_res_edge_jump__ if self.edge_jump_interp is not None else self.__e_shift_res__
        alignment = least_squares(fn, [peak_shift, 1],
                                  bounds=([-1e5, 0], [1e5, np.inf]),
                                  max_nfev=200, args=(calc, self.expXAS))
        diff_x = alignment.fun / len(self.expXAS)
        fit_x = calc.copy()
        fit_x[:, 0] += alignment.x[0]
        fit_x[:, 1] *= alignment.x[1]
        if self.edge_jump_interp is not None:
            fit_x[:, 1] = self.__add_edge_jump__(fit_x[:, 0], fit_x[:, 1])
        np.savetxt('XAS_Fit.dat', fit_x)
        if type != 'RIXS':
            print('Chi2:', float(np.dot(alignment.fun, alignment.fun)), flush=True)
            lsiter += 1
            return alignment.fun
        write_params(rixs=True, shift=alignment.x[0])
        self._execute_quanty()
        rixs = np.loadtxt('RIXS_Calc.dat')
        if rixs.shape[1] != self.expRIXS.shape[1]:
            raise ValueError('Calculated RIXS column count mismatch')
        calc_interp = np.column_stack([np.interp(self.expRIXS[:, 0], rixs[:, 0], rixs[:, j])
                                      for j in range(1, rixs.shape[1])])
        amplitude, _ = nnls(calc_interp.ravel()[:, None], self.expRIXS[:, 1:].ravel())
        fit_r = rixs.copy()
        fit_r[:, 1:] *= amplitude[0]
        np.savetxt('RIXS_Fit.dat', fit_r)
        np.savetxt('RIXS_Exp_Trimmed.dat', self.expRIXS)
        diff_r = (amplitude[0] * calc_interp - self.expRIXS[:, 1:]).ravel() / len(self.expRIXS)
        xerr = float(np.dot(diff_x, diff_x))
        rerr = float(np.dot(diff_r, diff_r) / (self.expRIXS.shape[1] - 1))
        if lsiter == 1:
            initialXAS = max(xerr, 1e-30)
            initialRIXS = max(rerr, 1e-30)
        chi = 0.5 * xerr / initialXAS + 0.5 * rerr / initialRIXS
        print('Diff XAS', xerr, 'Diff RIXS', rerr, 'Diff weighted', chi, flush=True)
        lsiter += 1
        return chi

    def _execute_quanty(self):
        command = self.__get_quanty_command__()
        proc = subprocess.run([command, str(self.quanty_file)], check=False)
        if proc.returncode:
            raise RuntimeError(f'Quanty failed with exit code {proc.returncode}')

    def __fit_pars__(self, type):
        global lsiter
        params = lmfit.Parameters()
        for name, value, low, high, vary in self.par_list:
            if vary:
                params.add(name, value=value, min=low, max=high)
        lsiter = 1
        minimizer = lmfit.Minimizer(self.__quanty_res__, params,
                                    fcn_args=(self.par_list, type))
        result = minimizer.minimize(method='powell', params=params,
                                    options={'xtol': 1e-12})
        print('Final values:', result.params, flush=True)
        return result

    def fit(self, type):
        return self.__fit_pars__(type)

    def export_pars(self, path='ExportedPars.csv', ignore_pars=None):
        import csv
        ignored = set(ignore_pars or [])
        with open(path, 'w', newline='') as f:
            writer = csv.writer(f)
            writer.writerow(['Parameter', 'Value'])
            for name, value, *_ in self.par_list:
                if name not in ignored:
                    writer.writerow([name, value])

# Independent original single-state Powell fits followed by population fitting.
# This extension deliberately does NOT override QuantyLF.__quanty_res__ or
# QuantyLF.__fit_pars__. The original single-state code is unchanged.
import os as _multi_os
import shutil as _multi_shutil
import multiprocessing as _multi_mp
import traceback as _multi_traceback
import csv as _multi_csv
from pathlib import Path as _MultiPath
from scipy.optimize import minimize as _multi_minimize, linprog as _multi_linprog, least_squares as _multi_least_squares


class _MultiFinalSingle(QuantyLF):
    """Original Powell routine plus one final calculation at its accepted point."""
    def __fit_pars__(self, type):
        params = lmfit.Parameters()
        for row in self.par_list:
            if row[4] == 1:
                params.add(row[0], value=row[1], min=row[2], max=row[3])
        global lsiter
        lsiter = 1
        minimizer = lmfit.Minimizer(self.__quanty_res__, params,
                                   fcn_args=(self.par_list, type))
        result = minimizer.minimize(method='powell', params=params,
                                    options={'xtol': 1e-12})
        print('Final values:', result.params, flush=True)
        # Powell's last trial need not be its accepted optimum. Recalculate
        # with accepted parameters so ParVals.txt, XAS_Calc.dat, XAS_Fit.dat
        # and RIXS files all refer to the SAME final Hamiltonian.
        self.__quanty_res__(result.params, self.par_list, type)
        self.final_parameters = {k: p.value for k,p in result.params.items()}
        return result


def _multi_single_worker(config, directory, result_queue):
    """One full, original QuantyLF.fit() in an isolated process/directory."""
    try:
        _multi_os.chdir(directory)
        obj = _MultiFinalSingle()
        obj.par_list = config['parameters']
        obj.file_par_dict = {}
        obj.par_file = 'ParVals.txt'
        obj.quanty_file = config['case']
        obj.quanty_command = config['commands']
        obj.platform = config['platform']
        obj.edge_jump_interp = config['edge_jump']
        obj.expXAS = config['xas']
        if config['rixs'] is not None:
            obj.expRIXS = config['rixs']
        print(f"\n==== START independent oxy={config['oxy']} Powell fit ====", flush=True)
        # Calls the ORIGINAL single-state Powell optimization and residual.
        obj.fit(config['mode'])
        # Save accepted final Hamiltonian values; the original single code
        # has just recalculated and written the corresponding final spectra.
        with open('Accepted_Parameters.txt', 'w') as f:
            for name, value in obj.final_parameters.items():
                f.write(f'{name} {value}\n')
        result_queue.put(('done', config['oxy'], obj.final_parameters))
    except BaseException:
        result_queue.put(('error', config['oxy'], _multi_traceback.format_exc()))


class MultiQuantyLF(QuantyLF):
    """Automate separate single-state LFMT fits, then optimize weights ONLY.

    Hamiltonian parameters are NEVER modified during population optimization.
    fit('XAS') and fit('RIXS') retain the original input-script interface.
    """
    def __init__(self, output_dir='MultiLFMT_output'):
        super().__init__()
        self.states = []
        self.output_dir = _MultiPath(output_dir).resolve()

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
            raise ValueError('Duplicate oxidation state')
        if delta_bounds is not None and not delta_bounds[0] <= delta <= delta_bounds[1]:
            raise ValueError('Delta outside bounds')
        if weight is None:
            weight_bounds = [0., 1.] if weight_bounds is None else weight_bounds
            weight = (weight_bounds[0] + weight_bounds[1]) / 2
        if not np.isfinite(weight) or not 0 <= weight <= 1:
            raise ValueError('Weight must be in [0,1]')
        if weight_bounds is not None and not (0 <= weight_bounds[0] <= weight <= weight_bounds[1] <= 1):
            raise ValueError('Weight outside bounds')
        self.states.append(dict(oxy=oxy, delta=delta, delta_bounds=delta_bounds,
                                weight=weight, weight_bounds=weight_bounds))

    def add_par(self, name, init_val, interv=None, from_file=True):
        if name in ('oxy', 'Delta'):
            raise ValueError('Set oxy and Delta with add_oxidation_state')
        return super().add_par(name, init_val, interv, from_file)

    def _optimize_weights(self, xmat, xobs, rmat=None, robs=None):
        w = np.array([s['weight'] for s in self.states], dtype=float)
        fixed = [i for i,s in enumerate(self.states) if s['weight_bounds'] is None]
        free = [i for i,s in enumerate(self.states) if s['weight_bounds'] is not None]
        remaining = 1. - w[fixed].sum()
        bounds = [self.states[i]['weight_bounds'] for i in free]
        if remaining < -1e-9 or sum(b[0] for b in bounds) > remaining+1e-9 or sum(b[1] for b in bounds) < remaining-1e-9:
            raise ValueError('Weights/bounds cannot sum to one')
        def scale(mat, obs, weights):
            pred = mat @ weights
            return max(0., float(np.dot(pred,obs)/max(np.dot(pred,pred),1e-30)))
        def loss(weights):
            ax = scale(xmat,xobs,weights)
            ex = np.mean((ax*(xmat@weights)-xobs)**2)
            if rmat is None:
                return float(ex)
            ar = scale(rmat,robs,weights)
            er = np.mean((ar*(rmat@weights)-robs)**2)
            return float(.5*ex/max(np.mean(xobs**2),1e-30) +
                         .5*er/max(np.mean(robs**2),1e-30))
        if not free:
            if abs(remaining) > 1e-8:
                raise ValueError('Fixed weights must sum to one')
        elif len(free) == 1:
            w[free[0]] = remaining
        else:
            feasible = _multi_linprog(np.zeros(len(free)), A_eq=np.ones((1,len(free))),
                                      b_eq=[remaining], bounds=bounds, method='highs')
            if not feasible.success:
                raise ValueError('Infeasible weights')
            initial = w[free]
            if abs(initial.sum()-remaining) > 1e-8:
                initial = feasible.x
            def fun(v):
                trial = w.copy()
                trial[free] = v
                return loss(trial)
            res = _multi_minimize(fun,initial,method='SLSQP',bounds=bounds,
                                  constraints=[{'type':'eq','fun':lambda v:v.sum()-remaining}],
                                  options={'ftol':1e-12,'maxiter':500})
            if not res.success:
                raise RuntimeError(f'Weight optimizer failed: {res.message}')
            w[free] = res.x
        return w,scale(xmat,xobs,w),(scale(rmat,robs,w) if rmat is not None else None),loss(w)

    def fit(self, type):
        if type not in ('XAS','RIXS') or not self.states:
            raise ValueError('Choose XAS/RIXS and add oxidation states')
        if _multi_os.name != 'posix' or _multi_os.uname().sysname != 'Linux':
            raise RuntimeError('This unguarded input-script version requires Linux fork')
        root = self.output_dir
        root.mkdir(parents=True,exist_ok=True)
        src = _MultiPath(str(self.quanty_file)).resolve()
        if not src.is_file():
            raise FileNotFoundError(f'Quanty case missing: {src}')
        cmd = self.__get_quanty_command__()
        if '/' in str(cmd) or '\\' in str(cmd):
            cmd = str(_MultiPath(cmd).resolve())
        commands = dict(self.quanty_command)
        commands[self.platform] = cmd
        ctx = _multi_mp.get_context('fork')
        events = ctx.Queue()
        workers = []
        for state in self.states:
            oxy = state['oxy']
            folder = root / f'oxy{oxy}'
            folder.mkdir(parents=True,exist_ok=True)
            _multi_shutil.copy2(src,folder/src.name)
            if (src.parent/'utils').is_dir():
                _multi_shutil.copytree(src.parent/'utils',folder/'utils',dirs_exist_ok=True)
            pars = [list(p) for p in self.par_list]
            pars.append(['oxy',oxy,0,0,0])
            bounds = state['delta_bounds']
            pars.append(['Delta',state['delta'],bounds[0] if bounds else 0,
                         bounds[1] if bounds else 0,int(bounds is not None)])
            cfg = dict(oxy=oxy, parameters=pars,case=src.name,
                       commands=commands,platform=self.platform,
                       edge_jump=self.edge_jump_interp,xas=self.expXAS,
                       rixs=getattr(self,'expRIXS',None),mode=type)
            proc = ctx.Process(target=_multi_single_worker,args=(cfg,str(folder),events))
            proc.start()
            workers.append(proc)
        try:
            completed = {}
            while len(completed) < len(self.states):
                try:
                    status,oxy,details = events.get(timeout=10)
                except __import__('queue').Empty:
                    if any(not p.is_alive() and self.states[i]['oxy'] not in completed for i,p in enumerate(workers)):
                        raise RuntimeError('A single-state worker exited without returning a result')
                    continue
                if status == 'error':
                    raise RuntimeError(f'Single-state oxy {oxy} failed:\n{details}')
                completed[oxy] = details
            # All Hamiltonian optimizations are COMPLETE. From here onward,
            # Quanty is NEVER called and no Hamiltonian parameter is changed.
            xas = [np.loadtxt(root/f'oxy{s["oxy"]}'/'XAS_Calc.dat') for s in self.states]
            grid = self.expXAS[:,0]
            obs = self.expXAS[:,1]
            edge = self.edge_jump_interp(grid) if self.edge_jump_interp is not None else np.zeros_like(obs)
            target = obs-edge
            def matrix(shift):
                return np.column_stack([np.interp(grid,sp[:,0]+shift,sp[:,1]) for sp in xas])
            initial = grid[np.argmax(obs)]-np.mean([sp[np.argmax(sp[:,1]),0] for sp in xas])
            def alignment_res(v):
                mat = matrix(v[0])
                weights,amp,_,_ = self._optimize_weights(mat,target)
                return amp*(mat@weights)-target
            shift = float(_multi_least_squares(alignment_res,[initial],max_nfev=100).x[0])
            xm = matrix(shift)
            rm = robs = None
            if type == 'RIXS':
                rixs = [np.loadtxt(root/f'oxy{s["oxy"]}'/'RIXS_Calc.dat') for s in self.states]
                if any(sp.shape[1] != self.expRIXS.shape[1] for sp in rixs):
                    raise ValueError('Calculated RIXS columns differ from experiment')
                robs = self.expRIXS[:,1:].ravel()
                rm = np.column_stack([np.column_stack([
                    np.interp(self.expRIXS[:,0],sp[:,0],sp[:,j])
                    for j in range(1,sp.shape[1])]).ravel() for sp in rixs])
            weights,ax,ar,chi2 = self._optimize_weights(xm,target,rm,robs)
            np.savetxt(root/'XAS_Fit.dat',np.column_stack((grid,ax*(xm@weights)+edge)))
            if rm is not None:
                np.savetxt(root/'RIXS_Fit.dat',np.column_stack((self.expRIXS[:,0],
                           (ar*(rm@weights)).reshape(self.expRIXS[:,1:].shape))))
            with (root/'Weights_And_Chi2.txt').open('w') as f:
                f.write(f'Chi2 {chi2:.16g}\nEnergyShift {shift:.16g}\n')
                for state,w in zip(self.states,weights):
                    f.write(f'Weight_oxy{state["oxy"]} {w:.16g}\n')
                    f.write(f'# Accepted Hamiltonian oxy{state["oxy"]}\n')
                    for name, value in completed[state['oxy']].items():
                        f.write(f'{name}_oxy{state["oxy"]} {value}\n')
            print('Independent Powell fits completed; Hamiltonian parameters frozen.',flush=True)
            print('Final weights:',dict(zip([s['oxy'] for s in self.states],weights)),flush=True)
            print('Combined Chi2:',chi2,flush=True)
            return dict(weights=dict(zip([s['oxy'] for s in self.states],weights)),chi2=chi2)
        finally:
            for p in workers:
                p.join(timeout=5)
                if p.is_alive():
                    p.terminate()
                    p.join()
