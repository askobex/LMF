# Multi-Oxidation-State Parallel Mode Fix Summary

## Overview
Fixed QuantyLF's parallel mode for multi-oxidation-state calculations to properly handle both XAS and RIXS spectral computations.

## Issues Fixed

### 1. File Copying Bug (Commit a5f0e49)
**Problem**: Parallel calculations failed with "are the same file" error
```
✗ Oxidation state 2.0: '/path/to/file.lua' and '/path/to/file.lua' are the same file
```

**Root Cause**: Path object + `os.path.join()` logic caused src and destination to be identical:
- When `self.quanty_file` is a Path object (from importlib.resources)
- `os.path.join(temp_dir, self.quanty_file)` returns `self.quanty_file` unchanged (absolute paths take precedence)

**Solution**:
- Convert Path to string with `str()`
- Check if path is absolute with `os.path.isabs()`
- Extract only filename with `os.path.basename()`
- Properly construct destination path

### 2. Missing Utils Directory (Commit a5f0e49)
**Problem**: Lua scripts failed with "cannot open file" for `slater_integrals.lua`

**Root Cause**: Only main Quanty script was copied to temp directories
- Lua `require()` looks for modules in `package.path`
- `utils/slater_integrals.lua` was not accessible from temp directory

**Solution**:
- Use `shutil.copytree()` to copy entire utils directory to temp
- Preserves directory structure needed by Lua `require()`

### 3. Lua Path Resolution Error (Commit a5f0e49)
**Problem**: Lua scripts failed with "attempt to concatenate local 'spath_win' (a nil value)"

**Root Cause**: `addRelPath()` function in Lua scripts returned nil when no path separators found
- `string.match()` returns nil if pattern doesn't match
- When script runs in current directory, no path separators exist
- Nil concatenation caused error

**Solution**:
- Added nil check in `addRelPath()` function across all case files
- If no path found, default to empty string

### 4. Parameter File Naming (Commit 2ba9266)
**Problem**: Lua scripts failed with "cannot open file 'ParVals.txt' (No such file or directory)"

**Root Cause**: Parallel code created `ParVals_oxy{value}.txt` but Lua scripts hardcoded to read `ParVals.txt`

**Solution**:
- Changed parameter file name to `ParVals.txt` in all parallel workers
- Each worker runs in isolated temp directory, so filename collision not an issue

### 5. RIXS Parameter Filtering (Commit a14047c)
**Problem**: RIXS calculations failed with "RIXS_Calc.dat not found"

**Root Cause**: Original parameter filtering excluded RIXS parameters
- Lua script checks for RIXS parameter: `if (pars[i].name == "RIXS") then doRIXS = true`
- Without parameter, Lua script skipped RIXS calculation
- Code logic was: `if name != "RIXS" and not name.startswith('OxyWeight_')`

**Solution**:
- Changed filtering to only exclude OxyWeight_ parameters
- Keep RIXS parameter so Lua script knows to calculate RIXS

### 6. Sequential RIXS Processing Removal (Commit b4b0aee)
**Problem**: Unnecessary sequential RIXS recalculation after parallel phase

**Root Cause**: 
- Code tried to recalculate RIXS sequentially after parallel calculations completed
- This was redundant since RIXS is calculated in parallel phase with latest fixes
- Sequential code had broken path handling and parameter file naming

**Solution**:
- Removed sequential RIXS processing code
- Load RIXS from parallel results: `result['rixs_calc']`
- Simplified RIXS handling to just copy from results_dict

## Parallel Workflow

```
1. Build parameter list for all oxidation states
   ↓
2. Create tasks for each oxidation state (XAS + optional RIXS)
   ↓
3. Execute in parallel using ProcessPoolExecutor
   Each worker:
   - Creates isolated temp directory
   - Copies Quanty script + utils directory
   - Writes parameter file (ParVals.txt)
   - Runs Quanty for XAS calculation
   - Runs Quanty for RIXS calculation (if requested)
   - Loads both XAS_Calc.dat and RIXS_Calc.dat
   - Returns results dict
   ↓
4. Collect results from all workers
   ↓
5. Process results in original order
   - Load XAS/RIXS from each oxidation state
   - Align to experimental spectrum
   - Collect for blending
   ↓
6. Blend spectra from all oxidation states using weights
   ↓
7. Compute residuals for fitting
```

## Modified Files

- `src/QuantyLF/QuantyLF.py`
  - Fixed path handling in `_run_single_oxidation_state()` (lines 352-365)
  - Added utils directory copying (lines 365-370)
  - Fixed parameter file naming (line 373)
  - Fixed RIXS parameter filtering (line 376)
  - Removed sequential RIXS processing, use parallel results (lines 554-563)

- 7 Lua case files (Oh_3d.lua, D3h_3d.lua, D4h_3d.lua, D4ha_3d.lua, D4hb_3d.lua, Td_3d.lua, Oh_XMCD.lua)
  - Added nil check in `addRelPath()` function

## Testing

The fix was validated with actual parallel calculations that show:
- ✓ Both oxidation states execute successfully in parallel
- ✓ XAS calculations complete without errors
- ✓ RIXS calculations complete without errors
- ✓ Results are properly loaded and blended
- ✓ Fitting proceeds without intermediate errors

## Commits

1. `a5f0e49` - Fix parallel mode Lua script issues (paths, utils, nil checks)
2. `2ba9266` - Fix parameter file naming
3. `a14047c` - Include RIXS parameters in parallel calculations
4. `b4b0aee` - Remove sequential RIXS processing, use parallel results instead
