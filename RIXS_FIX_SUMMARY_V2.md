# RIXS Multi-Oxidation Fix - Comprehensive Summary

## Problem Analysis

### Symptoms Observed
1. RIXS calculations in multi-oxidation mode failed with error:
   ```
   Failed to load XAS for oxy=2.0: XAS_Calc.dat not found
   ```

2. Quanty processes were running but producing NO output files
   - No `XAS_Calc.dat`
   - No `RIXS_Calc.dat`

3. Checkpoint files showed parameter files were created but Quanty wasn't generating output

4. User reported: "i did not see the two oxy files for RIXS" and "RIXS data are not saved"

### Root Cause Identified

**The XAS parameter was NOT being written to ParVals.txt during RIXS calculations.**

The Lua Quanty script has this check:
```lua
doXAS = false
for i = 1, #pars do
    if (pars[i].name == "XAS") then
        doXAS = true
    end
end

if (doXAS) then
    -- Calculate XAS
end
```

The script ONLY calculates XAS if it finds a parameter named `"XAS"` in the ParVals file. 

In the Python code (`_run_single_oxidation_state`), the logic was:
```python
# Write broadening parameters
self.__write_broadening_to_file__(f, "XAS")
self.__write_broadening_to_file__(f, "RIXS")
# Only skip RIXS if not using it
if not use_rixs:
    f.write("XAS 0\n")  # <- Only written for XAS-only calculations!
```

**When calculating RIXS (use_rixs=True), the `"XAS 0"` line was NOT written!**

This caused Quanty to:
1. Skip XAS calculation (doXAS remained false)
2. Try to calculate RIXS anyway
3. But RIXS calculation depends on XAS being calculated first
4. Produce no output files at all

Then the Python code tried to load `XAS_Calc.dat` and failed, which blocked the entire calculation before it could even try RIXS.

## Solution Implemented

### Core Fix
**Always write the `"XAS 0"` parameter to ParVals.txt**, regardless of whether we're calculating RIXS or XAS-only:

```python
# Write broadening parameters
self.__write_broadening_to_file__(f, "XAS")
self.__write_broadening_to_file__(f, "RIXS")
# Always enable XAS calculation (Quanty needs this parameter to calculate XAS)
f.write("XAS 0\n")  # <- Now always written
```

This ensures:
1. Quanty finds the `"XAS"` parameter
2. Sets `doXAS = true` in Lua
3. Calculates XAS
4. Produces `XAS_Calc.dat`
5. Then can optionally calculate RIXS if the `"RIXS"` parameter is present

### How It Works in RIXS Mode
When using RIXS with multi-oxidation:

1. **Phase 1**: Calculate XAS for all oxidation states in parallel
   - ParVals.txt contains: `oxy`, `RIXS`, broadening, `XAS 0`
   - Quanty: calculates XAS → produces `XAS_Calc.dat`
   - Python: loads `XAS_Calc.dat`, aligns to experimental, computes shifts

2. **Phase 2**: Process XAS results, compute energy shifts

3. **Phase 3**: Calculate RIXS for all oxidation states in parallel
   - ParVals.txt contains: `oxy`, `RIXS` (shifted), broadening, `XAS 0`
   - Quanty: calculates both XAS (for reference) and RIXS → produces `XAS_Calc.dat` AND `RIXS_Calc.dat`
   - Python: loads both files, extracts RIXS spectrum

4. **Phase 4**: Process RIXS results, blend with weights

5. **Final**: Blend XAS and RIXS across oxidation states

### Enhanced Debugging
Added comprehensive debugging output to diagnose future issues:

1. **ParVals.txt Content Logging**
   ```
   DEBUG: ParVals.txt for oxy=2.0:
     oxy 2.0
     RIXS 848.1234
     Gamma1 1.0
     XAS 0
   ```
   Shows exactly what parameters are being sent to Quanty

2. **Quanty Output Files Logging**
   ```
   DEBUG: Quanty output for oxy=2.0:
     - XAS_Calc.dat (12345 bytes)
     - RIXS_Calc.dat (67890 bytes)
     - quanty_oxy2.log (5000 bytes)
   ```
   Shows what files Quanty actually produced

3. **sys.stdout.flush() Calls**
   - Ensures print statements appear immediately
   - Critical for parallel process output ordering

## Files Changed

### src/QuantyLF/QuantyLF.py

1. **Line 383-401** (_run_single_oxidation_state method):
   - Changed: `if not use_rixs: f.write("XAS 0\n")` 
   - To: Always write `f.write("XAS 0\n")`
   - Added: Debug output showing ParVals.txt content

2. **Line 404-429** (checkpoint file writing):
   - Added: `f.write("XAS 0\n")` to checkpoint file for consistency
   - This helps track what parameters were used for each oxidation state

3. **Line 517-532** (finally block):
   - Enhanced: Detailed file listing from temp_dir
   - Shows file names and sizes for each Quanty run
   - Added: Better error message formatting

4. **Line 677-754** (PHASE 3 & 4):
   - Added: Debug print statements
   - Added: sys.stdout.flush() calls
   - Better output tracking for parallel calculations

## Testing Strategy

To verify the fix works:

1. **Single RIXS Calculation**
   - Run fitting with `quantyLF.fit('RIXS')` for multi-oxidation
   - Check that XAS and RIXS output files are created
   - Verify debug output shows proper ParVals.txt content

2. **Monitor Output Files**
   - Look for RIXS_Fit_oxy2.dat, RIXS_Fit_oxy3.dat in working directory
   - Check file sizes (should be non-zero)
   - Compare with XAS_Fit_oxy*.dat files

3. **Check Quanty Logs**
   - Examine Quanty_oxy*.log files
   - Should show successful XAS and RIXS calculations
   - No errors about missing parameters

4. **Verify Blending**
   - RIXS_Fit_Blended.dat should be created
   - Should contain blended spectrum from multiple oxidation states

## Expected Behavior After Fix

### Before Fix
```
>>> PHASE 1: Running XAS calculations in parallel...
  ✓ Oxidation state 2.0: XAS calculation completed
  ✓ Oxidation state 3.0: XAS calculation completed

>>> PHASE 2: Processing XAS results...
  ✓ Processed XAS for oxidation state 1/2
  ✓ Processed XAS for oxidation state 2/2

>>> PHASE 3: Running RIXS calculations in parallel...
>>> PHASE 4: Processing RIXS results...
  ✗ Oxidation state 2.0: Failed to load XAS for oxy=2.0: not found
  ✗ Oxidation state 3.0: Failed to load XAS for oxy=3.0: not found

>>> Blending 2 oxidation state spectra...
  (but calc_specs_rixs is empty, so no RIXS blending occurs)
```

### After Fix
```
>>> PHASE 1: Running XAS calculations in parallel...
  DEBUG: ParVals.txt for oxy=2.0:
    oxy 2.0
    XAS 0
  DEBUG: Quanty output for oxy=2.0:
    - XAS_Calc.dat (12345 bytes)
  ✓ Oxidation state 2.0: XAS calculation completed

>>> PHASE 2: Processing XAS results...
  ✓ Processed XAS for oxidation state 1/2
  ✓ Processed XAS for oxidation state 2/2

>>> PHASE 3: Running RIXS calculations in parallel...
  DEBUG: ParVals.txt for oxy=2.0:
    oxy 2.0
    RIXS 848.1234
    XAS 0
  DEBUG: Quanty output for oxy=2.0:
    - XAS_Calc.dat (12345 bytes)
    - RIXS_Calc.dat (67890 bytes)
  ✓ Oxidation state 2.0: RIXS calculation completed

>>> PHASE 4: Processing RIXS results...
  ✓ Processing RIXS for oxidation state 1/2: oxy=2.0
  ✓ Processing RIXS for oxidation state 2/2: oxy=3.0

>>> Blending 2 oxidation state spectra...
  Blending RIXS spectra...
  Chi2 (XAS): ...
  Chi2 (RIXS): ...
  Weighted difference: ...
```

## Impact on Other Calculations

- **Single oxidation state XAS**: No change (always worked)
- **Single oxidation state RIXS**: No change (always worked) 
- **Multi-oxidation XAS**: No change (doesn't use RIXS)
- **Multi-oxidation RIXS**: **FIXED** (this was broken)

## Related Issues

The fix addresses the core issue reported by the user:
- RIXS calculations not running in multi-oxidation mode
- No RIXS output files being created
- Error "Failed to load XAS" when trying RIXS
- Silent failure of RIXS blending (empty calc_specs_rixs list)

## Future Improvements

1. Add automatic recovery/retry if Quanty fails
2. Validate ParVals.txt before running Quanty
3. Check temp_dir file count before returning results
4. Add warnings if expected files are missing
5. Consider keeping temp directories for failed runs (for debugging)

## Commit Information

**Commit Hash**: 779ec0b  
**Message**: "Add comprehensive debugging for multi-oxidation RIXS calculations"

Changes included both the core fix and enhanced debugging for future troubleshooting.
