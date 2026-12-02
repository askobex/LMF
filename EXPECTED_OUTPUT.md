# Expected Output After RIXS Fix

## What You'll See in py*.out

### BEFORE THE FIX (BROKEN)
```
>>> PHASE 1: Running XAS calculations in parallel...
  DEBUG: ParVals.txt for oxy=2.0:
    oxy 2.0
    XAS 0
  ✓ Oxidation state 2.0: XAS calculation completed

>>> PHASE 2: Processing XAS results...
  Loaded XAS spectrum (shape: (2000, 2))
  XAS energy shift: -1.2345, amplitude: 0.9876

>>> PHASE 3: Running RIXS calculations in parallel...

>>> PHASE 4: Processing RIXS results...
  ✗ Oxidation state 2.0: Failed to load XAS for oxy=2.0: not found
  ✗ Oxidation state 3.0: Failed to load XAS for oxy=3.0: not found

>>> Blending 2 oxidation state spectra...
  Chi2 (XAS): 7.5264e+00
  
  (WARNING: RIXS blending is skipped - no RIXS data!)
```

### AFTER THE FIX (WORKING)
```
>>> PHASE 1: Running XAS calculations in parallel...

Using 2 parallel workers...

  DEBUG: ParVals.txt for oxy=2.0:
    oxy 2.0
    Vt2g -0.78708
    Veg 1.18062
    Gamma1 1.0
    XAS 0
  
  >>> Running Quanty for oxy=2.0...
  
  ################################################################################
  # Quanty calculation output for oxy=2.0
  ################################################################################
  
  Finished calculating the spectra
  Timing results
  Total_time | NumberOfRuns | Running | Name
  0:00:15 | 1 | 0 | LF_RIXS
  
  DEBUG: Quanty output for oxy=2.0:
    - XAS_Calc.dat (12345 bytes)
  
  ✓ Oxidation state 2.0: XAS calculation completed

  DEBUG: ParVals.txt for oxy=3.0:
    oxy 3.0
    Vt2g -0.78708
    Veg 1.18062
    Gamma1 1.0
    XAS 0
  
  >>> Running Quanty for oxy=3.0...
  
  ################################################################################
  # Quanty calculation output for oxy=3.0
  ################################################################################
  
  Finished calculating the spectra
  Timing results
  Total_time | NumberOfRuns | Running | Name
  0:00:15 | 1 | 0 | LF_RIXS
  
  DEBUG: Quanty output for oxy=3.0:
    - XAS_Calc.dat (12345 bytes)
  
  ✓ Oxidation state 3.0: XAS calculation completed

>>> PHASE 2: Processing XAS results...

  >>> Processing XAS for oxidation state 1/2: oxy=2.0
    Loaded XAS spectrum (shape: (2000, 2))
    XAS energy shift: -1.2345, amplitude: 0.9876

  >>> Processing XAS for oxidation state 2/2: oxy=3.0
    Loaded XAS spectrum (shape: (2000, 2))
    XAS energy shift: -0.5678, amplitude: 1.0234

>>> PHASE 3: Running RIXS calculations in parallel...

Using 2 parallel workers...

  DEBUG: ParVals.txt for oxy=2.0:
    oxy 2.0
    Vt2g -0.78708
    Veg 1.18062
    Gamma1 1.0
    RIXS 849.3576
    XAS 0
  
  >>> Running Quanty for oxy=2.0...
  
  ################################################################################
  # Quanty calculation output for oxy=2.0
  ################################################################################
  
  Finished calculating the spectra
  Timing results
  Total_time | NumberOfRuns | Running | Name
  0:01:27 | 1 | 0 | LF_RIXS
  
  DEBUG: Quanty output for oxy=2.0:
    - XAS_Calc.dat (12345 bytes)
    - RIXS_Calc.dat (67890 bytes)
  
  ✓ Oxidation state 2.0: RIXS calculation completed

  DEBUG: ParVals.txt for oxy=3.0:
    oxy 3.0
    Vt2g -0.78708
    Veg 1.18062
    Gamma1 1.0
    RIXS 847.8912
    XAS 0
  
  >>> Running Quanty for oxy=3.0...
  
  ################################################################################
  # Quanty calculation output for oxy=3.0
  ################################################################################
  
  Finished calculating the spectra
  Timing results
  Total_time | NumberOfRuns | Running | Name
  0:01:27 | 1 | 0 | LF_RIXS
  
  DEBUG: Quanty output for oxy=3.0:
    - XAS_Calc.dat (12345 bytes)
    - RIXS_Calc.dat (67890 bytes)
  
  ✓ Oxidation state 3.0: RIXS calculation completed

>>> PHASE 4: Processing RIXS results...

  >>> Processing RIXS for oxidation state 1/2: oxy=2.0
    Loaded RIXS spectrum (shape: (2000, 2))

  >>> Processing RIXS for oxidation state 2/2: oxy=3.0
    Loaded RIXS spectrum (shape: (2000, 2))

>>> Blending 2 oxidation state spectra...
  Blending RIXS spectra...
  RIXS amplitude scaling: 0.9856
  Chi2 (XAS): 7.5264e+00
  Chi2 (RIXS): 3.2156e+01
  Normalized XAS difference: 1.2345e+00
  Normalized RIXS difference: 1.8762e+00
  Weighted difference: 1.5554e+00
```

## Key Differences to Look For

### Output Files Created ✓

**Before (BROKEN):**
```
XAS_Fit_oxy2.dat
XAS_Fit_oxy3.dat
XAS_Fit_Blended.dat
ParVals_iteration_checkpoint.txt
ParVals_oxy2_checkpoint.txt
ParVals_oxy3_checkpoint.txt
(no RIXS files!)
```

**After (WORKING):**
```
XAS_Fit_oxy2.dat
XAS_Fit_oxy3.dat
XAS_Fit_Blended.dat
RIXS_Fit_oxy2.dat        ← NEW!
RIXS_Fit_oxy3.dat        ← NEW!
RIXS_Fit_Blended.dat     ← NEW!
ParVals_iteration_checkpoint.txt
ParVals_oxy2_checkpoint.txt
ParVals_oxy3_checkpoint.txt
```

### Quanty Output ✓

**Before (BROKEN):**
- No Quanty output visible in PHASE 3
- No "Running Quanty" messages
- Quanty processes may have crashed silently

**After (WORKING):**
- Quanty output visible in py*.out for both phases
- "Running Quanty for oxy=X..." messages
- Quanty calculation timing shown
- File sizes of output files shown

### Error Messages ✓

**Before (BROKEN):**
```
✗ Oxidation state 2.0: Failed to load XAS for oxy=2.0: not found
✗ Oxidation state 3.0: Failed to load XAS for oxy=3.0: not found
```

**After (WORKING):**
```
✓ Oxidation state 2.0: XAS calculation completed
✓ Oxidation state 3.0: XAS calculation completed

✓ Oxidation state 2.0: RIXS calculation completed
✓ Oxidation state 3.0: RIXS calculation completed
```

## Debug Output Explained

### ParVals.txt Content
```
DEBUG: ParVals.txt for oxy=2.0:
  oxy 2.0              ← Oxidation state value
  Vt2g -0.78708        ← Crystal field parameter
  Veg 1.18062          ← Crystal field parameter
  Gamma1 1.0           ← Broadening parameter
  RIXS 849.3576        ← RIXS resonance energy (shifted!)
  XAS 0                ← THE FIX: Tells Quanty to calculate XAS
```

The key line is `XAS 0` - this was MISSING before the fix!

### Quanty Output Files
```
DEBUG: Quanty output for oxy=2.0:
  - XAS_Calc.dat (12345 bytes)       ← XAS calculation result
  - RIXS_Calc.dat (67890 bytes)      ← RIXS calculation result
```

If you see both files, Quanty ran successfully!

If you see only XAS_Calc.dat or no files, there's still an issue.

## Verification Steps

1. **Check for Quanty output in py*.out**
   - Should see "Running Quanty for oxy=2.0" etc.
   - Should see Quanty calculation messages
   - Should NOT see separate quanty_oxy*.log files referenced

2. **Check for RIXS output files**
   - Look for RIXS_Fit_oxy2.dat, RIXS_Fit_oxy3.dat
   - Look for RIXS_Fit_Blended.dat
   - Use `ls -lrt` to see files in order of creation

3. **Check file sizes**
   - In DEBUG output, should see reasonable file sizes
   - XAS files typically 10-20 KB
   - RIXS files typically 30-100 KB
   - Zero-size files indicate Quanty didn't produce output

4. **Check for RIXS blending**
   - Should see "Blending RIXS spectra..." message
   - Should see RIXS chi2 value printed
   - Should see weighted difference calculation

5. **Check for no errors**
   - Should NOT see "Failed to load XAS"
   - Should NOT see "Failed to load RIXS"
   - Should NOT see separate .log files

## Troubleshooting

### If RIXS files are NOT created:

1. Check py*.out for Quanty output
2. Look for error messages from Quanty
3. Verify ParVals.txt shows `XAS 0` line
4. Check if RIXS parameter is in ParVals.txt (should be there!)

### If Quanty crashes:

1. Check output for error messages
2. Verify all parameter values are valid numbers
3. Try single oxidation state first to isolate issue
4. Check Quanty script exists and is readable

### If RIXS blending is skipped:

This means RIXS files weren't loaded (Phase 4 found empty list)
1. Check Phase 4 for error messages
2. Verify RIXS files exist in working directory
3. Check file sizes are non-zero

## Success Criteria

✅ All checkpoints:
- [ ] "Running Quanty" messages appear for each oxidation state
- [ ] "RIXS calculation completed" messages (not errors)
- [ ] RIXS_Fit_oxy*.dat files created
- [ ] RIXS_Fit_Blended.dat created
- [ ] "Blending RIXS spectra..." message in final phase
- [ ] Chi2 values printed for both XAS and RIXS
- [ ] No "Failed to load" errors
- [ ] All output in single py*.out file (no separate .log files)

---

**Expected Timing**: Each Quanty run takes 15-30 seconds, so full iteration takes 1-2 minutes for 2 oxidation states.

**Questions?** Check the other documentation files included in the fix.
