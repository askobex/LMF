# RIXS Multi-Oxidation Calculation Flow Explanation

## Overview
The multi-oxidation RIXS calculation happens in 4 sequential phases:

```
Phase 1 (XAS)      →  Phase 2 (Align)   →  Phase 3 (RIXS)  →  Phase 4 (Blend & Fit)
Run XAS for all       Process results,      Calculate RIXS       Combine all results,
oxidation states      compute energy        for all oxidation     calculate residuals
in parallel           shifts                states in parallel    return to optimizer
```

## Phase 1: XAS Calculations
**Goal**: Calculate XAS spectrum for each oxidation state

**Input** (ParVals.txt for each oxidation state):
```
oxy 2.0
Vt2g -0.787
Veg 1.181
...other parameters...
Gamma1 1.0
XAS 0           ← THE KEY FIX: This was MISSING before
```

**Process**:
1. Python creates temporary directory for each oxidation state
2. Copies Quanty script and parameters to temp directory
3. Runs Quanty: `Quanty Oh_3d.lua`
4. Quanty Lua script reads ParVals.txt
5. Script checks: `if (pars[i].name == "XAS")` → finds it! → sets `doXAS = true`
6. Script calculates XAS → writes `XAS_Calc.dat`

**Output** (Quanty creates):
- `XAS_Calc.dat` - XAS spectrum
- Log file with calculation details

**Python processes**:
1. Loads `XAS_Calc.dat`
2. Aligns calculated peak to experimental peak
3. Computes shift: `energy_shift`
4. Computes amplitude: `amp`
5. Saves shift for later use in Phase 3

---

## Phase 2: Process XAS Results
**Goal**: Analyze XAS results and prepare for RIXS

**Input** (from Phase 1):
- XAS spectra for oxy=2.0, oxy=3.0
- Experimental XAS spectrum

**Process**:
1. For each oxidation state:
   - Load calculated XAS
   - Find peak positions (calculated vs experimental)
   - Compute energy shift to align peaks
   - Compute amplitude scaling to match height
   - Save shift: `shifts_and_amps[idx] = [energy_shift, amplitude]`

2. Example:
   ```
   oxy=2.0: energy_shift = -1.234 eV, amplitude = 0.95
   oxy=3.0: energy_shift = -0.567 eV, amplitude = 1.02
   ```

**Output**:
- Aligned XAS spectra saved as `XAS_Fit_oxy*.dat`
- Energy shifts stored in memory for Phase 3

---

## Phase 3: RIXS Calculations (THE FIXED PHASE)
**Goal**: Calculate RIXS spectrum at multiple resonance energies for each oxidation state

**Key Concept**: RIXS resonance energy must be aligned with XAS peak!

If XAS peak shifted by -1.234 eV, then RIXS resonance must also shift by -1.234 eV

**Input** (ParVals.txt for each oxidation state):
```
oxy 2.0
Vt2g -0.787
Veg 1.181
...other parameters...
Gamma1 1.0
RIXS 848.1234         ← User provided initial value
XAS 0                 ← THE FIX: This tells Quanty to calculate XAS
```

Wait! But we also need to shift RIXS energy! The code does this:
```python
shifted_rixs = parVals[i] - xas_shift
# If original RIXS = 848.1234 and shift = -1.234
# Then shifted_RIXS = 848.1234 - (-1.234) = 849.3574
```

**Updated ParVals.txt**:
```
oxy 2.0
Vt2g -0.787
Veg 1.181
...other parameters...
Gamma1 1.0
RIXS 849.3574         ← Shifted value
XAS 0                 ← Always present
```

**Process**:
1. Python creates temp directory for each oxidation state
2. Writes ParVals.txt with shifted RIXS energy
3. Runs Quanty: `Quanty Oh_3d.lua`
4. Quanty Lua script reads ParVals.txt
5. Script checks for `"XAS"` parameter → finds it → sets `doXAS = true`
6. Script checks for `"RIXS"` parameter → finds it → sets `doRIXS = true`
7. Script calculates BOTH:
   - XAS (for validation)
   - RIXS at the specified resonance energy
8. Writes output files:
   - `XAS_Calc.dat` - XAS spectrum (re-calculated)
   - `RIXS_Calc.dat` - RIXS response matrix

**Output** (Quanty creates):
- `XAS_Calc.dat` - Verification that XAS is still correct
- `RIXS_Calc.dat` - Response matrix where:
  - Column 1: Energy transfer (eV)
  - Columns 2+: Response at different polarizations/geometries

**Python processes**:
1. Loads `XAS_Calc.dat` (verification)
2. Loads `RIXS_Calc.dat` (the actual spectrum we want)
3. Stores in results dictionary
4. Repeats for each oxidation state

---

## Phase 4: Blend and Calculate Residuals
**Goal**: Combine spectra from multiple oxidation states and calculate fit quality

**Input** (from Phase 3):
- RIXS spectra: `rixs_oxy2`, `rixs_oxy3`
- Weights: `w2 = 0.667`, `w3 = 0.333`
- Experimental RIXS spectrum

**Process**:
1. **Blend RIXS**:
   ```
   blended_rixs = w2 * rixs_oxy2 + w3 * rixs_oxy3
   ```

2. **Interpolate to experimental grid**:
   - Calculated spectra might have different energy grid
   - Interpolate to match experimental grid
   - Preserve experimental energy axis

3. **Calculate residuals**:
   ```
   diff = blended_rixs - experimental_rixs
   chi2_rixs = sum(diff^2)
   ```

4. **Combine with XAS residuals**:
   ```
   chi2_total = 0.5 * (chi2_xas / initial_xas) + 0.5 * (chi2_rixs / initial_rixs)
   ```

5. **Return to optimizer**:
   - Optimizer uses this residual to refine parameters
   - Optimizer adjusts parameters
   - Next iteration repeats Phases 1-4 with new parameters

**Output**:
- `RIXS_Fit_Blended.dat` - Final blended spectrum
- Residual value (chi2) returned to optimizer
- Printed to console: chi2 values, normalized differences

---

## THE BUG AND THE FIX

### What Was Missing
In Phase 3, the code that wrote ParVals.txt had:
```python
# BEFORE (BROKEN):
if not use_rixs:
    f.write("XAS 0\n")
# When use_rixs=True, XAS 0 was NOT written!
```

### What Happened
1. ParVals.txt was missing the `"XAS"` parameter
2. Quanty Lua script couldn't find it
3. `doXAS` remained `false`
4. Quanty skipped XAS calculation
5. Quanty couldn't calculate RIXS without XAS
6. Quanty produced NO output files
7. Python tried to load `XAS_Calc.dat` → FileNotFoundError
8. Phase 3 failed → Phase 4 had no data → RIXS blending was skipped

### The Fix
```python
# AFTER (FIXED):
f.write("XAS 0\n")  # Always write this parameter
# Now Quanty finds XAS parameter
# doXAS = true
# XAS is calculated
# RIXS can then calculate
# Both output files are created
```

---

## Debug Output Example

### Before Fix (BROKEN)
```
>>> PHASE 3: Running RIXS calculations in parallel...
>>> PHASE 4: Processing RIXS results...
  ✗ Oxidation state 2.0: Failed to load XAS for oxy=2.0: not found
  ✗ Oxidation state 3.0: Failed to load XAS for oxy=3.0: not found
```

### After Fix (WORKING)
```
>>> PHASE 3: Running RIXS calculations in parallel...
  DEBUG: ParVals.txt for oxy=2.0:
    oxy 2.0
    RIXS 849.3574
    Gamma1 1.0
    XAS 0
  DEBUG: Quanty output for oxy=2.0:
    - XAS_Calc.dat (12345 bytes)
    - RIXS_Calc.dat (67890 bytes)
  ✓ Oxidation state 2.0: RIXS calculation completed
  
  DEBUG: ParVals.txt for oxy=3.0:
    oxy 3.0
    RIXS 847.8912
    Gamma1 1.0
    XAS 0
  DEBUG: Quanty output for oxy=3.0:
    - XAS_Calc.dat (12345 bytes)
    - RIXS_Calc.dat (67890 bytes)
  ✓ Oxidation state 3.0: RIXS calculation completed

>>> PHASE 4: Processing RIXS results...
  ✓ Processing RIXS for oxidation state 1/2: oxy=2.0
    Loaded RIXS spectrum (shape: (2000, 2))
  ✓ Processing RIXS for oxidation state 2/2: oxy=3.0
    Loaded RIXS spectrum (shape: (2000, 2))

>>> Blending 2 oxidation state spectra...
  Blending RIXS spectra...
  Chi2 (XAS): 7.5264e+00
  Chi2 (RIXS): 3.2156e+01
```

---

## Why This Design

**Why is RIXS resonance shifted by XAS shift?**
- RIXS is a photon-in, photon-out process
- Must excite core electrons to specific energy
- If XAS peak shifted, RIXS resonance must shift the same amount
- Otherwise RIXS would be excited off-resonance

**Why always calculate XAS in Phase 3?**
- Verification that parameters produce correct XAS
- Quality check that calculation is physically reasonable
- Early detection of parameter issues

**Why blend XAS and RIXS residuals?**
- Fits both spectra simultaneously
- Equal weight to both: 50% XAS + 50% RIXS
- Both must match experiment for good fit
- Prevents fitting to only one spectrum

---

## Conclusion

The fix is simple (one line!) but critical:
- Always write `"XAS 0"` parameter
- Quanty finds it and calculates XAS
- RIXS can then calculate properly
- Multi-oxidation RIXS blending works
- Fitting can proceed

The debug output now helps track the entire flow and diagnose any issues!
