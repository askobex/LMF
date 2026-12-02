# RIXS Multi-Oxidation Fix - Testing and Validation Guide

## Pre-Testing Checklist

Before running your first test with the fixed code:

- [ ] Pulled latest main branch: `git pull origin main`
- [ ] Code is at commit 3736fdf or later
- [ ] No uncommitted changes in src/QuantyLF/QuantyLF.py
- [ ] Have test data ready (XAS and RIXS experimental files)
- [ ] Have parameter file (ParVals.txt) ready
- [ ] Quanty executable is working (test single oxidation first)

## Step 1: Verify Installation

```bash
cd LMF
git log --oneline | head -3
```

Should show:
```
3736fdf Remove separate Quanty log files - output now goes to py*.out
...
```

## Step 2: Single Oxidation Test (Baseline)

Before testing multi-oxidation, verify single oxidation still works:

```python
from src.QuantyLF.QuantyLF import QuantyLF

quantyLF = QuantyLF()
quantyLF.load_exp_xas("path/to/xas_exp.dat")
quantyLF.load_exp_rixs("path/to/rixs_exp.dat", RIXS_energies=[848.5])

# Single oxidation XAS test
quantyLF.fit('XAS')
# Check: Output should complete without errors

# Single oxidation RIXS test
quantyLF = QuantyLF()  # Fresh instance
quantyLF.load_exp_xas("path/to/xas_exp.dat")
quantyLF.load_exp_rixs("path/to/rixs_exp.dat", RIXS_energies=[848.5])
quantyLF.fit('RIXS')
# Check: RIXS files should be created
```

**Expected Results:**
- ✓ Both XAS and RIXS files created: XAS_Calc.dat, RIXS_Calc.dat
- ✓ Output captured in py*.out (or stdout)
- ✓ Fitting completes successfully
- ✗ No separate log files

## Step 3: Multi-Oxidation XAS Test

Test that multi-oxidation XAS mode still works:

```python
from src.QuantyLF.QuantyLF import QuantyLF

quantyLF = QuantyLF()
quantyLF.load_exp_xas("path/to/xas_exp.dat")

# Add two oxidation states
quantyLF.add_oxidation_state(2.0, weight=0.667)
quantyLF.add_oxidation_state(3.0, weight=0.333)

# Multi-oxidation XAS fitting
quantyLF.fit('XAS')
```

**Expected Results:**
- ✓ Iteration messages appear for multi-oxidation
- ✓ Both oxidation states calculated in parallel
- ✓ Blending step completes
- ✓ XAS_Fit_Blended.dat created
- ✓ All output in py*.out (or stdout)

**What to Check:**
```
>>> PHASE 1: Running XAS calculations in parallel...
  DEBUG: ParVals.txt for oxy=2.0:
    oxy 2.0
    XAS 0
  ✓ Oxidation state 2.0: XAS calculation completed

>>> PHASE 2: Processing XAS results...
  Loaded XAS spectrum (shape: (2000, 2))

>>> Blending 2 oxidation state spectra...
  Chi2 (XAS): 7.5264e+00
```

## Step 4: Multi-Oxidation RIXS Test (THE MAIN TEST)

This is what we fixed! Test multi-oxidation RIXS:

```python
from src.QuantyLF.QuantyLF import QuantyLF

quantyLF = QuantyLF()
quantyLF.load_exp_xas("path/to/xas_exp.dat")
quantyLF.load_exp_rixs("path/to/rixs_exp.dat", RIXS_energies=[848.5])

# Add two oxidation states
quantyLF.add_oxidation_state(2.0, weight=0.667)
quantyLF.add_oxidation_state(3.0, weight=0.333)

# Multi-oxidation RIXS fitting - THIS IS THE FIX!
quantyLF.fit('RIXS')
```

**Expected Results (SUCCESS):**
- ✓ Both oxidation states calculated in parallel (Phase 1)
- ✓ XAS shifts computed (Phase 2)
- ✓ RIXS calculated with shifted energies (Phase 3)
- ✓ RIXS results loaded and blended (Phase 4)
- ✓ Output files created:
  - XAS_Fit_oxy2.dat
  - XAS_Fit_oxy3.dat
  - XAS_Fit_Blended.dat
  - RIXS_Fit_oxy2.dat ← NEW!
  - RIXS_Fit_oxy3.dat ← NEW!
  - RIXS_Fit_Blended.dat ← NEW!

**What to Check in Output:**

1. **Phase 1 output:**
   ```
   >>> PHASE 1: Running XAS calculations in parallel...
   DEBUG: ParVals.txt for oxy=2.0:
     oxy 2.0
     XAS 0          ← THE FIX: This should be present!
   >>> Running Quanty for oxy=2.0...
   <Quanty output>
   DEBUG: Quanty output for oxy=2.0:
     - XAS_Calc.dat (12345 bytes)
   ✓ Oxidation state 2.0: XAS calculation completed
   ```

2. **Phase 3 output:**
   ```
   >>> PHASE 3: Running RIXS calculations in parallel...
   DEBUG: ParVals.txt for oxy=2.0:
     oxy 2.0
     RIXS 849.3576       ← Shifted value!
     XAS 0               ← CRITICAL: Must be present!
   >>> Running Quanty for oxy=2.0...
   <Quanty output>
   DEBUG: Quanty output for oxy=2.0:
     - XAS_Calc.dat (12345 bytes)
     - RIXS_Calc.dat (67890 bytes)  ← NEW FILE!
   ✓ Oxidation state 2.0: RIXS calculation completed
   ```

3. **Phase 4 output:**
   ```
   >>> PHASE 4: Processing RIXS results...
   ✓ Processing RIXS for oxidation state 1/2: oxy=2.0
     Loaded RIXS spectrum (shape: (2000, 2))
   ✓ Processing RIXS for oxidation state 2/2: oxy=3.0
     Loaded RIXS spectrum (shape: (2000, 2))
   ```

4. **Blending output:**
   ```
   >>> Blending 2 oxidation state spectra...
   Blending RIXS spectra...     ← RIXS blending is happening!
   Chi2 (XAS): 7.5264e+00
   Chi2 (RIXS): 3.2156e+01      ← RIXS chi2 is calculated!
   Weighted difference: 1.9284e+00
   ```

**RED FLAGS (Indicates Fix Not Working):**
- ✗ "Failed to load XAS" in Phase 4
- ✗ "Failed to load RIXS" in Phase 4
- ✗ No RIXS_Fit_oxy*.dat files created
- ✗ No "Blending RIXS" message
- ✗ Missing `XAS 0` in ParVals.txt (DEBUG output)
- ✗ ParVals.txt shows only RIXS but not XAS parameter
- ✗ Empty debug output for Quanty

## Step 5: Full Fitting Iteration

Run a complete fitting iteration (multiple cycles):

```python
from src.QuantyLF.QuantyLF import QuantyLF

quantyLF = QuantyLF()
quantyLF.load_exp_xas("path/to/xas_exp.dat")
quantyLF.load_exp_rixs("path/to/rixs_exp.dat", RIXS_energies=[848.5])

# Add parameters
quantyLF.add_par("Vt2g", -0.787, interv=[-1.0, 0.0])
quantyLF.add_par("Veg", 1.181, interv=[0.5, 2.0])

# Add oxidation states
quantyLF.add_oxidation_state(2.0, weight=0.667)
quantyLF.add_oxidation_state(3.0, weight=0.333)

# Run fitting with RIXS
quantyLF.fit('RIXS')
```

**Expected Results:**
- ✓ Multiple iterations (1, 2, 3, ...)
- ✓ Each iteration shows all 4 phases
- ✓ Chi2 values decrease (or change) with each iteration
- ✓ Fitting converges
- ✓ All files updated after each iteration

## Step 6: File Verification

After fitting completes, verify files:

```bash
ls -lrt | grep -E "XAS|RIXS|Par"
```

Should show (most recent files at bottom):
```
XAS_Fit_oxy2.dat           ← Exists
XAS_Fit_oxy3.dat           ← Exists
XAS_Fit_Blended.dat        ← Exists
RIXS_Fit_oxy2.dat          ← NEW! Should exist
RIXS_Fit_oxy3.dat          ← NEW! Should exist
RIXS_Fit_Blended.dat       ← NEW! Should exist
ParVals_oxy2_checkpoint.txt
ParVals_oxy3_checkpoint.txt
ParVals_iteration_checkpoint.txt
```

**Check file sizes:**
```bash
wc -l RIXS_Fit_oxy*.dat
```

Should show approximately 2000 lines each (non-zero):
```
  2000 RIXS_Fit_oxy2.dat
  2000 RIXS_Fit_oxy3.dat
  2000 RIXS_Fit_Blended.dat
```

## Step 7: Output Verification

Verify no separate log files are created:

```bash
ls *.log 2>/dev/null || echo "No .log files (correct!)"
ls quanty*.log 2>/dev/null || echo "No quanty*.log files (correct!)"
```

Should output:
```
No .log files (correct!)
No quanty*.log files (correct!)
```

**NOT** like before:
```
Quanty_oxy2.log
Quanty_oxy3.log
```

## Comparison Test: Before vs After

If possible, test with and without the fix:

### Without Fix (Previous Version)
```
Expected: RIXS calculations fail, no RIXS output files
Actual: "Failed to load XAS" error
```

### With Fix (Latest Version)
```
Expected: RIXS calculations succeed, RIXS output files created
Actual: All phases complete, RIXS blending works
```

## Troubleshooting Guide

### Problem: Still seeing "Failed to load XAS" in Phase 4

**Diagnosis:**
1. Check git commit: `git log --oneline | head -1`
   - Should be 3736fdf or later
2. Check ParVals.txt in debug output
   - Should contain `XAS 0` line
3. Check if Quanty is running
   - Should see "Running Quanty" message

**Solution:**
- Verify you pulled latest code
- Restart Python (reload module)
- Try fresh calculation

### Problem: RIXS files are created but have zero size

**Diagnosis:**
1. Check Quanty exit code in output
   - Should be 0 (success)
2. Check Quanty error messages
3. Verify parameters are valid

**Solution:**
- Check Quanty log file (temporary directory)
- Verify all parameter values are numbers
- Try single oxidation RIXS first

### Problem: "No files created" in Quanty output

**Diagnosis:**
1. Quanty likely crashed
2. ParVals.txt not created
3. Script not copied to temp directory

**Solution:**
- Check working directory and temp directory
- Verify Quanty script exists
- Run single oxidation test first

### Problem: Different output than expected

**Diagnosis:**
1. Might have an older version cached in Python
2. Import issue

**Solution:**
```python
# Restart Python session
import importlib
import sys
if 'QuantyLF' in sys.modules:
    del sys.modules['QuantyLF']

# Then re-import
from src.QuantyLF.QuantyLF import QuantyLF
```

## Success Criteria Checklist

Final validation - all should be TRUE:

- [ ] Git commit is 3736fdf or later
- [ ] Multi-oxidation RIXS test runs without errors
- [ ] RIXS_Fit_oxy*.dat files are created
- [ ] RIXS_Fit_Blended.dat file is created
- [ ] File sizes are non-zero (> 1 KB)
- [ ] Debug output shows `XAS 0` in ParVals.txt
- [ ] Debug output shows both XAS and RIXS files
- [ ] Phase 4 completes with ✓ symbols
- [ ] Blending section shows "Blending RIXS" message
- [ ] Chi2 values for RIXS are printed
- [ ] No "Failed to load" errors
- [ ] No separate .log files in directory
- [ ] All output in py*.out (unified)

## Final Validation

If all checks pass ✓, the fix is working correctly!

The RIXS multi-oxidation calculations are now:
1. ✅ Running Quanty successfully
2. ✅ Generating output files
3. ✅ Loading results correctly
4. ✅ Blending spectra
5. ✅ Calculating residuals
6. ✅ Proceeding to next iteration

Ready for production use!

---

**Questions?** Refer to:
- RIXS_FIX_QUICK_REFERENCE.md
- RIXS_FLOW_EXPLANATION.md
- EXPECTED_OUTPUT.md
