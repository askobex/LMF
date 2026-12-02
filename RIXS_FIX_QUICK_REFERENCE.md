# RIXS Multi-Oxidation Fix - Quick Reference

## The Problem
Multi-oxidation RIXS calculations were failing because:
- Quanty was not producing any output files (XAS or RIXS)
- The XAS parameter was missing from ParVals.txt during RIXS runs
- The Quanty Lua script couldn't find the XAS parameter, so it skipped XAS calculation
- Without XAS, RIXS also failed
- Result: Empty output, failed file loading, broken RIXS blending

## The Fix (One Line!)
In `src/QuantyLF/QuantyLF.py`, line 400:

**Before:**
```python
if not use_rixs:
    f.write("XAS 0\n")
```

**After:**
```python
# Always enable XAS calculation (Quanty needs this parameter to calculate XAS)
f.write("XAS 0\n")
```

The XAS parameter is now **always** written to ParVals.txt, regardless of whether we're calculating RIXS.

## Why This Works
The Quanty Lua script checks:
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

It needs to find the `"XAS"` parameter in the ParVals file. By always writing `"XAS 0"`, we ensure:
1. The script finds it and sets `doXAS = true`
2. XAS calculation runs and produces `XAS_Calc.dat`
3. RIXS can then also run if the RIXS parameter is present
4. Both output files are created successfully

## Testing the Fix
To verify this works for your case:

1. **Look for output files:**
   ```
   RIXS_Fit_oxy2.dat     <- RIXS spectrum for oxy=2
   RIXS_Fit_oxy3.dat     <- RIXS spectrum for oxy=3
   RIXS_Fit_Blended.dat  <- Blended RIXS from both oxidation states
   ```

2. **Check for debug output in the terminal:**
   ```
   DEBUG: ParVals.txt for oxy=2.0:
     oxy 2.0
     RIXS 848.1234
     XAS 0
   ```
   The key line is `XAS 0` - it should now appear for RIXS calculations

3. **Check Quanty log files:**
   ```
   Quanty_oxy2.log
   Quanty_oxy3.log
   ```
   Should show successful XAS and RIXS calculations (no errors about missing parameters)

4. **Monitor Phase outputs:**
   ```
   >>> PHASE 3: Running RIXS calculations in parallel...
   ✓ Oxidation state 2.0: RIXS calculation completed
   ✓ Oxidation state 3.0: RIXS calculation completed
   
   >>> PHASE 4: Processing RIXS results...
   ✓ Processing RIXS for oxidation state 1/2: oxy=2.0
   ✓ Processing RIXS for oxidation state 2/2: oxy=3.0
   
   >>> Blending 2 oxidation state spectra...
   Blending RIXS spectra...
   ```
   All phases should complete without errors

## Debugging Output
The fix includes enhanced debugging:

1. **ParVals.txt Content** - Shows exactly what parameters are sent to Quanty
2. **File Listing** - Shows what files Quanty actually produced and their sizes
3. **Flush Statements** - Ensures output appears in correct order

This helps diagnose any remaining issues.

## Scope of Fix
- ✅ Fixes: Multi-oxidation RIXS calculations
- ✅ Fixes: RIXS file generation
- ✅ Fixes: RIXS blending
- ⚠️ No change: Single oxidation calculations
- ⚠️ No change: XAS-only calculations
- ⚠️ No change: Other spectroscopies

## Commit Hash
`779ec0b` - Add comprehensive debugging for multi-oxidation RIXS calculations

## Next Steps
1. Pull the latest code from main branch
2. Run your multi-oxidation RIXS fitting
3. Verify RIXS output files are created
4. Check that RIXS blending produces expected results

## Questions?
If RIXS still doesn't work:
1. Check the debug output for ParVals.txt - should contain `XAS 0`
2. Check the Quanty log files for error messages
3. Verify RIXS parameter is in ParVals (should be when calling `load_exp_rixs()`)
4. Check that experimental RIXS data was loaded correctly
