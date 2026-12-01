# Oxidation-State-Specific Parameter Files

## Overview

Since Hartree-Fock F and G parameters depend on the oxidation state (and thus the number of d-electrons), you must use **separate parameter files for each oxidation state**.

## Directory Structure

```
LMF/
├── ParVals/
│   ├── ParVals_ion25_oxy2.txt    # Mn²⁺ (d⁵)
│   ├── ParVals_ion25_oxy3.txt    # Mn³⁺ (d⁴)
│   ├── ParVals_ion25_oxy4.txt    # Mn⁴⁺ (d³)
│   ├── ParVals_ion28_oxy2.txt    # Ni²⁺ (d⁸)
│   └── ...
├── ParVals.txt                    # Legacy/default parameters
└── src/
    └── QuantyLF/
        └── cases/
            └── utils/
                ├── slater_integrals.lua
                └── load_parvals.lua    # NEW: utility function
```

## Why Separate Files?

The Hartree-Fock parameters change with oxidation state because:

1. **Different number of d-electrons**: Affects electron-electron interactions
   - Mn²⁺: d⁵ configuration
   - Mn³⁺: d⁴ configuration
   - Mn⁴⁺: d³ configuration

2. **Different F and G integrals**: Each oxidation state has specific values in `slater_integrals.lua`
   - `F2dd`, `F4dd`: d-d repulsion integrals (oxidation-state dependent)
   - `G1pd`, `G3pd`: p-d interaction integrals (oxidation-state dependent)
   - `zeta_3d`, `zeta_2p`: Spin-orbit coupling (oxidation-state dependent)

## File Naming Convention

```
ParVals_ion<Z>_oxy<n>.txt
```

Where:
- `<Z>` = atomic number (25 = Mn, 28 = Ni, 29 = Cu, etc.)
- `<n>` = oxidation state (2, 3, 4, etc.)

Example: `ParVals_ion25_oxy3.txt` → Manganese, oxidation state +3

## How to Use in Your Lua Scripts

### Method 1: Using the New `load_parvals` Utility (RECOMMENDED)

```lua
-- Add utils to path
addRelPath('utils')
require "slater_integrals"
require "load_parvals"

-- Define ion and oxidation state
ion = 25  -- Manganese
oxy = 3   -- +3 oxidation state (d⁴)

-- Load oxidation-state-specific parameters
pars = load_parvals_by_oxy(ion, oxy)

-- Validate required parameters are present
required_keys = {"tenDq", "Fpd", "Gpd", "zeta_3d", "zeta_2p"}
validate_parvals(pars, required_keys)

-- Access parameters like this:
tenDq = pars.tenDq
Fpd = pars.Fpd
Gpd = pars.Gpd
```

### Method 2: Manual File Selection

```lua
-- For oxidation state 2 (d⁵):
-- pars = ReadParameters("ParVals/ParVals_ion25_oxy2.txt")

-- For oxidation state 3 (d⁴):
pars = ReadParameters("ParVals/ParVals_ion25_oxy3.txt")

-- For oxidation state 4 (d³):
-- pars = ReadParameters("ParVals/ParVals_ion25_oxy4.txt")
```

## Parameters That Vary by Oxidation State

From your `slater_integrals.lua`, these parameters change:

```
✓ CHANGE BY OXIDATION STATE:
  - zeta_3d:   Spin-orbit coupling of 3d electrons
  - zeta_2p:   Spin-orbit coupling of 2p electrons
  - F2dd, F4dd: d-d Coulomb integrals
  - F2pd:      p-d Coulomb integral
  - G1pd, G3pd: p-d exchange integrals
  - Xzeta_3d:  Spin-orbit coupling (final state)
  - XF2dd, XF4dd: d-d integrals (final state)
  - nd:        Number of d electrons

✗ TYPICALLY SAME:
  - tenDq:     Crystal field splitting (can be constant or adjusted per oxy)
  - Broadening parameters (XAS_Gamma, RIXS_Gamma)
  - VfScale, Delta, etc.
```

## Creating a New Parameter File

1. Copy an existing file: `ParVals_ion25_oxy2.txt`
2. Change the `oxy` value at the top
3. Update the **oxidation-state-dependent parameters** from `slater_integrals.lua`:
   - Look up your ion and oxidation state in the function
   - Copy the corresponding `zeta_3d`, `F2dd`, `F4dd`, `F2pd`, `G1pd`, `G3pd`, etc. values
4. Keep other parameters (broadening, etc.) consistent across oxidation states, or adjust as needed

## Example: Creating ParVals for Mn³⁺

From `slater_integrals.lua`, ion 25, oxy 3:
```lua
nd = 4
zeta_3d = 0.046
F2dd = 11.415
F4dd = 7.148
zeta_2p = 6.845
F2pd = 6.988
G1pd = 5.179
G3pd = 2.945
Xzeta_3d = 0.059
XF2dd = 12.210
XF4dd = 7.649
```

Add to `ParVals_ion25_oxy3.txt`:
```
ion 25
oxy 3
nd 4
zeta_3d 0.046
F2dd 11.415
F4dd 7.148
zeta_2p 6.845
F2pd 6.988
G1pd 5.179
G3pd 2.945
Xzeta_3d 0.059
XF2dd 12.210
XF4dd 7.649
```

## Migration Guide: From Single ParVals to Oxidation-State Files

**Old approach (don't use):**
```lua
pars = ReadParameters()  -- Reads ParVals.txt
-- Problem: Can only handle one oxidation state at a time
```

**New approach:**
```lua
require "load_parvals"
ion = 25
oxy = 3
pars = load_parvals_by_oxy(ion, oxy)  -- Automatically finds ParVals_ion25_oxy3.txt
```

## Troubleshooting

**"Could not find ParVals file"**: 
- Check that the file exists in the `ParVals/` directory
- Verify the ion number and oxidation state in the filename
- Check file naming: `ParVals_ion<Z>_oxy<n>.txt`

**Parameters are wrong for my oxidation state**:
- Verify the values match `slater_integrals.lua` for your ion and oxy
- Double-check the oxidation state value in the parameter file matches what your script expects

**Different results between oxidation states**:
- This is expected! F and G parameters are specifically different for each oxidation state
- If results are unexpected, verify your parameter file is being loaded correctly

## Best Practices

1. ✅ Create separate files for each oxidation state you need
2. ✅ Name files clearly with ion number and oxidation state
3. ✅ Document the electron configuration (d⁵, d⁴, etc.) in comments
4. ✅ Use the `load_parvals_by_oxy()` function instead of hardcoding filenames
5. ✅ Validate that parameters are loaded (check console output)
6. ✅ Keep parameter values consistent with `slater_integrals.lua`

## References

See:
- `slater_integrals.lua`: Source of Hartree-Fock parameters for each ion/oxy combination
- `load_parvals.lua`: Utility function to load oxidation-state-specific files
- `ParVals/ParVals_ion25_oxy*.txt`: Example parameter files for Mn
