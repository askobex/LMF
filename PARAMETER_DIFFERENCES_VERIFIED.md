# Multi-Oxidation Parameter Strategy - VERIFIED IMPLEMENTATION

## Question: What Parameters Differ Between Oxidation States in LMF?

### Answer: YES - The code CORRECTLY handles all three categories of differences:

## 1. ✅ Slater Integrals - DIFFERENT per Oxidation State

**Location**: `src/QuantyLF/cases/utils/slater_integrals.py`

**Example (Nickel, Ni²⁺ vs Ni³⁺)**:
```python
elif ion == 28:
    if oxy == 2:          # Ni²⁺ (d⁸)
        zeta_3d = 0.083
        F2dd = 12.234     # Different!
        F4dd = 7.598      # Different!
        Xzeta_3d = 0.102  # Final state - Different!
        XF2dd = 13.005    # Final state - Different!
        XF4dd = 8.084     # Final state - Different!
        
    elif oxy == 3:        # Ni³⁺ (d⁷)
        zeta_3d = 0.091   # Different!
        F2dd = 13.277     # Different!
        F4dd = 8.295      # Different!
        Xzeta_3d = 0.112  # Final state - Different!
        XF2dd = 14.022    # Final state - Different!
        XF4dd = 8.764     # Final state - Different!
```

**Physics**:
- Slater integrals describe electron-electron interactions
- They depend on electron configuration (number of d electrons)
- Each oxidation state has different electron count → different Slater integrals
- Quanty's atomic structure calculations use these values to build the Hamiltonian

**How It's Used in Code**:
```lua
-- In Oh_3d.lua (and other cases)
nd, zeta_3d, F2dd, F4dd, zeta_2p, F2pd, G1pd, G3pd, Xzeta_3d, XF2dd, XF4dd = 
    get_slater_integrals(ion, oxy)  -- oxy value passed to get per-oxidation-state values!

-- These values then configure the atomic Hamiltonian
```

## 2. ✅ Final State Parameters - DIFFERENT per Oxidation State

**Location**: `src/QuantyLF/cases/utils/slater_integrals.py`

**Parameters** (from above Ni example):
- **Xzeta_3d** - 3d spin-orbit coupling in final state
- **XF2dd** - 3d-3d electron repulsion in final state
- **XF4dd** - 3d-3d electron repulsion in final state

**Why Different?**
- Core-hole excitation creates a different electronic configuration in final state
- Different core-hole screening for different oxidation states
- Leads to different excitation energies and line shapes

**Used in RIXS Calculation**:
```lua
-- The final state parameters affect:
-- 1. Final state energy levels (which determine RIXS scattering energies)
-- 2. Final state wave functions (which determine RIXS intensities)
-- 3. Core-hole lifetime effects
```

## 3. ✅ Crystal Field Parameters - SAME for all Oxidation States

**Location**: Python code, fitted in multi-oxidation mode

**Parameters**: Vt2g, Veg

**Why Same?**
- Crystal field is determined by ligand geometry
- Same physical structure for Fe²⁺ and Fe³⁺ in the same site
- Crystal field splitting is independent of electron count

**How Fitted**:
```python
# Same parameters used for all oxidation states
quantyLF.add_par("Vt2g", -0.787, interv=[-1.0, 0.0])  # Global fit
quantyLF.add_par("Veg", 1.181, interv=[0.5, 2.0])     # Global fit

# Applied to both oxy=2.0 and oxy=3.0
```

## 4. ✅ Weights (Stoichiometry) - DIFFERENT per Oxidation State

**Location**: Multi-oxidation fitting

**Parameters**: OxyWeight_2, OxyWeight_3, etc.

**What It Means**:
```
Blended spectrum = w1 * spectrum1 + w2 * spectrum2 + ...
```

**Example**:
```python
quantyLF.add_par("OxyWeight_2", 0.667, interv=[0.3, 0.9])  # 66.7%
quantyLF.add_par("OxyWeight_3", 0.333, interv=[0.1, 0.7])  # 33.3%
```

## Complete Flow: How Parameters Are Applied

### Phase 1-2: XAS Calculation for Each Oxidation State

```
For oxy = 2.0:
  1. Get Slater integrals → get_slater_integrals(ion=28, oxy=2.0)
  2. Get final state params → XF2dd_oxy2, XF4dd_oxy2, ...
  3. Get crystal field → Vt2g, Veg (SAME as oxy=3)
  4. Build Hamiltonian with these values
  5. Calculate XAS for oxy=2.0

For oxy = 3.0:
  1. Get Slater integrals → get_slater_integrals(ion=28, oxy=3.0)  ← Different values!
  2. Get final state params → XF2dd_oxy3, XF4dd_oxy3, ...          ← Different values!
  3. Get crystal field → Vt2g, Veg (SAME as oxy=2)
  4. Build Hamiltonian with these values
  5. Calculate XAS for oxy=3.0

Result:
  - XAS_Fit_oxy2.dat - calculated with Ni²⁺ Slater integrals
  - XAS_Fit_oxy3.dat - calculated with Ni³⁺ Slater integrals
```

### Phase 3: RIXS Calculation for Each Oxidation State

Same as Phase 1-2, but also:
- Apply XAS energy shift to RIXS resonance energy
- Include RIXS parameter with shifted value

```
For oxy = 2.0:
  1. Slater integrals (Ni²⁺) → get_slater_integrals(28, 2.0)
  2. Final state params (Ni²⁺) → XF2dd_oxy2, XF4dd_oxy2
  3. Crystal field → Vt2g, Veg (global)
  4. ParVals.txt contains:
     oxy 2.0
     Vt2g -0.787
     Veg 1.181
     RIXS 849.3576  ← shifted by XAS energy shift

For oxy = 3.0:
  1. Slater integrals (Ni³⁺) → get_slater_integrals(28, 3.0)
  2. Final state params (Ni³⁺) → XF2dd_oxy3, XF4dd_oxy3
  3. Crystal field → Vt2g, Veg (global)
  4. ParVals.txt contains:
     oxy 3.0
     Vt2g -0.787  ← SAME value
     Veg 1.181    ← SAME value
     RIXS 847.8912 ← different shifted value
```

### Phase 4: Blending Results

```
XAS_blended = w1 * XAS_oxy2 + w2 * XAS_oxy3
RIXS_blended = w1 * RIXS_oxy2 + w2 * RIXS_oxy3

Where:
  w1 = OxyWeight_2 (from fitting)
  w2 = OxyWeight_3 (from fitting)
```

## Summary Table

| Parameter Category | Varies? | Reason | Implementation |
|-------------------|---------|--------|-----------------|
| **Slater Integrals** (F2dd, F4dd) | ✅ YES | Different electron config | Hardcoded in `slater_integrals.py` |
| **Spin-Orbit** (zeta_3d) | ✅ YES | Configuration-dependent | Hardcoded in `slater_integrals.py` |
| **Final State Params** (Xzeta, XF2, XF4) | ✅ YES | Core-hole screening differs | Hardcoded in `slater_integrals.py` |
| **Crystal Field** (Vt2g, Veg) | ❌ NO | Structure-dependent, not config | Fitted globally |
| **Broadening** (Gamma) | ❌ NO | Instrument/core-hole property | Same for all oxy |
| **Weights** (OxyWeight_X) | ✅ YES | Stoichiometry/absorption | Fitted per oxidation state |
| **RIXS Energy Shift** | ✅ YES | XAS peak differs by oxy | Calculated in Phase 2 |

## Verification

To verify this in your code:

```python
from src.QuantyLF.cases.utils.slater_integrals import get_slater_integrals

# Check Nickel oxy=2 vs oxy=3
pars_oxy2 = get_slater_integrals(28, 2)  # Ni2+
pars_oxy3 = get_slater_integrals(28, 3)  # Ni3+

print("Oxy=2:", pars_oxy2)
print("Oxy=3:", pars_oxy3)
# Output will show different F2dd, F4dd, Xzeta_3d, XF2dd, XF4dd values
```

## Scientific Conclusion

✅ **The LMF code CORRECTLY implements physics-based differences between oxidation states**

The implementation:
1. **Uses same crystal field parameters** (scientifically correct - structure-dependent)
2. **Automatically uses different Slater integrals** (scientifically correct - config-dependent)
3. **Automatically uses different final state parameters** (scientifically correct - core-hole screening differs)
4. **Fits weights separately** (scientifically correct - stoichiometry/absorption factors)
5. **Applies XAS shifts to RIXS energy** (scientifically correct - resonance energy is relative)

## Recommendation

**Use SAME parameters for Vt2g, Veg, and other crystal field/broadening parameters**

The Slater integrals and final state parameters are automatically handled by the code
when you specify the `oxy` value. No additional configuration needed!

```python
# CORRECT usage:
quantyLF.add_par("Vt2g", -0.787, interv=[-1.0, 0.0])  # Same for all oxy
quantyLF.add_par("Veg", 1.181, interv=[0.5, 2.0])     # Same for all oxy
quantyLF.add_par("Gamma1", 1.0, interv=[0.5, 2.0])    # Same for all oxy

# Different weights based on composition
quantyLF.add_par("OxyWeight_2", 0.667, interv=[0.3, 0.9])
quantyLF.add_par("OxyWeight_3", 0.333, interv=[0.1, 0.7])

# That's it! Slater integrals and final state params are auto-adjusted per oxy.
```

---

**Conclusion**: The code is scientifically sound. No changes needed to parameter strategy.
