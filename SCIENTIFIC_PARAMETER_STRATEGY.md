# Scientific Question: Same vs Different Parameters for Multi-Oxidation State Calculations

## The Question
When fitting multi-oxidation state calculations (oxy=2.0 and oxy=3.0), should we use:
1. **Same parameters for all oxidation states** (single global fit)
2. **Different parameters for each oxidation state** (per-oxy-state fit)

## The Physics Answer

### Crystal Field Parameters (Vt2g, Veg)

**SAME PARAMETERS is scientifically correct**

**Reasoning:**
- Vt2g and Veg are properties of the **crystal structure** (ligand geometry)
- The crystal field splitting depends on the ligand-metal geometry, not the oxidation state
- If the structure is the same, Vt2g and Veg should be the same
- Different oxidation states represent **different electronic configurations** of the SAME atom in the SAME site
- The ligand field (crystal field) is determined by atomic positions, not by electron count

**Example:**
- Fe²⁺ and Fe³⁺ in an octahedral site:
  - Both see the same 6 ligands arranged the same way
  - Both experience the same crystal field splitting
  - Vt2g and Veg should be identical

### Hamiltonian Parameters (Slater Integrals, Spin-Orbit Coupling)

**SAME PARAMETERS is scientifically correct**

**Reasoning:**
- Slater integral ratios (F²/F⁴, etc.) are **atomic properties**
- They describe how electron-electron interactions are screened
- These don't change significantly with oxidation state within the same element
- Spin-orbit coupling (ξ) is also an atomic property
- Different oxidation states = different electron counts, but same effective atomic parameters

**Standard Practice:**
- In configuration-interaction calculations, Slater integrals are fixed
- They're calculated from first principles (Hartree-Fock, DFT)
- Not typically fitted separately per oxidation state

### Broadening Parameters (Gamma, Lorentzian widths)

**SAME or DIFFERENT - depends on physical origin**

**If broadening comes from:**
1. **Instrument resolution** → SAME (independent of oxidation state)
2. **Core-hole lifetime** → SAME (atomic property, independent of oxidation state)
3. **Many-body effects** → Possibly DIFFERENT (depends on final state configuration)

**Standard Practice:**
- Usually use SAME broadening for simplicity
- If significant difference observed, might indicate different physics (e.g., different core-hole screening)

### Charge Transfer Energy (Charge Transfer Multiplet Effects)

**CAN BE DIFFERENT**

**Why:**
- Charge transfer energy (ΔCT) can vary with oxidation state
- Different electron configuration → different energy to transfer charge
- This is one of the few parameters that can legitimately differ

**Example:**
- Fe²⁺: ΔCT = X (specific value for d⁶)
- Fe³⁺: ΔCT = X + Y (different for d⁵)

### Weights (OxyWeight_2, OxyWeight_3)

**SAME WEIGHTS for structure/chemistry - DIFFERENT for SAMPLING**

**Important distinction:**
1. **Stoichiometric weights** = determined by sample composition
   - If your sample is 2/3 Fe²⁺ and 1/3 Fe³⁺, weights are 0.667 and 0.333
   - These should NOT be changed during fitting
   - They are known from chemistry/synthesis

2. **Relative intensities** = what you fit
   - Different oxidation states may have different absorption cross-sections
   - Might need an additional multiplicative factor
   - But this is MULTIPLICATIVE, not changing stoichiometry

## Scientific Consensus

**Standard Practice in RIXS/XAS Analysis:**

| Parameter | Same? | Reason |
|-----------|-------|--------|
| Crystal Field (Vt2g, Veg) | ✓ SAME | Crystal structure property |
| Slater Integrals | ✓ SAME | Atomic property |
| Spin-Orbit Coupling | ✓ SAME | Atomic property |
| Broadening (Gamma) | ✓ SAME | Instrument/core-hole property |
| Charge Transfer (ΔCT) | ✗ DIFFERENT | Configuration-dependent |
| Multiplet Scaling | ~ SIMILAR | Often same, can adjust if needed |
| Weights (stoichiometry) | ✓ SAME | Fixed by sample composition |

## What You Probably Want

### Scenario 1: "I have a mixed-valence sample"
**Use SAME parameters + different weights**
```python
# Single global fit - all parameters the same
quantyLF.add_par("Vt2g", -0.787, interv=[-1.0, 0.0])  # Same for both
quantyLF.add_par("Veg", 1.181, interv=[0.5, 2.0])     # Same for both

# But allow weights to vary
quantyLF.add_par("OxyWeight_2", 0.667, interv=[0.3, 0.9])
quantyLF.add_par("OxyWeight_3", 0.333, interv=[0.1, 0.7])

# This makes physical sense: same crystal field, different stoichiometry
```

### Scenario 2: "I think each oxidation state might have different parameters"
**Question your assumption first**
- Are you sure it's not just the charge transfer energy?
- Did you fix the charge transfer parameter per oxidation state?
- Is the difference significant enough to justify more parameters?

### Scenario 3: "Advanced: I want to fit different ΔCT per oxidation state"
**Use SAME structural parameters, DIFFERENT charge transfer**
```python
# Common structural parameters
quantyLF.add_par("Vt2g", -0.787, interv=[-1.0, 0.0])  # Same
quantyLF.add_par("Veg", 1.181, interv=[0.5, 2.0])     # Same

# Different charge transfer per oxidation state
quantyLF.add_par("ParameterCT_2", init_val_2, interv=[...])  # For oxy=2
quantyLF.add_par("ParameterCT_3", init_val_3, interv=[...])  # For oxy=3
```

This requires custom Lua script modifications to apply per-oxidation-state values.

## Recommendation for Your Code

Based on standard scientific practice:

**Primary Implementation (Most Common):**
```python
# Use SAME parameters for all oxidation states
quantyLF.add_par("Vt2g", -0.787, interv=[-1.0, 0.0])
quantyLF.add_par("Veg", 1.181, interv=[0.5, 2.0])
quantyLF.add_par("Gamma1", 1.0, interv=[0.5, 2.0])

# Different weights based on sample composition
quantyLF.add_par("OxyWeight_2", 0.667, interv=[0.3, 0.9])
quantyLF.add_par("OxyWeight_3", 0.333, interv=[0.1, 0.7])
```

**Advanced Implementation (If Justified):**
Only use per-oxy-state parameters if:
1. You have strong evidence they differ (e.g., different sites)
2. You're fitting charge transfer separately per oxidation state
3. Your sample has different local environments for different oxy states

## Implementation Strategy

### For LMF Code

**Option A: Keep flexibility but document best practice**
- Support per-oxy-state files (ParVals_oxy2.txt, ParVals_oxy3.txt)
- But recommend SAME parameters
- Add documentation explaining the physics

**Option B: Enforce same parameters**
- Only load single ParVals.txt
- Apply to all oxidation states
- Simpler, more correct scientifically

**My Recommendation:**
**Go with Option A** - Keep the flexibility you've implemented but add:
1. Clear documentation about when to use per-oxy-state parameters
2. Example showing SAME parameters (most common case)
3. Example showing DIFFERENT parameters (advanced case with ΔCT)
4. Physics explanation in docstrings

This way:
- Users learn the correct scientific approach (same parameters)
- Advanced users can explore per-oxidation-state parameters if justified
- The code is flexible for research exploration

## References & Standard Practice

**XAS/RIXS Analysis Community Standards:**
- FEFF community: Same structural parameters across oxidation states
- Quanty examples: Usually single global fit for multi-valence samples
- Empirical observation: Crystal field splitting rarely changes significantly with oxidation state in solid-state samples

**Exception:** If atoms are in different crystallographic sites (e.g., Fe²⁺ at site A, Fe³⁺ at site B), then different parameters are justified—but that's a different physical situation than mixed-valence at the same site.

---

## Conclusion

**Scientifically Correct: SAME parameters**

The crystal field parameters are determined by the crystal structure, not the electron configuration. Different oxidation states should use the same Vt2g, Veg, and other structural parameters.

**What differs between oxidation states:**
- Relative weights (stoichiometry)
- Charge transfer energy (if explicitly fitted)
- Final state energies (but this is built into Quanty's atomic structure)

**Your implementation is good** because it supports both approaches, allowing exploration while encouraging the scientifically correct path.

