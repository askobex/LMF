# Charge Transfer Energy (Delta) in Multi-Oxidation Calculations

## The Question: Is Charge Transfer Being Handled?

**Answer: PARTIALLY - Delta is in the code but NOT explicitly controlled per oxidation state**

## What is Delta?

**Delta (Δ)** = Charge transfer energy

It represents the energy difference between:
- **Ground state**: Metal ion + ligand valence electrons (d^n configuration)
- **Excited state**: Metal ion with one additional electron from ligand (d^(n+1) configuration)

**Formula in Lua**:
```lua
Delta = charge_transfer_energy
```

**Used to calculate orbital energies**:
```lua
ed = (10 * Delta - nd * (19 + nd) * Udd / 2) / (10 + nd)
eL = nd * ((1 + nd) * Udd / 2 - Delta) / (10 + nd)
epfinal = (10 * Delta + ...) / (16 + nd)
edfinal = (10 * Delta - ...) / (16 + nd)
eLfinal = (...Delta...) / (16 + nd)
```

Notice: **All these energies depend on BOTH Delta AND the electron count `nd`**

## Current Implementation Status

### ✅ What IS Handled

**Slater integrals already vary with oxidation state**:
- Different `nd` values → different electron count
- Different electron count → different orbital energy formulas
- Since formulas use `nd`, orbital energies automatically adjust

**Example (Nickel)**:
```
Ni²⁺ (d⁸): nd = 8  → ed = (10*Delta - 8*(19+8)*Udd/2) / (10+8) = (10*Delta - 216*Udd) / 18
Ni³⁺ (d⁷): nd = 7  → ed = (10*Delta - 7*(19+7)*Udd/2) / (10+7) = (10*Delta - 189*Udd) / 17
```

Different `nd` → different orbital energies, automatically!

### ⚠️ What is NOT Handled

**Delta is NOT set per oxidation state in the Python code**

Currently, users CANNOT do:
```python
# This does NOT work yet:
quantyLF.add_par("Delta_oxy2", value_for_oxy2, interv=[...])
quantyLF.add_par("Delta_oxy3", value_for_oxy3, interv=[...])
```

There's only ONE Delta parameter that applies to all oxidation states.

## Should Delta Differ Between Oxidation States?

### Scientific Answer: **MAYBE - Depends on the System**

**When Delta should be the SAME**:
- Simple ligand field theory
- System with standard charge transfer behavior
- First-order approximation

**When Delta might be DIFFERENT**:
- Complex multiplet effects
- Systems with strong charge transfer
- Different final state configurations
- When experimental spectra show significant differences in baseline positions

**Example**:
- Fe²⁺ (d⁶) and Fe³⁺ (d⁵) in same ligand field
- Charge transfer energies might differ due to different core-hole screening
- Could justify separate Delta parameters

## How Delta is Currently Used (Automatic)

The code DOES automatically adjust for `nd`:

```
Phase 1 (XAS for oxy=2.0):
  Read: oxy = 2.0
  Call: get_slater_integrals(ion, 2.0) → returns values for d⁸
  Calculate: nd = 8
  Hamiltonian uses: ed = (10*Delta - 8*...*Udd/2) / 18

Phase 1 (XAS for oxy=3.0):
  Read: oxy = 3.0
  Call: get_slater_integrals(ion, 3.0) → returns values for d⁷
  Calculate: nd = 7
  Hamiltonian uses: ed = (10*Delta - 7*...*Udd/2) / 17
```

**Result**: Even with single Delta, orbital energies differ automatically due to `nd` dependence!

## What Would Be Needed for Per-Oxidation-State Delta

To allow Delta to be fitted separately per oxidation state:

### 1. Modify Lua Script

Add Delta per oxidation state to ParVals reading:
```lua
Delta_2 = Delta  -- default
Delta_3 = Delta  -- default

for i = 1, #pars do
    if (pars[i].name == "Delta") then
        Delta = pars[i].val  -- global default
    end
    if (pars[i].name == "Delta_2") then
        Delta_2 = pars[i].val  -- for oxy=2
    end
    if (pars[i].name == "Delta_3") then
        Delta_3 = pars[i].val  -- for oxy=3
    end
end

-- Use appropriate Delta based on oxidation state
if (oxy == 2) then
    Delta = Delta_2
elseif (oxy == 3) then
    Delta = Delta_3
end
```

### 2. Modify Python Code

Allow adding per-oxy-state parameters:
```python
quantyLF.add_par("Delta_2", init_val_2, interv=[...])
quantyLF.add_par("Delta_3", init_val_3, interv=[...])
```

### 3. Modify ParVals Writing

Write oxidation-state-specific Delta to ParVals.txt:
```
oxy 2.0
Delta_2 2.5
Delta_3 2.1
...
```

## Current Recommendation

### For Most Cases: Use SAME Delta
```python
# RECOMMENDED for multi-oxidation mode
quantyLF.add_par("Delta", 2.5, interv=[1.0, 4.0])  # Same for all oxy

# Different weights based on composition
quantyLF.add_par("OxyWeight_2", 0.667, interv=[0.3, 0.9])
quantyLF.add_par("OxyWeight_3", 0.333, interv=[0.1, 0.7])
```

**Why?**
- Simpler (fewer parameters)
- Orbital energies still automatically adjust via `nd`-dependence
- Usually sufficient to fit experimental data
- Less risk of overfitting

### For Advanced Cases: Different Delta (Requires Code Modification)

Only use per-oxy-state Delta if:
1. Experimental spectra show significant different baseline shifts
2. Single Delta cannot fit both oxidation states equally
3. Physical reasoning supports different charge transfer

## Current State in LMF

| Feature | Status | Implementation |
|---------|--------|-----------------|
| Delta in Hamiltonian | ✅ YES | Used in orbital energy calculations |
| Delta depends on nd | ✅ YES | Formulas include nd factor |
| Automatic adjustment for nd | ✅ YES | Different nd → different orbital E |
| Per-oxy-state Delta | ❌ NO | Not in current code |
| Can fit Delta | ✅ YES | As global parameter |

## Suggested Future Enhancement

Add support for per-oxidation-state Delta (similar to per-oxy-state Vt2g):

```python
# Future enhancement:
quantyLF.add_par("Delta", default_val, interv=[...])  # Global Delta

# Optionally override per oxy state
quantyLF.add_par_oxy_specific("Delta", 2.0, value_2, interv=[...])
quantyLF.add_par_oxy_specific("Delta", 3.0, value_3, interv=[...])
```

This would:
- Allow maximum flexibility for research
- Automatically handle per-oxy-state parameters
- Keep simple cases simple (use global Delta)
- Support complex cases with different charge transfer

## Summary

**Current Situation**:
- ✅ Delta is in the code and used in Hamiltonian
- ✅ Orbital energies automatically adjust for different oxidation states (via `nd`)
- ❌ Users cannot currently set different Delta per oxidation state
- ✅ Using same Delta for all oxy states is scientifically reasonable

**What Happens Now**:
1. User specifies single Delta value
2. For each oxy state, nd is set correctly
3. Hamiltonian orbital energies (ed, eL, etc.) are calculated with that nd
4. Result: Different orbital energies per oxy state, even with same Delta!

**Recommendation**:
- For most cases: Use global Delta (simpler, works well)
- For advanced cases requiring per-oxy-state Delta: (requires Lua script modification)

---

**Note**: The automatic `nd`-dependence of orbital energies provides significant flexibility without needing separate Delta values for most real-world cases.
