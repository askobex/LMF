# Implementation Summary: Oxidation-State-Specific Parameter Files

## What Was Done

You identified a critical issue: **Hartree-Fock F and G parameters depend on the oxidation state**, making it impossible to use a single parameter file for different d-electron configurations. This has been solved by creating:

### 1. **Separate Parameter Files by Oxidation State**

Created in `C:\Users\ufondup\OneDrive - Canadian Light Source Inc\Desktop\Git\LMF\ParVals\`:

```
ParVals_ion25_oxy2.txt  (1,086 bytes) - Mn²⁺ with d⁵ configuration
ParVals_ion25_oxy3.txt  (1,184 bytes) - Mn³⁺ with d⁴ configuration  
ParVals_ion25_oxy4.txt  (1,184 bytes) - Mn⁴⁺ with d³ configuration
```

Each file contains:
- ✅ Correct `nd` value (number of d-electrons)
- ✅ Oxidation-state-specific zeta values (spin-orbit coupling)
- ✅ Oxidation-state-specific F and G integrals (Hartree-Fock parameters)
- ✅ Shared parameters (broadening, crystal field, etc.)

**Source:** Values taken from `src/QuantyLF/cases/utils/slater_integrals.lua`

### 2. **Utility Function for Loading Parameters**

Created: `src/QuantyLF/cases/utils/load_parvals.lua`

Provides two functions:
- `load_parvals_by_oxy(ion, oxy)` - Automatically finds and loads the correct file
- `validate_parvals(parvals, required_keys)` - Validates required parameters are present

**Usage:**
```lua
require "load_parvals"
pars = load_parvals_by_oxy(25, 3)  -- Loads Mn³⁺ parameters
```

### 3. **Documentation and Examples**

**ParVals/README.md** - Complete technical documentation
- Explains why separate files are needed
- Shows all oxidation-state-dependent parameters
- Provides migration guide from old to new system
- Includes troubleshooting section

**QUICK_REFERENCE.txt** - Quick start guide
- Shows exactly how to use the new system
- Provides before/after code examples
- Lists all created files and their purposes

**utils/EXAMPLE_oxidation_state_parameters.lua** - Working example
- Demonstrates complete workflow
- Shows how to load, validate, and use parameters
- Includes inline comments explaining each step

## How to Use

### For Existing Projects

**Old way (doesn't support multiple oxidation states):**
```lua
pars = ReadParameters()  -- Always loads oxy 2 from ParVals.txt
```

**New way:**
```lua
require "load_parvals"
ion = 25
oxy = 3  -- Choose oxidation state

pars = load_parvals_by_oxy(ion, oxy)  -- Loads ParVals_ion25_oxy3.txt
```

### For New Projects

1. Decide which oxidation states you need (2, 3, 4, etc.)
2. Load the appropriate parameter file at startup
3. Run your calculation
4. To calculate a different oxidation state, just change the `oxy` variable

### For Adding New Oxidation States

```bash
# 1. Copy an existing file as template
cp ParVals_ion25_oxy2.txt ParVals_ion25_oxy5.txt

# 2. Update the oxy and nd values
# 3. Look up parameters in slater_integrals.lua for ion 25, oxy 5
# 4. Replace F and G values with values from slater_integrals.lua
```

## Key Parameters That Vary by Oxidation State

From `slater_integrals.lua`, when you change oxidation state:

| Parameter | oxy=2 | oxy=3 | oxy=4 | Reason |
|-----------|-------|-------|-------|--------|
| `nd` | 5 | 4 | 3 | Different d-electron count |
| `zeta_3d` | 0.040 | 0.046 | 0.052 | Spin-orbit coupling changes |
| `F2dd` | 10.316 | 11.415 | 12.416 | d-d Coulomb integral |
| `F4dd` | 6.414 | 7.148 | 7.820 | d-d Coulomb integral |
| `G1pd` | 4.606 | 5.179 | 5.776 | p-d exchange integral |
| `G3pd` | 2.618 | 2.945 | 3.288 | p-d exchange integral |

## File Organization

```
LMF/
├── ParVals/                              ← NEW DIRECTORY
│   ├── ParVals_ion25_oxy2.txt           ← NEW: Mn²⁺ parameters
│   ├── ParVals_ion25_oxy3.txt           ← NEW: Mn³⁺ parameters
│   ├── ParVals_ion25_oxy4.txt           ← NEW: Mn⁴⁺ parameters
│   ├── README.md                         ← NEW: Full documentation
│   └── QUICK_REFERENCE.txt              ← NEW: Quick start guide
│
├── ParVals.txt                           ← EXISTING: Legacy default (oxy 2)
│
└── src/QuantyLF/cases/
    └── utils/
        ├── load_parvals.lua              ← NEW: Utility function
        ├── EXAMPLE_oxidation_state_parameters.lua  ← NEW: Working example
        ├── slater_integrals.lua          ← EXISTING: Parameter source
        └── slater_integrals.py           ← EXISTING: Python version
```

## Comparison: Before vs. After

### Before
```lua
-- Could only handle one oxidation state at a time
pars = ReadParameters()  -- Loads ParVals.txt (ion 25, oxy 2)

-- To use a different oxidation state, had to edit ParVals.txt manually
-- or modify script to load different file by name
```

### After
```lua
require "load_parvals"

-- Calculate multiple oxidation states in the same script:
pars_oxy2 = load_parvals_by_oxy(25, 2)  -- Automatically finds ParVals_ion25_oxy2.txt
pars_oxy3 = load_parvals_by_oxy(25, 3)  -- Automatically finds ParVals_ion25_oxy3.txt
pars_oxy4 = load_parvals_by_oxy(25, 4)  -- Automatically finds ParVals_ion25_oxy4.txt

-- Run calculations with each set of parameters
```

## Benefits

✅ **Correct Physics:** Each oxidation state uses its own F and G parameters  
✅ **Cleaner Code:** No need to manually select and edit parameter files  
✅ **Multiple Oxidation States:** Can calculate and compare different oxy in same script  
✅ **Easy to Extend:** Adding new oxidation states is just creating a new file  
✅ **Backwards Compatible:** Old `ParVals.txt` still exists and works  
✅ **Well Documented:** Includes complete guides and examples  
✅ **Validated:** Parameters sourced from verified `slater_integrals.lua`  

## Next Steps

1. **Review** the parameter files to ensure they match your data
2. **Customize** the shared parameters (broadening, etc.) if needed for your system
3. **Test** with one of your existing calculations
4. **Add** new oxidation states as needed using the template process
5. **Update** your case files to use `load_parvals.lua`

## Questions?

- **How to add more ions (Ni, Cu, etc.)?** Same process—just name files `ParVals_ion28_oxy2.txt`, etc.
- **How to handle other parameters?** Consult `ParVals/README.md` for detailed parameter descriptions
- **Performance impact?** Negligible—file loading happens once at startup
- **Backwards compatibility?** Yes! The old `ParVals.txt` is still used if specific files don't exist

---

**Documentation Location:**  
- Full guide: [`ParVals/README.md`](../ParVals/README.md)
- Quick start: [`ParVals/QUICK_REFERENCE.txt`](../ParVals/QUICK_REFERENCE.txt)
- Example code: [`src/QuantyLF/cases/utils/EXAMPLE_oxidation_state_parameters.lua`](../src/QuantyLF/cases/utils/EXAMPLE_oxidation_state_parameters.lua)

**Parameter Source:**  
- [`src/QuantyLF/cases/utils/slater_integrals.lua`](../src/QuantyLF/cases/utils/slater_integrals.lua)
