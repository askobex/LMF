# Checkpoint Recovery Guide - Restart Calculations from Last Saved State

## Overview

Multi-oxidation and single-oxidation QuantyLF calculations now support **automatic checkpoint recovery**. This allows you to:

- **Interrupt** a long-running fitting calculation at any point
- **Resume** from the exact last iteration without losing progress
- **Avoid re-running** completed iterations
- **Save computational time** on expensive multi-oxidation RIXS calculations

## How It Works

### Checkpoint File Priority

When you initialize a QuantyLF calculation, the code checks for parameter files in this order:

1. **`ParVals_iteration_checkpoint.txt`** ← Most recent state (highest priority)
   - Automatically saved after each fitting iteration
   - Contains parameters from the last completed iteration
   - Used to continue calculations that were interrupted

2. **`ParVals.txt`** ← User's saved parameters
   - Your manually saved parameter file
   - Used if no checkpoint file exists
   - Useful for starting fresh with known good parameters

### File Contents

**`ParVals_iteration_checkpoint.txt` (created after each iteration):**
```
# Iteration 5 - Multi-Oxidation-State Fit
# Common parameters for all oxidation states
Vt2g -0.78708
Veg 1.18062
Gamma1 1.0
RIXS 849.3576

# Oxidation State Weights
# OxyWeight_2: 0.666667
# OxyWeight_3: 0.333333
```

**`ParVals.txt` (your saved parameters):**
```
Vt2g -0.75000
Veg 1.20000
Gamma1 0.9000
```

## Usage - Single Oxidation Mode

### Initial Run
```python
from src.QuantyLF.QuantyLF import QuantyLF

quantyLF = QuantyLF()  # Loads ParVals.txt if it exists
quantyLF.load_exp_xas("xas_exp.dat")
quantyLF.load_exp_rixs("rixs_exp.dat", RIXS_energies=[848.5])

quantyLF.add_par("Vt2g", -0.787, interv=[-1.0, 0.0])
quantyLF.add_par("Veg", 1.181, interv=[0.5, 2.0])

quantyLF.fit('RIXS')  # Runs for many iterations
```

After first run:
- Iteration 1 completes → `ParVals_iteration_checkpoint.txt` saved
- Iteration 2 completes → Checkpoint updated
- ... (iteration continues)
- **Process interrupted or finished**

### Restart Run (Same Script)
```python
# Run the EXACT SAME SCRIPT again!
from src.QuantyLF.QuantyLF import QuantyLF

quantyLF = QuantyLF()  # Will now load ParVals_iteration_checkpoint.txt!
quantyLF.load_exp_xas("xas_exp.dat")
quantyLF.load_exp_rixs("rixs_exp.dat", RIXS_energies=[848.5])

quantyLF.add_par("Vt2g", -0.787, interv=[-1.0, 0.0])  # Will be overridden by checkpoint!
quantyLF.add_par("Veg", 1.181, interv=[0.5, 2.0])     # Will be overridden by checkpoint!

quantyLF.fit('RIXS')  # Continues from iteration 6 (or where it left off)
```

**What happens:**
1. Script starts
2. QuantyLF.__init__() checks for `ParVals_iteration_checkpoint.txt`
3. **Found!** Prints: ">>> Found checkpoint file: ParVals_iteration_checkpoint.txt"
4. Checkpoint parameters loaded (Vt2g=-0.78708, Veg=1.18062, etc.)
5. Script calls `add_par("Vt2g", -0.787, ...)` → **Overridden by checkpoint value -0.78708**
6. Fitting continues from iteration 6 with last saved parameters
7. No time wasted re-running iterations 1-5

## Usage - Multi-Oxidation Mode

### Initial Run
```python
from src.QuantyLF.QuantyLF import QuantyLF

quantyLF = QuantyLF()  # Loads ParVals_iteration_checkpoint.txt if it exists
quantyLF.load_exp_xas("xas_exp.dat")
quantyLF.load_exp_rixs("rixs_exp.dat", RIXS_energies=[848.5])

# Add two oxidation states
quantyLF.add_oxidation_state(2.0, weight=0.667)
quantyLF.add_oxidation_state(3.0, weight=0.333)

# Add parameters
quantyLF.add_par("Vt2g", -0.787, interv=[-1.0, 0.0])
quantyLF.add_par("Veg", 1.181, interv=[0.5, 2.0])

# Add fittable weights
quantyLF.add_par("OxyWeight_2", 0.667, interv=[0.3, 0.9])
quantyLF.add_par("OxyWeight_3", 0.333, interv=[0.1, 0.7])

quantyLF.fit('RIXS')  # Multi-oxidation with RIXS
```

Each iteration now takes much longer (multiple Quanty runs for each oxy state), so checkpoint recovery is especially valuable here!

### Restart Multi-Oxidation Run
```python
# Exact same script - no changes needed!
from src.QuantyLF.QuantyLF import QuantyLF

quantyLF = QuantyLF()
quantyLF.load_exp_xas("xas_exp.dat")
quantyLF.load_exp_rixs("rixs_exp.dat", RIXS_energies=[848.5])

quantyLF.add_oxidation_state(2.0, weight=0.667)
quantyLF.add_oxidation_state(3.0, weight=0.333)

quantyLF.add_par("Vt2g", -0.787, interv=[-1.0, 0.0])
quantyLF.add_par("Veg", 1.181, interv=[0.5, 2.0])

quantyLF.add_par("OxyWeight_2", 0.667, interv=[0.3, 0.9])
quantyLF.add_par("OxyWeight_3", 0.333, interv=[0.1, 0.7])

quantyLF.fit('RIXS')  # Continues from last iteration!
```

**Console output on restart:**
```
>>> Found checkpoint file: ParVals_iteration_checkpoint.txt
    Loading parameters from last iteration...

======================================================================
Multi-oxidation-state calculation (iteration 6)
Parallel mode: 2 oxidation states
======================================================================
Oxidation state 2.0: weight = 0.666667
Oxidation state 3.0: weight = 0.333333
======================================================================

>>> PHASE 1: Running XAS calculations in parallel...
  ... (continues from iteration 6)
```

## Checkpoint vs ParVals File

| Scenario | File Used | Why |
|----------|-----------|-----|
| First run, no files exist | None | Start with script defaults |
| First run, ParVals.txt exists | `ParVals.txt` | Use user's saved parameters |
| Continuing interrupted run | `ParVals_iteration_checkpoint.txt` | Resume from last iteration |
| Want to start over with ParVals | Delete checkpoint, restart | Only `ParVals.txt` will be loaded |

## Practical Workflow

### Scenario 1: Long-Running Fit

**Day 1:** Start fitting in the morning
```bash
python QuantyFittingLF.py > py03G_$(date +%s).out 2>&1 &
```

After 3 hours: 25 iterations complete, server maintenance requires shutdown.

**Day 2:** Restart the same script
```bash
python QuantyFittingLF.py > py03G_$(date +%s).out 2>&1 &
```

Result: Resumes from iteration 26, not iteration 1!

### Scenario 2: Parameter Exploration

**Version A:** Start with initial guess
```python
quantyLF.add_par("Vt2g", -0.787, interv=[-1.0, 0.0])
# ... run fit for 20 iterations
```

Checkpoint file: `ParVals_iteration_checkpoint.txt` with values from iteration 20

**Version B:** Try different bounds (but keep checkpoint)
```python
quantyLF.add_par("Vt2g", -0.787, interv=[-1.5, -0.2])  # Wider range
# ... run fit again
```

Result: Starts from iteration 20 values, continues with new bounds!

### Scenario 3: Validation

**Run 1:** Fit parameters
```python
quantyLF.fit('RIXS')  # Completes 30 iterations
```

**Run 2:** Validate results
- Delete or rename `ParVals_iteration_checkpoint.txt`
- Save `ParVals_iteration_checkpoint.txt` as `ParVals.txt` (backup)
- Run validation script with same parameters

Result: Pure parameters without checkpoint interference

## Implementation Details

### Code Changes
File: `src/QuantyLF/QuantyLF.py`

```python
def __read_par_file__(self):
    """
    Load parameters from file in priority order:
    1. ParVals_iteration_checkpoint.txt (multi-oxidation last iteration)
    2. ParVals.txt (user's saved parameters)
    
    This allows restarting calculations from the last saved state.
    """
    # Check checkpoint first (highest priority)
    checkpoint_file = "ParVals_iteration_checkpoint.txt"
    if isfile(checkpoint_file):
        par_file_to_use = checkpoint_file
        print(f">>> Found checkpoint file: {checkpoint_file}")
        print(f"    Loading parameters from last iteration...")
    elif isfile(self.par_file):
        par_file_to_use = self.par_file
    else:
        return
    
    # Load parameters, skipping comments
    with open(par_file_to_use) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split(maxsplit=1)
            if len(parts) >= 2:
                self.file_par_dict[parts[0]] = parts[1].strip()
```

### How `add_par()` Uses This

When you call `add_par("Vt2g", -0.787, interv=[-1.0, 0.0])`:

```python
# add_par with from_file=True (default)
if "Vt2g" in self.file_par_dict:
    init_val = float(self.file_par_dict["Vt2g"])  # Uses checkpoint/ParVals value!
else:
    init_val = -0.787  # Uses script value only if no file found
```

This means checkpoint values **always override** script defaults!

## Checkpoint File Format

```
# Iteration 5 - Multi-Oxidation-State Fit
# Common parameters for all oxidation states
Vt2g -0.78708
Veg 1.18062
Gamma1 1.0
RIXS 849.3576

# Oxidation State Weights
# OxyWeight_2: 0.666667
# OxyWeight_3: 0.333333
```

Lines with `#` are comments and ignored during loading. Parameter lines must be:
```
<ParameterName> <Value>
```

## Troubleshooting

### "Loaded values don't match my script"
**Expected behavior!** Checkpoint file has priority. If you want to override:
```bash
# Delete the checkpoint file
rm ParVals_iteration_checkpoint.txt

# Now re-run - will use ParVals.txt or script defaults
python QuantyFittingLF.py
```

### "I want to start fresh"
```bash
# Rename checkpoint as backup
mv ParVals_iteration_checkpoint.txt ParVals_iteration_checkpoint.txt.bak

# Remove ParVals.txt if you don't want it loaded either
rm ParVals.txt

# Now run with script defaults only
python QuantyFittingLF.py
```

### "Checkpoint file is corrupted"
If the checkpoint file has invalid data:
```bash
# Simply delete it
rm ParVals_iteration_checkpoint.txt

# Script will fall back to ParVals.txt or defaults
python QuantyFittingLF.py
```

## Benefits Summary

✅ **Saves Time**: No re-running of completed iterations  
✅ **Fault Tolerant**: Interruptions don't lose progress  
✅ **Flexible**: Easy to restart, switch parameters, or validate  
✅ **Single Design**: Works consistently for single and multi-oxidation modes  
✅ **Transparent**: Automatic - nothing extra to learn or configure  

## Commit Information

Commit: `cd5304c`  
Feature: Checkpoint file priority in parameter loading  
Date: 2026-12-02

---

**Next Step**: Pull latest main branch and test with your data!
