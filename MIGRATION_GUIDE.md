# Migration Guide: Update Your Case Files to Use Oxidation-State Parameters

## Why Migrate?

Your current setup can only handle **one oxidation state at a time** because a single `ParVals.txt` file contains fixed parameters. By migrating to oxidation-state-specific files, you can:

✓ Handle multiple oxidation states in the same script  
✓ Use correct Hartree-Fock F and G parameters for each oxidation state  
✓ Compare results across different oxidation states  
✓ Avoid manual parameter swapping  

## Step 1: Identify Your Case Files

List all `.lua` files that read parameters:

```bash
cd src/QuantyLF/cases
ls *.lua
# Should show: Oh_3d.lua, D3h_3d.lua, etc.
```

## Step 2: Update Each Case File

For each case file, modify the parameter loading section.

### BEFORE (Old Way)

```lua
function ReadParameters()
    local pars = {}
    local citylist = {}
    for line in io.lines("ParVals.txt") do
        local iter = string.gmatch(line, "[^%s]+")
        local name = iter()
        local val = 0
        if name == "RIXS_Broad" or name == "XAS_Broad" then
            val = {tonumber(iter()), tonumber(iter())}
        else
            val = tonumber(iter())
        end
        pars[#pars + 1] = {
            name = name,
            val = val
        }
    end
    return pars
end

pars = ReadParameters()

-- Extract ion and oxy from parameters
ion = 0
oxy = 0
for i = 1, #pars do
    if (pars[i].name == "oxy") then
        oxy = pars[i].val
    end
    if (pars[i].name == "ion") then
        ion = pars[i].val
    end
end

-- Get slater integrals
nd, zeta_3d, F2dd, F4dd, zeta_2p, F2pd, G1pd, G3pd, Xzeta_3d, XF2dd, XF4dd = get_slater_integrals(ion, oxy)
```

### AFTER (New Way - Recommended)

```lua
-- Add this at the top after require statements
require "load_parvals"

-- Define which ion and oxidation state to calculate
local ion = 25  -- Manganese
local oxy = 3   -- Oxidation state +3 (d⁴)

-- Load oxidation-state-specific parameters
pars = load_parvals_by_oxy(ion, oxy)

-- Get slater integrals
nd, zeta_3d, F2dd, F4dd, zeta_2p, F2pd, G1pd, G3pd, Xzeta_3d, XF2dd, XF4dd = get_slater_integrals(ion, oxy)

-- Validate required parameters
validate_parvals(pars, {"tenDq", "Fpd", "Gpd"})

print(string.format("Loaded parameters for ion %d, oxidation state +%d", ion, oxy))
```

## Step 3: Update Parameter Access

### BEFORE (Using array of key-value pairs)

```lua
for i = 1, #pars do
    if (pars[i].name == "tenDq") then
        tenDq = pars[i].val
    end
    if (pars[i].name == "Fpd") then
        Fpd = pars[i].val
    end
end
```

### AFTER (Using direct table access)

```lua
tenDq = pars.tenDq
Fpd = pars.Fpd
Gpd = pars.Gpd
VfScale = pars.VfScale or 1.0
```

## Step 4: Optional - Calculate Multiple Oxidation States

For comparing different oxidation states in one run:

```lua
require "load_parvals"

-- Define ions and oxidation states to calculate
local configs = {
    {ion = 25, oxy = 2, name = "Mn²⁺"},
    {ion = 25, oxy = 3, name = "Mn³⁺"},
    {ion = 25, oxy = 4, name = "Mn⁴⁺"},
}

for _, config in ipairs(configs) do
    print("\n" .. string.rep("=", 60))
    print("Computing " .. config.name)
    print("=", string.rep("=", 60))
    
    -- Load parameters for this configuration
    pars = load_parvals_by_oxy(config.ion, config.oxy)
    
    -- Get slater integrals
    nd, zeta_3d, F2dd, F4dd, zeta_2p, F2pd, G1pd, G3pd, Xzeta_3d, XF2dd, XF4dd = 
        get_slater_integrals(config.ion, config.oxy)
    
    -- Extract parameters
    tenDq = pars.tenDq
    Fpd = pars.Fpd
    Gpd = pars.Gpd
    
    -- Run your calculation here...
    -- ... calculation code ...
end
```

## Step 5: Test the Changes

1. **Keep the old version** as backup
2. **Test with one oxidation state first**
3. **Verify results match** between old and new code
4. **Then test with multiple oxidation states**

## Common Issues and Solutions

| Problem | Solution |
|---------|----------|
| "Could not find ParVals file" | Check that `ParVals_ion25_oxy3.txt` exists in `ParVals/` directory |
| File path errors | Ensure relative paths are correct from your .lua file location |
| Parameters not changing | Verify different `.txt` files are being loaded (check console output) |
| Old parameter values | Make sure you're using the new code, not the old `ReadParameters()` function |

## Checklist

- [ ] Identify all case files that need updating
- [ ] Add `require "load_parvals"` near the top
- [ ] Replace `ReadParameters()` calls with `load_parvals_by_oxy(ion, oxy)`
- [ ] Update parameter access from `pars[i].val` to `pars.key`
- [ ] Update parameter file reference in scripts (from `ParVals.txt` to auto-loading)
- [ ] Add `validate_parvals()` call to check required parameters
- [ ] Test with one oxidation state
- [ ] Verify results match old code
- [ ] Test with multiple oxidation states if desired
- [ ] Delete or archive old `ReadParameters()` function

## Files Needed After Migration

After migration, your project structure should have:

```
LMF/
├── ParVals/
│   ├── ParVals_ion25_oxy2.txt    ✓ Required for oxy 2
│   ├── ParVals_ion25_oxy3.txt    ✓ Required for oxy 3
│   ├── ParVals_ion25_oxy4.txt    ✓ Required for oxy 4
│   └── README.md                 (documentation)
├── ParVals.txt                    (optional fallback)
└── src/QuantyLF/cases/
    └── utils/
        ├── load_parvals.lua       ✓ REQUIRED
        └── slater_integrals.lua   (unchanged)
```

## Quick Start: Minimum Changes

If you want to make minimal changes to get started:

```lua
-- Add at the top (after other requires):
require "load_parvals"

-- Anywhere you have:
pars = ReadParameters()

-- Replace with:
local ion = 25
local oxy = 3  -- Change this for different oxidation states
pars = load_parvals_by_oxy(ion, oxy)

-- Keep everything else the same (mostly)
```

## Support

If you need help:
1. Check `ParVals/README.md` for detailed documentation
2. See `EXAMPLE_oxidation_state_parameters.lua` for a complete working example
3. Review `PARAMETER_REFERENCE.txt` for all available parameters
4. Check the console output—`load_parvals_by_oxy()` prints which file was loaded

## Questions?

**Q: Do I have to migrate all files at once?**
A: No, you can migrate one file at a time and keep old ones running.

**Q: Can I still use ParVals.txt?**
A: Yes, `load_parvals_by_oxy()` falls back to `ParVals.txt` if the specific file isn't found.

**Q: What if I'm missing parameters?**
A: The `validate_parvals()` function will tell you which parameters are missing.

**Q: How do I handle new ions I haven't created files for yet?**
A: Create a new file following the naming convention: `ParVals_ion28_oxy2.txt` (for Ni²⁺)

---

**Next Steps:**
1. Read `OXIDATION_STATE_PARAMETERS_IMPLEMENTATION.md` for overview
2. Review `EXAMPLE_oxidation_state_parameters.lua` for a complete example
3. Update your first case file
4. Test and verify results
5. Update remaining case files
