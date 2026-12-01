-- EXAMPLE: How to use oxidation-state-specific parameter files
-- This shows the recommended approach for calculating multiple oxidation states

-- import slater integral values
function addRelPath(dir)
    local spath_unix = debug.getinfo(1, 'S').source:sub(2):gsub("^([^/])", "./%1"):gsub("[^/]*$", "")
    print(spath_unix)
    local spath_win = debug.getinfo(1, 'S').source:sub(2):match("(.*[/\\])")
    dir = dir and (dir .. "/") or ""
    spath_unix = spath_unix .. dir
    spath_win = spath_win .. dir
    package.path = spath_unix .. "?.lua;" .. spath_unix .. "?/init.lua;" .. spath_win .. "?.lua;" .. spath_win .. "?/init.lua;" .. package.path
end

addRelPath('utils')
require "slater_integrals"
require "load_parvals"  -- NEW: Load the utility for oxidation-state files

----------------------------------------------------------------------------
-- STEP 1: Define which ion and oxidation state to calculate
----------------------------------------------------------------------------
-- For Mn²⁺ (d⁵): ion = 25, oxy = 2
-- For Mn³⁺ (d⁴): ion = 25, oxy = 3
-- For Mn⁴⁺ (d³): ion = 25, oxy = 4
-- For Ni²⁺ (d⁸): ion = 28, oxy = 2
-- For Ni³⁺ (d⁷): ion = 28, oxy = 3

local ion = 25  -- Manganese
local oxy = 3   -- Oxidation state +3 (d⁴ configuration)

print(string.format("\n=== Calculating for Ion %d, Oxidation State +%d ===\n", ion, oxy))

----------------------------------------------------------------------------
-- STEP 2: Load oxidation-state-specific parameters
----------------------------------------------------------------------------
-- This function automatically finds and loads the correct parameter file
-- It looks for: ParVals/ParVals_ion25_oxy3.txt
local pars = load_parvals_by_oxy(ion, oxy)

-- Validate that required parameters are present
local required_keys = {
    "tenDq", "tenDqF", "VfScale",
    "zeta_3d", "zeta_2p",
    "Fdd", "Fpd", "Gpd",
    "Udd", "Upd_Udd",
    "XAS_Gamma", "RIXS_Gamma"
}
validate_parvals(pars, required_keys)

print("\nParameters loaded successfully!")
print(string.format("nd (d-electron count) = %d", pars.nd))
print(string.format("tenDq = %.6f", pars.tenDq))
print(string.format("zeta_3d = %.6f", pars.zeta_3d))

----------------------------------------------------------------------------
-- STEP 3: Configure slater integrals from the lookup table
-- These provide the base values that may be scaled by the parameter file
----------------------------------------------------------------------------
local nd, zeta_3d, F2dd, F4dd, zeta_2p, F2pd, G1pd, G3pd, Xzeta_3d, XF2dd, XF4dd
nd, zeta_3d, F2dd, F4dd, zeta_2p, F2pd, G1pd, G3pd, Xzeta_3d, XF2dd, XF4dd = get_slater_integrals(ion, oxy)

print(string.format("\nSlater integrals from lookup table:")
print(string.format("  F2dd = %.3f, F4dd = %.3f", F2dd, F4dd))
print(string.format("  G1pd = %.3f, G3pd = %.3f", G1pd, G3pd))

----------------------------------------------------------------------------
-- STEP 4: Extract parameters from the loaded file
-- These may be scaling factors or direct values
----------------------------------------------------------------------------
local tenDq = pars.tenDq or 1.0
local tenDqF = pars.tenDqF or 1.0
local VfScale = pars.VfScale or 1.0
local Gamma1 = pars.Gamma1 or 1.0

-- Apply scaling if the parameter file specifies scaling factors
-- (Customize this based on your parameter file conventions)
if pars.Fdd then
    F2dd = F2dd * pars.Fdd  -- Example: scale the Slater integral
end

local Fpd = pars.Fpd or (F2pd / 1.3)  -- Use provided value or estimate
local Gpd = pars.Gpd or (G1pd / 1.3)

print(string.format("\nFinal parameters (after scaling):")
print(string.format("  tenDq = %.6f", tenDq))
print(string.format("  Fpd = %.6f, Gpd = %.6f", Fpd, Gpd))

----------------------------------------------------------------------------
-- STEP 5: Use these parameters in your Hamiltonian
-- (This is example pseudocode - adapt to your actual calculation)
----------------------------------------------------------------------------
print("\n=== Setup complete for oxidation state +", oxy, " ===")
print("Now you can proceed with:")
print("  - Crystal field calculations")
print("  - XAS/RIXS spectrum simulations")
print("  - Magnon dispersions")
print("  - etc.")

-- Example: Print all loaded parameters
print("\n=== All loaded parameters ===")
for key, value in pairs(pars) do
    if type(value) == "number" then
        print(string.format("  %s = %.6f", key, value))
    elseif type(value) == "table" then
        print(string.format("  %s = {%s}", key, table.concat(value, ", ")))
    else
        print(string.format("  %s = %s", key, tostring(value)))
    end
end
