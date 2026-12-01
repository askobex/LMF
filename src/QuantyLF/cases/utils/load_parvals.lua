-- Utility function to load oxidation-state-specific parameter files
-- Usage: parvals = load_parvals_by_oxy(ion, oxy)

function load_parvals_by_oxy(ion, oxy)
    local parvals = {}
    
    -- Construct the parameter file name based on ion and oxidation state
    local parval_file = string.format("../../../ParVals/ParVals_ion%d_oxy%d.txt", ion, oxy)
    
    -- Try to open the file
    local file = io.open(parval_file, "r")
    if not file then
        print(string.format("WARNING: Could not find ParVals file: %s", parval_file))
        print("Falling back to loading ParVals.txt from repository root...")
        parval_file = "../../../ParVals.txt"
        file = io.open(parval_file, "r")
        if not file then
            print("ERROR: Could not find any ParVals file!")
            os.exit(1)
        end
    end
    
    -- Read the file line by line
    for line in file:lines() do
        -- Skip comments and empty lines
        if line:match("^%s*#") or line:match("^%s*$") then
            goto continue
        end
        
        -- Parse key-value pairs
        local key, value = line:match("^(%S+)%s+(.+)$")
        if key and value then
            -- Handle multi-value parameters like XAS_Broad
            if key == "XAS_Broad" or key == "RIXS_Broad" then
                -- Append to table
                if not parvals[key] then
                    parvals[key] = {}
                end
                table.insert(parvals[key], value)
            else
                -- Convert to number if possible
                local num_value = tonumber(value)
                if num_value then
                    parvals[key] = num_value
                else
                    parvals[key] = value
                end
            end
        end
        
        ::continue::
    end
    
    file:close()
    
    print(string.format("Loaded parameters from: %s", parval_file))
    return parvals
end

-- Function to validate that required parameters are present
function validate_parvals(parvals, required_keys)
    local missing = {}
    for _, key in ipairs(required_keys) do
        if not parvals[key] then
            table.insert(missing, key)
        end
    end
    
    if #missing > 0 then
        print(string.format("ERROR: Missing required parameters: %s", table.concat(missing, ", ")))
        os.exit(1)
    end
end
