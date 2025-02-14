#!/bin/bash

# Recursively find all sub-sub-folders
find . -type d | while read -r folder; do
    # Check if a TPR file exists in the current folder
    tpr_file=$(find "$folder" -maxdepth 1 -name "*.tpr" | head -n 1)
    if [[ -n "$tpr_file" ]]; then
        # Move into the folder containing the TPR file
        cd "$folder" || continue
        
        # Check if RbsB_sasa.xvg already exists
        if [[ -f "RbsB_sasa.xvg" ]]; then
            echo "RbsB_sasa.xvg already exists in $folder, skipping."
        else
            # Execute the gmx commands if required files exist
            if [[ -f "md_noWater_PBC_unwrapped_1000FRAMES.xtc" && -f "md_0_1002ns.pdb" ]]; then
                echo "Processing folder: $folder"
                
                # Step 4: Calculate SASA
                if [[ -f "RbsB_backbone_fitted.xtc" ]]; then
                    echo -e "1" | gmx sasa -f md_noWater_PBC_unwrapped_1000FRAMES.xtc -s md_0_1002ns.pdb -o RbsB_sasa.xvg -or RbsB_sasa_RES.xvg -probe 0.191 -ndots 4800
                else
                    echo "Fitted trajectory RbsB_backbone_fitted.xtc missing in $folder, skipping SASA step."
                fi
            else
                echo "Required input files missing in $folder, skipping."
            fi
        fi
        
        # Move back to the initial directory
        cd - >/dev/null || exit
    fi
done

