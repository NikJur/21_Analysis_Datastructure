#!/bin/bash

# Recursively find all sub-sub-folders
find . -type d | while read -r folder; do
    # Check if a TPR file exists in the current folder
    tpr_file=$(find "$folder" -maxdepth 1 -name "*.tpr" | head -n 1)
    
    ############## CHANGE && if not want to JUST do Take_6 or 7 ######!!!!!!!!
    if [[ -n "$tpr_file" ]] && [[ $(basename "$folder") =~ ^Take_[1234567] ]]; then
        # Move into the folder containing the TPR file
        cd "$folder" || continue
        
        # Execute the gmx commands if required files exist
        if [[ -f "md_noWater_PBC_unwrapped_1000FRAMES.xtc" && -f "md_0_1002ns.pdb" ]]; then
            echo "Processing folder: $folder"
            
            # Step 1: Generate RbsB_backbone.pdb
            echo -e "1\n1" | gmx trjconv -f md_noWater_PBC_unwrapped_1000FRAMES.xtc -s md_0_1002ns.pdb -center -dump 0 -o RbsB_backbone.pdb -pbc whole
            
            # Step 2: Generate RbsB_backbone.xtc
            echo -e "1\n1" | gmx trjconv -f md_noWater_PBC_unwrapped_1000FRAMES.xtc -s md_0_1002ns.pdb -center -o RbsB_backbone.xtc -pbc whole
            
            # Step 3: Fit the backbone trajectory
            if [[ -f "RbsB_backbone_reference.pdb" ]]; then
                echo -e "1\n1\n0" | gmx trjconv -f RbsB_backbone.xtc -s RbsB_backbone_reference.pdb -center -o RbsB_backbone_fitted.xtc -fit progressive
            else
                echo "Reference file RbsB_backbone_reference.pdb missing in $folder, skipping fit step."
            fi
            
            # Step 4: Calculate gyration radius
            if [[ -f "RbsB_backbone_fitted.xtc" ]]; then
                echo -e "4" | gmx gyrate -f RbsB_backbone_fitted.xtc -s RbsB_backbone_reference.pdb -o RbsB_gyrate.xvg
            else
                echo "Fitted trajectory RbsB_backbone_fitted.xtc missing in $folder, skipping gyration step."
            fi
        else
            echo "Required input files missing in $folder, skipping."
        fi
        
        # Move back to the initial directory
        cd - >/dev/null || exit
    fi
done

