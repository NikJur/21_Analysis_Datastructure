#!/bin/bash

# Recursively find all sub-sub-folders
find . -type d | while read -r folder; do
    # Check if a TPR file exists in the current folder
    tpr_file=$(find "$folder" -maxdepth 1 -name "*.tpr" | head -n 1)
    if [[ -n "$tpr_file" ]]; then
        # Move into the folder containing the TPR file
        cd "$folder" || continue
        
        # Check if RbsB_rmsd.xvg already exists
        if [[ -f "RbsB_rmsd.xvg" ]]; then
            echo "RbsB_rmsd.xvg already exists in $folder, skipping."
        else
            # Execute the gmx commands if required files exist
            if [[ -f "RbsB_backbone_fitted.xtc" && -f "md_0_1002ns.pdb" ]]; then
                echo "Processing folder: $folder"
                
                # Step 4: Calculate RMSD
                if [[ -f "RbsB_backbone_fitted.xtc" ]]; then
                    echo -e "4\n4" | gmx rms -f RbsB_backbone_fitted.xtc -s RbsB_backbone_reference.pdb -o RbsB_rmsd.xvg
                else
                    echo "Fitted trajectory RbsB_backbone_fitted.xtc missing in $folder, skipping RMSD step."
                fi
            else
                echo "Required input files missing in $folder, skipping."
            fi
        fi
        
        # Move back to the initial directory
        cd - >/dev/null || exit
    fi
done

