#!/bin/bash

# Recursively find all sub-sub-folders
find . -type d | while read -r folder; do
    # Check if a TPR file exists in the current folder
    tpr_file=$(find "$folder" -maxdepth 1 -name "*.tpr" | head -n 1)
    if [[ -n "$tpr_file" ]]; then
        # Move into the folder containing the TPR file
        cd "$folder" || continue
        
        # Check if RbsB_sasa.xvg already exists
        if [[ -f "RbsB_eigenval.xvg" ]]; then
            echo "RbsB_eigenval.xvg already exists in $folder, skipping."
        else
            # Execute the gmx commands if required files exist
            if [[ -f "RbsB_backbone_fitted.xtc" && -f "RbsB_backbone_reference.pdb" ]]; then
                echo "Processing folder: $folder"
                
                # Step 4: Calculate SASA
                if [[ -f "RbsB_backbone_fitted.xtc" ]]; then
                    echo -e "4\n4" | gmx covar -s RbsB_backbone_reference.pdb -f RbsB_backbone_fitted.xtc -o RbsB_eigenval.xvg -v RbsB_eigenvec.trr -l RbsB_covar.log
                else
                    echo "Fitted trajectory RbsB_backbone_fitted.xtc missing in $folder, skipping covar step."
                fi
            else
                echo "Required input files missing in $folder, skipping."
            fi
        fi
        
        # Move back to the initial directory
        cd - >/dev/null || exit
    fi
done

