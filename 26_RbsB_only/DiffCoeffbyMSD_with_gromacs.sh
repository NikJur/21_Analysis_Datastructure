#!/bin/bash

# Recursively find all sub-sub-folders
find . -type d | while read -r folder; do
    # Check if a TPR file exists in the current folder
    tpr_file=$(find "$folder" -maxdepth 1 -name "*.tpr" | head -n 1)
    if [[ -n "$tpr_file" ]]; then
        # Move into the folder containing the TPR file
        cd "$folder" || continue

        # Skip folder if the first MSD file already exists
        if [[ -f "diff_RbsB_0_100000.xvg" ]]; then
            echo "diff_RbsB_0_100000.xvg already exists in $folder, skipping."
        else
            # Execute the gmx commands if required files exist
            if [[ -f "md_noWater_PBC_unwrapped_1000FRAMES.xtc" && -f "md_0_1002ns.pdb" ]]; then
                echo "Processing folder: $folder"

                # Step 4: Calculate MSD
                if [[ -f "RbsB_backbone_fitted.xtc" ]]; then

                    # List of time ranges for the gmx msd command
                    ranges=(
                        "900000 1000000"
                        "800000 900000"
                        "700000 800000"
                        "600000 700000"
                        "500000 600000"
                        "400000 500000"
                        "300000 400000"
                        "200000 300000"
                        "100000 200000"
                        "0 100000"
                    )

                    # Loop through each range and corresponding output file
                    for i in "${!ranges[@]}"; do
                        start_end=(${ranges[i]})
                        start=${start_end[0]}
                        end=${start_end[1]}
                        output="diff_RbsB_${start}_${end}.xvg"

                        # Execute gmx msd command
                        gmx msd -f md_noWater_PBC_unwrapped_1000FRAMES.xtc -s md_0_1002ns.pdb -o "$output" -b "$start" -e "$end" << EOF
4
EOF
                    done

                else
                    echo "Fitted trajectory RbsB_backbone_fitted.xtc missing in $folder, skipping MSD step."
                fi
            else
                echo "Required input files missing in $folder, skipping."
            fi
        fi

        # Move back to the initial directory
        cd - >/dev/null || exit
    fi
done
