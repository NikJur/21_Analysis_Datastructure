#!/bin/bash
source ~/.profile
source /ceph/groups/structbio/GROMACS/GROMACS_setup.sh

# Find all subdirectories (excluding hidden directories and venv) and execute the GROMACS commands (excluding the current directory and +1)
find . -mindepth 2 -type d -not -path '*/.*' -not -path '*/venv*' -exec bash -c '
    echo "Executing in $0"
    cd "$0" || exit 1
    echo -e "1" | gmx trjconv -f md_0_1Mu.xtc -s md_0_1Mu.tpr -o md_0_1Mu.pdb -dump 0
    echo -e "1" | gmx trjconv -f md_2_1Mu2ns.xtc -s md_0_1Mu.tpr -o md_0_1Mu.pdb -dump 0
    echo -e "1" | gmx trjconv -f md_2_1002ns.xtc -s md_0_1002ns.tpr -o md_0_1Mu.pdb -dump 0
    echo -e "1" | gmx trjconv -f md_2_1002ns.xtc -s md_2_1002.tpr -o md_0_1Mu.pdb -dump 0
    cd "$OLDPWD"
' {} \;
