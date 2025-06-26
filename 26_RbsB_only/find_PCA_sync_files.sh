#!/bin/bash
# This script finds all copies of the specified files in the current directory and subdirectories
# and writes their paths to PCA_rsync_list.txt # for rsync --update -razh -v -P --files-from=PCA_rsync_list.txt ./ vwnh0603@login.baskerville.ac.uk:/bask/projects/j/jgms5830-rfi-ai/Nikolai/21_DataAnal_26_RbsB_PCA/



find . -type f \( \
  -name "RbsB_eigenvec.trr" -o \
  -name "RbsB_backbone_fitted.xtc" -o \
  -name "RbsB_backbone_reference.pdb" -o \
  -name "RbsB_eigenval.xvg" \
\) > PCA_rsync_list.txt

echo "File list saved to PCA_rsync_list.txt"

