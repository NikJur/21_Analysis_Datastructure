#!/bin/bash

# Resource allocation

#SBATCH --mail-type=END,FAIL
#SBATCH --mail-user=nikolai.juraschko@rfi.ac.uk
#SBATCH --qos rfi # The project this running from (Required)
#SBATCH --job-name=PCA_M2PW # Name of the job
#SBATCH --output=%x.%j.out #Output and stat file is now the jobname.jobid.out and jobname.jobid.stats
#SBATCH --error=%x.%j.err #Error file is now the jobname.jobid.err 
#SBATCH --time 0-2:0:0  # Time assigned for the job
#SBATCH --cpus-per-gpu 36  # This number should normally be fixed as "36" to ensure that the system resources are used effectively
#SBATCH --gpus 4  # Number of GPUs needed each node has 4 so requesting more than a multiple of 4 will increase your node count. i.e 1 is one node whereas 5 is 2 nodes.
#SBATCH --ntasks=1
#SBATCH --gpus-per-task=1
set -e

# Enviroment setup

module purge; module load baskerville # To load any modules it you have to purge then load baskerville
module load GROMACS/2023.1-foss-2022a-CUDA-11.7.0 #gives access to gromacs

gmx anaeig -v RbsB_eigenvec.trr -f ALL_md_1000_backbone.xtc -s backbone.pdb -n index.ndx -eig RbsB_eigenval.xvg -first 1 -last 2 -2d

