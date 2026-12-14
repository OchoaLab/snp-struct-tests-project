#!/bin/bash
##SBATCH -p biostat
#SBATCH -p ochoalab --account=ochoalab
#SBATCH --job-name=TGP
#SBATCH --output=TGP-%a.out
#SBATCH --mem=3G
#SBATCH --ntasks-per-node=1
##SBATCH --mail-user=alejandro.ochoa@duke.edu
##SBATCH --mail-type=END,FAIL

module load R/4.1.1-rhel8
#module load R/4.4.3

# run!
k=$SLURM_ARRAY_TASK_ID
# NOTE: use a single thread per run!
time Rscript TGP_jackstraw_sHWE_AO.R $k

module unload purge
