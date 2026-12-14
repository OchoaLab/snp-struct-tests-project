#!/bin/bash
#SBATCH -p biostat
##SBATCH -p ochoalab --account=ochoalab
#SBATCH --mem=40G
#SBATCH --ntasks-per-node=1
##SBATCH --mail-user=alejandro.ochoa@duke.edu
##SBATCH --mail-type=END,FAIL

module load R/4.1.1-rhel8

# global variables, must be defined outside!
# choose dataset
#name=unstructured-n1000-m500000
#name=admix-n1000-m500000-k3-f$f-s0.5-g1/pi0-$pi0

# constants
d=10
m=0.1

# run!
rep=$SLURM_ARRAY_TASK_ID
time Rscript sim-01-hwe-HardyWeinberg.R --bfile $name -r $rep
time Rscript sim-01-hwe-HardyWeinberg.R --bfile $name -r $rep --lrt
time Rscript sim-01-fixed-labels.R --bfile $name -r $rep -d $d
time Rscript sim-01-fixed-labels.R --bfile $name -r $rep -d $d -m $m

module purge
