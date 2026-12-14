#!/bin/bash
#SBATCH -p biostat
##SBATCH -p ochoalab --account=ochoalab
#SBATCH --ntasks-per-node=1
##SBATCH --mail-user=alejandro.ochoa@duke.edu
##SBATCH --mail-type=END,FAIL

module load R/4.1.1-rhel8

# global variables, must be defined outside!
# choose dataset
#name=unstructured-n1000-m500000
#name=admix-n1000-m500000-k3-f0.3-s0.5-g1/pi0-0.1
# choose model too!
#model=lfa
#model=pca
#model=alstructure
# for LFA only, use permute alleles or blank/default
# permute_alleles=--permute_alleles
# permute_alleles=

# constants
d=10

# run!
rep=$SLURM_ARRAY_TASK_ID
time Rscript sim-01-jackstraw.R --bfile $name -r $rep --model $model -d $d $permute_alleles

module purge
