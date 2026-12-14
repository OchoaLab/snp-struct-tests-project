### THEORY ###

# validate an estimator of non-central chi square parameters, using ideal data
time Rscript test-nc-chisq.R



### SIM UNSTRUCTURED ###

n=1000
m=500000
name=unstructured-n$n-m$m

# the jackstraw rerun to get nc-chisq stats too
model=lfa; permute_alleles=--permute_alleles; sbatch -a 1-10 --mem=1G -J sim-01-jackstraw-n$n-unstruc-$model$permute_alleles -o sim-01-jackstraw-n$n-unstruc-$model$permute_alleles-%a.out --export=name=$name,model=$model,permute_alleles=$permute_alleles sim-01-jackstraw.q

for rep in {1..10}; do
    # simulate completely unstructured genotypes
    time Rscript sim-00-unstructured.R -n $n -m $m -r $rep
    # 0m21.786s viiiaR5

    # for uploading minimal data to DCC for tests
    # cd ../simulations/$name/
    # tar -czf data.tgz rep-{2,3,4,5,6,7,8,9,10}/data.{bed,bim,fam}
    
    # use plink for HWE calculations
    time Rscript sim-01-hwe-plink.R --bfile $name -r $rep
    # 0m2.307s viiiaR5
    time Rscript sim-01-hwe-plink.R --bfile $name -r $rep --midp
    # 0m1.852s viiiaR5

    # use HardyWeinberg R package for chisq and LRT versions, which in another project (hwe-fst) gave best uniformity
    time Rscript sim-01-hwe-HardyWeinberg.R --bfile $name -r $rep
    # 2m0.380s viiiaR5
    time Rscript sim-01-hwe-HardyWeinberg.R --bfile $name -r $rep --lrt

    # an intermediate, uses labels that were not estimated from the data (they are fixed), but they don't correspond perfectly with true structure
    time Rscript sim-01-fixed-labels.R --bfile $name -r $rep -d 10
    # 31m48.626s DCC
    time Rscript sim-01-fixed-labels.R --bfile $name -r $rep -d 10 -m 0.1
    # 26m23.750s DCC
    
    # the main method, jackstraw LFA!
    time Rscript sim-01-jackstraw.R --bfile $name -r $rep --model lfa -d 10
    # 228m32.058s/1962m30.246s viiiaR5
    time Rscript sim-01-jackstraw.R --bfile $name -r $rep --model lfa -d 10 --permute_alleles
    # 2476m14.118s DCC
    time Rscript sim-01-jackstraw.R --bfile $name -r $rep --model pca -d 10
    # 4843m54.683s DCC
    #time Rscript sim-01-jackstraw.R --bfile $name -r $rep --model alstructure -d 10 # way too slow and mem hungry, never completed all reps even on DCC

    # runs like the above but without jackstraw, to show what happens when models are bad
    time Rscript sim-01-nojackstraw.R --bfile $name -r $rep --model lfa -d 10
    # 14m27.689s/154m59.257s viiiaR5
    time Rscript sim-01-nojackstraw.R --bfile $name -r $rep --model pca -d 10
    # 79m59.288s DCC
    time Rscript sim-01-nojackstraw.R --bfile $name -r $rep --model alstructure -d 10
    # 438m43.537s DCC

    # calculate sRMSDp for all methods (does not recalculate existing data)
    time Rscript sim-02-eval.R --bfile $name -r $rep

    # for limited cases, compare two pi0 estimation methods
    time Rscript sim-09-pi0est-tests.R --bfile $name -r $rep
done

# gather data from all methods and reps into a single table
time Rscript sim-03-table.R --bfile $name --n_rep 10
# 0m1.342s viiiaR5
# version that gather pi0est values for limited test
time Rscript sim-03-table.R --bfile $name --n_rep 10 --pi0est



### SIM ADMIX ###

# partially structured (admixed), rest unstructured tests

# for clarity define all parameters explicitly, no defaults assumed
n=1000
m=500000
k=3
s=0.5
g=1

# try several FST values
for f in 0.3 0.1 0.01; do

    for pi0 in $(seq 0.1 0.1 0.9); do

	name=admix-n$n-m$m-k$k-f$f-s$s-g$g/pi0-$pi0
	echo $name

	for rep in {1..10}; do
	    # simulate genotypes
	    time Rscript sim-00-admix.R -n $n -m $m -p $pi0 -k $k -f $f -s $s -g $g -r $rep
	    # 0m34.760s viiiaR5

	    # use plink for HWE calculations
	    time Rscript sim-01-hwe-plink.R --bfile $name -r $rep
	    # 0m2.184s viiiaR5
	    time Rscript sim-01-hwe-plink.R --bfile $name -r $rep --midp
	    # 0m1.955s viiiaR5
	done

	# these jobs submit all reps as one array job
	# this job runs the following commented-out scripts for all reps
	sbatch -a 1-10 -J sim-01-fixed-labels-f$f-p$pi0 -o sim-01-fixed-labels-f$f-p$pi0-%a.out --export=name=$name sim-01-fixed-labels.q
	# DCC about 48 min total per rep
	
	# NOTE: 1G is enough for lfa, 40G for alstructure and PCA :(
	for model in pca lfa; do
	    # set memory dynamically, only LFA is very efficient
	    if [[ $model = lfa ]]; then mem=1G; else mem=40G; fi
	    sbatch -a 1-10 --mem=$mem -J sim-01-nojackstraw-f$f-p$pi0-$model -o sim-01-nojackstraw-f$f-p$pi0-$model-%a.out --export=name=$name,model=$model sim-01-nojackstraw.q
	done

	# run PCA version, most obvious competitor
	model=pca; permute_alleles=; sbatch -a 1-10 --mem=40G -J sim-01-jackstraw-f$f-p$pi0-$model$permute_alleles -o sim-01-jackstraw-f$f-p$pi0-$model$permute_alleles-%a.out --export=name=$name,model=$model,permute_alleles=$permute_alleles sim-01-jackstraw.q
	# historical LFA version, was not as good, skip it for new FSTs
	#model=lfa; permute_alleles=; sbatch -a 1-10 --mem=1G -J sim-01-jackstraw-f$f-p$pi0-$model$permute_alleles -o sim-01-jackstraw-f$f-p$pi0-$model$permute_alleles-%a.out --export=name=$name,model=$model,permute_alleles=$permute_alleles sim-01-jackstraw.q
	# lfa permute-alleles is best version
	model=lfa; permute_alleles=--permute_alleles; sbatch -a 1-10 --mem=1G -J sim-01-jackstraw-f$f-p$pi0-$model$permute_alleles -o sim-01-jackstraw-f$f-p$pi0-$model$permute_alleles-%a.out --export=name=$name,model=$model,permute_alleles=$permute_alleles sim-01-jackstraw.q
	# we're not running alstructure version anymore, way too slow
	
	for rep in {1..10}; do
	    # calculate sRMSDp and AUCPR for all methods (does not recalculate existing data)
	    time Rscript sim-02-eval.R --bfile $name -r $rep

	    # for limited cases, compare two pi0 estimation methods
	    time Rscript sim-09-pi0est-tests.R --bfile $name -r $rep
	done

	# gather data from all methods and reps into a single table
	time Rscript sim-03-table.R --bfile $name --n_rep 10
	# version that gather pi0est values for limited test
	time Rscript sim-03-table.R --bfile $name --n_rep 10 --pi0est
    done
    
    # to facilitate plots combining pi0's, link unstructured (pi0-1.0) data with this hack:
    cd ../simulations/
    name0=unstructured-n$n-m$m
    name=admix-n$n-m$m-k$k-f$f-s$s-g$g
    ln -s ../$name0 $name/pi0-1.0
    cd ../scripts/

    # make plots that combine all pi0's!
    time Rscript sim-05-boxplots-all-pi0.R --bfile $name
    # version that compares pi0est values for limited test
    time Rscript sim-10-plots-pi0est-tests.R --bfile $name
done

# make an example plot using a single replicate to illustrate how p-value distributions (histograms) influence all the quantities of interest
time Rscript sim-12-fig-pval-hists-pi0.R
# 0m8.736s dell-xps


### VARY N AND FST ###

# now test small sample sizes and small fst series
# fst series will vary in smaller intervals now, and with a smaller range than before
# fix pi0, which was varying before
pi0=0.1
# the rest of the params (m, k, s, g) match the initial admixture simulation
# NOTES:
# - manually exclude n=1000 with both f=0.1,0.01, which were done previously above!
# - DONE BEFORE:
#   - f=0.01,0.1, n=1000
# - ADD HERE:
#   - f=0.02..0.09, n=100..1000
#   - f=0.01,0.1, n=100..900
for f in $(seq 0.01 0.01 0.09) 0.1; do
    for n in $(seq 100 100 1000); do
	name=admix-n$n-m$m-k$k-f$f-s$s-g$g/pi0-$pi0
	echo $name

	for rep in {1..10}; do
	    time Rscript sim-00-admix.R -n $n -m $m -p $pi0 -k $k -f $f -s $s -g $g -r $rep
	    time Rscript sim-01-hwe-plink.R --bfile $name -r $rep
	    time Rscript sim-01-hwe-plink.R --bfile $name -r $rep --midp
	done

	sbatch -a 1-10 -J sim-01-fixed-labels-n$n-f$f -o sim-01-fixed-labels-n$n-f$f-%a.out --export=name=$name sim-01-fixed-labels.q

	for model in pca lfa; do
	    if [[ $model = lfa ]]; then mem=1G; else mem=40G; fi
	    sbatch -a 1-10 --mem=$mem -J sim-01-nojackstraw-n$n-f$f-$model -o sim-01-nojackstraw-n$n-f$f-$model-%a.out --export=name=$name,model=$model sim-01-nojackstraw.q
	done

	model=pca; permute_alleles=; sbatch -a 1-10 --mem=40G -J sim-01-jackstraw-n$n-f$f-$model$permute_alleles -o sim-01-jackstraw-n$n-f$f-$model$permute_alleles-%a.out --export=name=$name,model=$model,permute_alleles=$permute_alleles sim-01-jackstraw.q
	model=lfa; permute_alleles=--permute_alleles; sbatch -a 1-10 --mem=1G -J sim-01-jackstraw-n$n-f$f-$model$permute_alleles -o sim-01-jackstraw-n$n-f$f-$model$permute_alleles-%a.out --export=name=$name,model=$model,permute_alleles=$permute_alleles sim-01-jackstraw.q

	for rep in {1..10}; do
	    time Rscript sim-02-eval.R --bfile $name -r $rep
	done

	time Rscript sim-03-table.R --bfile $name --n_rep 10
    done
done

# make plots that contrast all metrics vs n
time Rscript sim-06-boxplots-all-n.R -m $m -p $pi0 -k $k -f 0.01 -s $s -g $g
# and same for fst
time Rscript sim-07-boxplots-all-fst.R -n 100 -m $m -p $pi0 -k $k -s $s -g $g
# and the 2D (heatmap) plot and model fitting results
time Rscript sim-08-boxplots-all-n-fst.R -m $m -p $pi0 -k $k -s $s -g $g
# unconstrained:
#         a         b         c 
# 0.3450458 0.9856945 0.9926551 
# constrained:
#         a 
# 0.3266487 

# make a big version of my main simulation results, combining what was previously 3 separate figures for each of 3 main cases
# in this case rely on default params instead of having to specify them from terminal
time Rscript sim-11-boxplots-bigger-for-paper.R
# 0m3.133s viiiaR5

# make a plot using all of our data available to justify the nc-chisq approximation
time Rscript sim-13-nc-chisq-plot.R
# NCP: 0.578960093358554
# 0m27.383s duke-ochoa


############
### REAL ###
############

# script details how data for this project was generated starting from "king-cutoff" data from PCA project
bash 00-filtering.bash

# a check that all-homozygote SNPs (which are constant in the regression setting) don't exist in the main datasets
time Rscript check-constant-loci.R
# 3m36.670s viiiaR5

# obtain dimensions of real data (particularly numbers of sub and sub-sub populations, which are potentially tricky due to individual removals (relative to previous papers)
# NOTE: has to be run from within each of ../analysis/{TGP,HGDP,HO}/data/
time Rscript 06-dims.R

# get popkin and FST estimates
# creates GRM files that are ignored by git, placed in data subdirs.
# fst table is in root of analysis
time Rscript 01-popkin.R
# 6m22.071s/74m22.047s viiiaR5
# instantaneous upon reruns, will use existing kinship estimates and not overwrite them!
# numbers change very slightly because GRM has more limited precision than double!

# barplot of FST values per subpop (across all 3 datasets)
# figure added to root of analysis next to table
Rscript 02-fst-plot.R

# plot of popkin figure for each subpopulation
# placed under figure subdirs, will be committed to git
time Rscript 03-popkin-plot.R
# 0m5.657s viiiaR5

# NOTE: Neo has his own jackstraw-lfa runs script that should be performed around here.  I use his p-value distributions in the next script to calculate pi0 estimates

# calculates pi0s with CIs, optionally makes p-value histograms that validate pi0 estimates (a bit redundant with some of Neo's previous plots, but those were missing pi0)
time Rscript 04-pi0-and-fst-regression.R
# 12m15.039s viiiaR5

# make pretty version of table to include in paper
time Rscript 08-table-pretty.R

# makes plots correlating all variables of interest, fits models, makes main figure with fit results
time Rscript 07-regression-plots.R
# 0m1.829s viiiaR5


############
### sHWE ###
############

# one-off DCC run
cd /work/ao128/popdiff/analysis/TGP/scripts
sbatch -a 2-50 TGP_jackstraw_sHWE_AO.q
# 552m42.405s k=2, asked for 10G, used 2.04 GB
# runs 3-20 asked for 5G, apparently max mem was fixed at 2.04 GB for all k!
# runs 21-40, reduced mem again to 3G, jobid 42800991
# runs 41-50, jobid 43855605
# runtime is increasing faster than linear with k!
# 1668m21.401s  k=10 #  1.2d
# 4419m15.454s  k=20 #  3.1d
# 9627m32.600s  k=30 #  6.7d
# 16016m11.498s k=40 # 11.1d
# 23572m16.369s k=50 # 16.4d

# when all k's are done, merge results
time Rscript TGP_jackstraw_sHWE_AO-merge.R
# 0m18.058s k=2-50
# crude plot for progress report
time Rscript TGP_jackstraw_sHWE_AO-merge-plot.R
# min abs(srmsrd):
#    k        srmsd
# 1 41 -0.006620157
