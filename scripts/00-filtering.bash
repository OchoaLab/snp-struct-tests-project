# instructions for filtering data originally from pca-assoc-paper

# processing occurs in current dir

data=/home/viiia/docs/ochoalab/obs/pca-assoc-paper/data

# UPDATES:
# - HGDP: code below is based on a previous version that applied --king_cutoff before --geno, which doesn't exist anymore (in PCA --geno is applied before --king_cutoff for HGDP only; other datasets didn't have --geno filters at all).  We could regenerate easily, so this isn't a big issue.  The below-described processing is more uniform so we're keeping!
#   - pops-annot.txt corrected to point to existing file
# - TGP pops-annot.txt was updated since this was generated, to have extra columns.  Shouldn't matter but worth keeping a note of.

for name in hgdp_wgs_autosomes_ld_prune_1000kb_0.3_maf-0.01_king-cutoff-4 HoPacAll_ld_prune_1000kb_0.3_maf-0.01_king-cutoff-4 tgp-nygc-autosomes_ld_prune_1000kb_0.3_maf-0.01_king-cutoff-4; do

    mkdir $name
    cd $name

    # start by linking these external datasets
    ln -s $data/$name/data.bed data.bed
    ln -s $data/$name/data.bim data.bim
    ln -s $data/$name/data.fam data.fam
    # link pop annotations too
    #ln -s $data/$name/pops-annot.txt pops-annot.txt

    # apply reasonable locus missingness filter
    # NOTE: if --geno and --mind are together, --mind is always applied first, which I don't want!  So it has to be two steps
    plink2 --bfile data --geno 0.1 --make-bed --out data2
    
    # if samples are removed, MAF filters must be redone too
    # turns out in the desired order no individuals are removed in second step!  Will not generate these anymore
    #plink2 --bfile data2 --mind 0.1 --maf 0.01 --make-bed --out data3

    # for ease of sharing, let's remove the links and make the new data the only data
    rm data.???
    rm data2.log
    rename data2 data data2.???
    # note that pops-annot remains a link!
    
    cd ..
done

# create archive to share
tar -czf 2022-05-12_missingness-filtered-data.tgz *

# move files to final destination
mv hgdp_wgs_autosomes_ld_prune_1000kb_0.3_maf-0.01_king-cutoff-4/ ../analysis/HGDP/data/
mv HoPacAll_ld_prune_1000kb_0.3_maf-0.01_king-cutoff-4/ ../analysis/HO/data/
mv tgp-nygc-autosomes_ld_prune_1000kb_0.3_maf-0.01_king-cutoff-4/ ../analysis/TGP/data/

# this is actual command for pops-annot.txt files (only HGDP follows different pattern than above loop)
ln -s $data/hgdp_wgs_autosomes_ld_prune_1000kb_0.3_maf-0.01_geno-0.1_king-cutoff-4/pops-annot.txt HGDP/data/pops-annot.txt
ln -s $data/HoPacAll_ld_prune_1000kb_0.3_maf-0.01_king-cutoff-4/pops-annot.txt HO/data/pops-annot.txt
ln -s $data/tgp-nygc-autosomes_ld_prune_1000kb_0.3_maf-0.01_king-cutoff-4/pops-annot.txt TGP/data/pops-annot.txt


# summary: no individual removals, just loci
# only HGDP has massive relative losses

# dataset    m_in n_in   geno    %   m_out
# ---         ---  ---    ---  ---     ---
# HGDP     905838  842 149608 16.5  756230
# HO       189722 2636   1672  0.9  188050 
# TGP     1097415 2390   6261  0.6 1091154
