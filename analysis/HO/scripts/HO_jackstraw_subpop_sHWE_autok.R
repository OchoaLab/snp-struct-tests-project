############################################################
# apply Jackstraw-LFA on HO subpopulation data using automatically selected k from sHWE results
############################################################
rm(list=ls())
setwd("~/popdiff/analysis/HO")
library(lfa)
library(jackstraw)
library(genio)
library(readr)
library(tibble)
library(BEDMatrix)
options(scipen = 10)
#k=25 # sHWE paper https://academic.oup.com/genetics/article/213/3/759/5930573
source("../functions/snpQC.R")
source("../functions/jackstrawQC.R")
source("../functions/pi0est_mod.R")
dir.create(file.path("outputs"))
dir.create(file.path("figures"))

# read the HO data
filepath <- paste0("data/data")
datBM <- BEDMatrix(filepath) # assumes filepath.bed, .bim and .fam exist

datfam <- genio::read_fam(filepath)
datbim <- genio::read_bim(filepath)
datgenio <- genio::read_plink(filepath)

# Check meta info for samples with pops-annot.txt
print("# Population annotations")
metafam <- genio::read_fam(paste0(filepath, ".fam"))
pops_annot <- read_tsv("data/pops-annot.txt", col_names = TRUE)
pops_annot$regionpop <- NA

for(row in 1:nrow(pops_annot)) {
  if(startsWith(as.character(pops_annot[row, 1]), "# ")) {
    region = substr(as.character(pops_annot[row, 1]), 3, nchar(as.character(pops_annot[row, 1])))
    print(region)
  }
  else if(!startsWith(as.character(pops_annot[row, 1]), "#")) {
    pops_annot[row, "regionpop"] = region
  }
}
ind_comments = sapply(pops_annot$pop, function(x) startsWith(x, "#"))
pops_annot = pops_annot[!ind_comments,]

# metafam$fam ~ pops_annot$pop
if(!all(metafam$fam %in% pops_annot$pop)) {warning("Not all metafam$fam is in subpops.")}
if(sum(metafam$fam %in% pops_annot$pop) != nrow(metafam)) {warning("Not samples have subsubpop labels.")}
metafam$names <- paste(metafam$fam, "_", metafam$id,sep="")
if(!all(metafam$names == rownames(datBM))) {warning("Sample names dont match.")}
colnames(pops_annot)[colnames(pops_annot) == 'fam'] <- 'fam_pops_annot'
metafam_pops <- as_tibble(cbind(metafam, pops_annot[match(metafam$fam, pops_annot$pop),]))

metafam_pops %>% print(width=Inf)

#########
# subpopulations
#########
snpnames <- sapply(colnames(datBM), function(x) substr(x, start=1, stop=regexpr('_',x)-1), USE.NAMES=FALSE)
colnames(datBM) <- snpnames
samplenames <- sapply(rownames(datBM), function(x) substr(x, start=regexpr('_',x)+1,stop=nchar(x)), USE.NAMES=FALSE)
rownames(datBM) <- samplenames
all(rownames(datBM) == datgenio$fam$id)

colnames(datBM) <- datgenio$bim$id
rownames(datBM) <- datgenio$fam$id

set.seed(1)
pops <- unique(metafam_pops$superpop)
suboutdir <- file.path("outputs","subpopulation_autok")
dir.create(suboutdir)

#########
for(i in pops) {
  npop = sum(metafam_pops$superpop == i)
  print(paste("analyzing", i, "with n =", npop))
  
  if(npop < 100) {
    message("## n < 100: not analyzing a very small pop ##")
  } else {
    # sHWE results
    load(file=file.path("outputs","subpopulation_maf01_sHWE",paste0("sHWE_",i,".Rdata")))
    k = srmsd[which.min(abs(srmsd$srmsd)),"k"]

    print(paste0(i,": k=",k))
    
    # .bed, .bim and .fam exist for each subpopulation
    subpop_filepath <- file.path("data","subpopulation_maf01_sHWE",i)
    datsubBM <- BEDMatrix(subpop_filepath)
    
    outsub <- jackstraw_lfa(datsubBM, r=k, FUN = function(x) lfa( x, k ), s=floor(ncol(datsubBM)*.1), B=10, permute_alleles=TRUE)
    outsub <- jackstraw_qc(outsub)
    outsub_ncp <- pvals_nc_chisq(outsub, df = k-1)$p.value
    save(outsub, outsub_ncp, file=file.path(suboutdir,paste0("HO_",i,".Rdata")))
  }
}
