############################################################
# apply Jackstraw-LFA on HO data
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
k=25 # sHWE paper https://academic.oup.com/genetics/article/213/3/759/5930573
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

i="Europe" # originally n=557 (largest subpop)

# save Europe data separately
subdatadir <- file.path("data","subpopulation_subsampling")
dir.create(subdatadir)
subfigdir <- file.path("figures","subpopulation_subsampling")
dir.create(subfigdir)
suboutdir <- file.path("outputs","subpopulation_subsampling")
dir.create(suboutdir)

datsub <- datBM[metafam_pops$superpop == i,]
famsub <- datgenio$fam[metafam_pops$superpop == i,]
datsub_maf <- apply(datsub, 2, maf_snp)
datsub <- datsub[,datsub_maf > .01]
bimsub <- datgenio$bim[datsub_maf > .01,]
print(paste0("after subpops + before qc: ", nrow(datsub), " X ",ncol(datsub)))
qc_rm <- finite_qc(datsub, min.finite=5, dim=2, index=TRUE)
datsub <- datsub[,qc_rm]
bimsub <- bimsub[qc_rm,]
print(paste0("after qc: ", nrow(datsub), " X ",ncol(datsub)))
datsub_maf <- apply(datsub, 2, maf_snp)

plink_filename = file.path(subdatadir,i)
write_plink(file=plink_filename, X=t(datsub), bim=bimsub, fam=famsub)
#rm(datsub)

#datEurope <- BEDMatrix(plink_filename)
datEurope <- datsub
#datgenio <- genio::read_plink(plink_filename)

#########
nsub <- rep(c(450,350,250,150), each=5)
subpop_subsampling <- data.frame(n=nsub, pi0=NA)

for(n in 1:length(nsub)) {
  print(paste0(n, "INTERATION: ", "Subsampling ", i, " with n=",nsub[n]))
  ind <- sample(1:nrow(datEurope), nsub[n], replace = FALSE)
  datsubsampling <- datEurope[ind,]
  
  famsubsampling <- famsub[ind,]
  qc_rm <- finite_qc(datsub, min.finite=2, dim=2, index=TRUE)
  datsubsampling <- datsubsampling[,qc_rm]
  bimsubsampling <- bimsub[qc_rm,]

  print(paste0("-- REMOVED: ", sum(!qc_rm)))
  
  plink_filename = file.path(subdatadir,"tmp_subsampling")
  write_plink(file=plink_filename, X=t(datsubsampling), bim=bimsubsampling, fam=famsubsampling)
  rm(datsubsampling)
  
  datsubBM <- BEDMatrix(plink_filename)
  outsub <- jackstraw_lfa(datsubBM, r=k, FUN = function(x) lfa( x, k ), s=floor(ncol(datsubBM)*.1), B=10, permute_alleles=TRUE)
  outsub <- jackstraw_qc(outsub)
  save(outsub, datsub_maf, file=file.path(suboutdir,paste0("HO_",i,".Rdata")))
  
  subpop_subsampling[n,"pi0"] <- pi0est_lambda(outsub$p.value)
}
subpop_subsampling <- rbind(c(557,0.2893),subpop_subsampling)
save(subpop_subsampling, file="outputs/subpopulation_subsampling/Europe_subsampling.Rdata")

plot(subpop_subsampling$n,subpop_subsampling$pi0,pch=20,xlab="Sample size (n)", ylab="Estimated Pi0", ylim=c(0,.7))