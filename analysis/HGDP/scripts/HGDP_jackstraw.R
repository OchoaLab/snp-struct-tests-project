############################################################
# apply Jackstraw-LFA on HGDP data
############################################################
rm(list=ls())
setwd("~/popdiff/analysis/HGDP")
library(lfa)
library(jackstraw)
library(genio)
library(readr)
library(tibble)
library(BEDMatrix)
options(scipen = 10)
k = 18 # from SRMSD: HGDP_jackstraw_sHWE.R
# k=16 # taken from sHWE: https://academic.oup.com/genetics/article/213/3/759/5930573
# k=14 # taken from LFA paper

source("../functions/snpQC.R")
source("../functions/jackstrawQC.R")
dir.create(file.path("outputs"))
dir.create(file.path("figures"))

# read the HGDP data
filepath <- paste0("./data/data")
datBM <- BEDMatrix(filepath) # assumes filepath.bed, .bim and .fam exist

datfam <- genio::read_fam(filepath)
datbim <- genio::read_bim(filepath)
datgenio <- genio::read_plink(filepath)

snpnames <- sapply(colnames(datBM), function(x) substr(x, start=1, stop=regexpr('_',x)-1), USE.NAMES=FALSE)
colnames(datBM) <- snpnames
samplenames <- sapply(rownames(datBM), function(x) substr(x, start=regexpr('_',x)+1,stop=nchar(x)), USE.NAMES=FALSE)
rownames(datBM) <- samplenames

# run the jackstraw-LFA on all data ----
set.seed(1)
print("# Jackstraw-LFA")
out <- jackstraw_lfa(datBM, r=k, s=floor(ncol(datBM)*.1), B=10, permute_alleles=TRUE)
save(out, file="./outputs/HGDP_all.Rdata")

# calculating MAF ----
dat_maf <- apply(datBM, 2, maf_snp)
save(out,dat_maf, file="./outputs/HGDP_all.Rdata")
load("./outputs/HGDP_all.Rdata")

# Check meta info for samples with pops-annot.txt
print("# Population annotations")
metafam <- genio::read_fam(paste0(filepath,".fam"))
pops_annot <- read_tsv("data/pops-annot.txt", col_names = TRUE)
pops_annot$regionpop <- NA

for(row in 1:nrow(pops_annot)) {
  if(startsWith(as.character(pops_annot[row, 1]), "# ")) {
    region = substr(as.character(pops_annot[row, 1]), 3, nchar(as.character(pops_annot[row, 1])))
  }
  else if(!startsWith(as.character(pops_annot[row, 1]), "#")) {
    pops_annot[row, "regionpop"] = region
  }
}
# metafam$fam ~ pops_annot$pop
if(!all(metafam$fam %in% pops_annot$pop)) {warning("Not all metafam$fam is in subpops.")}
if(sum(metafam$fam %in% pops_annot$pop) != nrow(metafam)) {warning("Not samples have subsubpop labels.")}
metafam$names <- paste(metafam$fam, "_", metafam$id,sep="")
if(!all(metafam$id == rownames(datBM))) {warning("Sample names dont match.")}
metafam_pops <- as_tibble(cbind(metafam, pops_annot[match(metafam$fam, pops_annot$pop),]))

metafam_pops %>% print(width=Inf)
save(out, dat_maf, metafam_pops, file="./outputs/HGDP_all.Rdata")
load("./outputs/HGDP_all.Rdata")

pdf("figures/HGDP_all.pdf", width=10, height=10)
par(mfrow=c(2,2))
hist(out$p.value, 30, main="Jackstraw-LFA p-values for HGDP", xlim=c(0,1))
qqplot(out$obs.stat, out$null.stat, main="QQ-plot of obs vs null stats", pch=20)
abline(0,1,col="red")
hist(dat_maf,30,main="MAF")
plot(dat_maf, out$obs.stat, main="MAF vs obs stat", pch=".")
dev.off()
rm(out,dat_maf)
gc()

# looking at p-value misbehavior
n.finite <- apply(datBM, 2, function(x) sum(is.finite(x)))
unique.x <- apply(datBM, 2, function(x) length(unique(na.omit(x))))

pdf("figures/boxplot_p_unique.pdf", width=10, height=10)
par(mfrow=c(1,1))
boxplot(-log(out$p.value, 10) ~ as.factor(unique.x))
dev.off()