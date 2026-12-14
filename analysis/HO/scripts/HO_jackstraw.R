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
dir.create(file.path("outputs"))
dir.create(file.path("figures"))

# read the HO data
filepath <- paste0("data/data")
datBM <- BEDMatrix(filepath) # assumes filepath.bed, .bim and .fam exist

datfam <- genio::read_fam(filepath)
datbim <- genio::read_bim(filepath)
datgenio <- genio::read_plink(filepath)

# run the jackstraw-LFA on all HO data ----
set.seed(1)
out <- jackstraw_lfa(datBM, r=k, s=floor(ncol(datBM)*.1), B=10, permute_alleles=TRUE)
save(out, file="./outputs/HO_all.Rdata")

dat_maf <- apply(datBM, 2, maf_snp)
save(out,dat_maf, file="./outputs/HO_all.Rdata")
load(file="./outputs/HO_all.Rdata")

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
save(out, dat_maf, metafam_pops, file="./outputs/HO_all.Rdata")
load("./outputs/HO_all.Rdata")

pdf("figures/HO_all.pdf",width=10, height=10)
par(mfrow=c(2,2))
hist(out$p.value, 30, main="Jackstraw-LFA p-values for HO", xlim=c(0,1))
qqplot(out$obs.stat, out$null.stat, main="QQ-plot of obs vs null stats", pch=20)
abline(0,1,col="red")
hist(dat_maf,30,main="MAF")
plot(dat_maf, out$obs.stat, main="MAF vs obs stat", pch=".")
dev.off()
rm(out,dat_maf)
gc()

# Soon to be deleted, as subpopulation-level analysis is moved to *_jackstraw_subpop_sHWE_autok
# #########
# # run the jackstraw-LFA on subpopulation-level
# #########
# snpnames <- sapply(colnames(datBM), function(x) substr(x, start=1, stop=regexpr('_',x)-1), USE.NAMES=FALSE)
# colnames(datBM) <- snpnames
# samplenames <- sapply(rownames(datBM), function(x) substr(x, start=regexpr('_',x)+1,stop=nchar(x)), USE.NAMES=FALSE)
# rownames(datBM) <- samplenames
# all(rownames(datBM) == datgenio$fam$id)
# 
# colnames(datBM) <- datgenio$bim$id
# rownames(datBM) <- datgenio$fam$id
# 
# set.seed(1)
# pops <- unique(metafam_pops$superpop)
# 
# for(i in pops) {
#   npop = sum(metafam_pops$superpop == i)
#   print(paste(i, "n =", npop))
# }
# 
# for(i in pops) {
#   npop = sum(metafam_pops$superpop == i)
#   print(paste("analyzing", i, "with n =", npop))
#   
#   if(npop < 100) {
#     message("## n < 100: not analyzing a very small pop ##")
#   } else {
#     subdatadir <- file.path("data","subpopulation_maf01")
#     dir.create(subdatadir)
#     subfigdir <- file.path("figures","subpopulation_maf01")
#     dir.create(subfigdir)
#     suboutdir <- file.path("outputs","subpopulation_maf01")
#     dir.create(suboutdir)
#     
#     datsub <- datBM[metafam_pops$superpop == i,]
#     famsub <- datgenio$fam[metafam_pops$superpop == i,]
#     datsub_maf <- apply(datsub, 2, maf_snp)
#     datsub <- datsub[,datsub_maf > .01]
#     bimsub <- datgenio$bim[datsub_maf > .01,]
#     print(paste0("after subpops + before qc: ", nrow(datsub), " X ",ncol(datsub)))
#     qc_rm <- finite_qc(datsub, min.finite=5, dim=2, index=TRUE)
#     datsub <- datsub[,qc_rm]
#     bimsub <- bimsub[qc_rm,]
#     print(paste0("after qc: ", nrow(datsub), " X ",ncol(datsub)))
#     datsub_maf <- apply(datsub, 2, maf_snp)
#     
#     plink_filename = file.path(subdatadir,i)
#     write_plink(file=plink_filename, X=t(datsub), bim=bimsub, fam=famsub)
#     rm(datsub)
#     
#     datsubBM <- BEDMatrix(plink_filename)
#     outsub <- jackstraw_lfa(datsubBM, r=k, s=floor(ncol(datsubBM)*.1), B=20, permute_alleles=TRUE)
#     outsub <- jackstraw_qc(outsub)
#     save(outsub, datsub_maf, file=file.path(suboutdir,paste0("HO_",i,".Rdata")))
# 
#     pdf(file.path(subfigdir,paste0("HO_",i,".pdf")),width=10, height=10)
#     par(mfrow=c(2,2))
#     hist(outsub$p.value, 30, main=paste0("HO ",i," P-values; m=",ncol(datsubBM)," n=",nrow(datsubBM)), xlim=c(0,1))
#     qqplot(outsub$obs.stat, outsub$null.stat, main="QQ-plot of obs vs null stats", pch=20)
#     abline(0,1,col="red")
#     hist(datsub_maf,30,main="MAF", xlim=c(0,.5))
#     plot(datsub_maf, outsub$obs.stat, main=paste0("MAF vs obs"), pch=".")
#     dev.off()
#   }
# }

