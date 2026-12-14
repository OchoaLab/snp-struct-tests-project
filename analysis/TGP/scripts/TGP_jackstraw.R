############################################################
# apply Jackstraw-LFA on TGP data
############################################################
rm(list=ls())
setwd("~/popdiff/analysis/TGP")
library(lfa)
library(jackstraw)
library(genio)
library(readr)
library(tibble)
library(BEDMatrix)
library(ggplot2)
options(scipen = 10)
k=12
source("../functions/snpQC.R")
source("../functions/jackstrawQC.R")
dir.create(file.path("outputs"))
dir.create(file.path("figures"))

# read the TGP data
filepath <- paste0("data/data")
datBM <- BEDMatrix(filepath) # assumes filepath.bed, .bim and .fam exist

datfam <- genio::read_fam(filepath)
datbim <- genio::read_bim(filepath)
datgenio <- genio::read_plink(filepath)

# run the jackstraw-LFA on all TGP data ----
set.seed(1)
out <- jackstraw_lfa(datBM, r=k, s=floor(ncol(datBM)*.1), B=10, permute_alleles=TRUE)
save(out, file="./outputs/TGP_all.Rdata")

dat_maf <- apply(datBM, 2, maf_snp)
save(out,dat_maf, file="./outputs/TGP_all.Rdata")
load(file="./outputs/TGP_all.Rdata")

# Check meta info for samples with pops-annot.txt
print("# Population annotations")
metafam <- genio::read_fam(paste0(filepath, ".fam"))
pops_annot <- read_tsv("data/pops-annot.txt", col_names = TRUE, comment = "#")

# metafam$fam ~ pops_annot$pop
if(!all(metafam$fam %in% pops_annot$pop)) {warning("Not all metafam$fam is in subpops.")}
if(sum(metafam$fam %in% pops_annot$pop) != nrow(metafam)) {warning("Not all samples have population codes.")}
metafam$names <- paste(metafam$fam, "_", metafam$id,sep="")
if(!all(metafam$names == rownames(datBM))) {warning("Sample names dont match.")}
metafam_pops <- as_tibble(cbind(metafam, pops_annot[match(metafam$fam, pops_annot$pop),]))

metafam_pops %>% print(width=Inf)
save(out, dat_maf, metafam_pops, file="./outputs/TGP_all.Rdata")
load("./outputs/TGP_all.Rdata")

pdf("figures/TGP_all.pdf",width=10, height=10)
par(mfrow=c(2,2))
hist(out$p.value, 30, main="Jackstraw-LFA p-values for TGP", xlim=c(0,1))
qqplot(out$obs.stat, out$null.stat, main="QQ-plot of obs vs null stats", pch=20)
abline(0,1,col="red")
hist(dat_maf,30,main="MAF")
plot(dat_maf, out$obs.stat, main=paste0("MAF vs obs"), pch=".")
dev.off()
rm(out,dat_maf)
gc()

# Soon to be deleted, as subpopulation-level analysis is moved to *_jackstraw_subpop_sHWE_autok
# #########
# # run the jackstraw-LFA on subpopulation-level ----
# #########
# snpnames <- sapply(colnames(datBM), function(x) substr(x, start=1, stop=regexpr('_',x)-1), USE.NAMES=FALSE)
# colnames(datBM) <- snpnames
# samplenames <- sapply(rownames(datBM), function(x) substr(x, start=regexpr('_',x)+1,stop=nchar(x)), USE.NAMES=FALSE)
# rownames(datBM) <- samplenames
# all(colnames(datBM) == datgenio$bim$id)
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
#     save(outsub, datsub_maf, file=file.path(suboutdir,paste0("TGP_",i,".Rdata")))
# 
#     pdf(file.path(subfigdir,paste0("TGP_",i,".pdf")),width=10, height=10)
#     par(mfrow=c(2,2))
#     hist(outsub$p.value, 30, main=paste0("TGP ",i," P-values; m=",ncol(datsubBM)," n=",nrow(datsubBM)), xlim=c(0,1))
#     qqplot(outsub$obs.stat, outsub$null.stat, main="QQ-plot of obs vs null stats", pch=20)
#     abline(0,1,col="red")
#     hist(datsub_maf,30,main="MAF", xlim=c(0,.5))
#     plot(datsub_maf, outsub$obs.stat, main=paste0("MAF vs obs"), pch=".")
#     dev.off()
#   }
# }
# 
