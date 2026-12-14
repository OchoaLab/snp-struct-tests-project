############################################################
# Make figures of Jackstraw-LFA pvalues from HO subpops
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

# custom pi0est, special cases for very small pvalues
source("../functions/pi0est_mod.R")

# full data outputs
load(file="./outputs/HO_all.Rdata")

subdatadir <- file.path("data","subpopulation_maf01")
subfigdir <- file.path("figures","subpopulation_maf01")
suboutdir <- file.path("outputs","subpopulation_maf01")
k=25

# calculate pi0 on subpopulations
set.seed(1)
pops <- unique(metafam_pops$superpop)
pi0s <- data.frame(pops=pops, pi0=NA, n=NA)

for(i in pops) {
  npop = sum(metafam_pops$superpop == i)
  print(paste("analyzing", i, "with n =", npop))
  
  if(npop < 100) {
    message("## n < 100: not analyzing a very small pop ##")
  } else {
    load(file=paste0("./outputs/subpopulation_maf01/HO_",i,".Rdata"))
    pi0s[pi0s$pops == i,2] <- pi0est_lambda(outsub$p.value)  
    pi0s[pi0s$pops == i,3] <- npop  
  }
}
save(pi0s, file=file.path(suboutdir,paste0("HO_subpopulation_pi0s.Rdata")))

## collect stats
pops <- unique(metafam_pops$superpop)
pops_plist <- list()
pops_ncplist <- list()
pops_statlist <- list()

for(i in pops) {
  npop = sum(metafam_pops$superpop == i)
  print(paste("analyzing", i, "with n =", npop))
  
  if(npop < 100) {
    message("## n < 100: not analyzing a very small pop ##")
  } else {
    load(file=file.path(suboutdir,paste0("HO_",i,".Rdata")))
    #outsub, datsub_maf
    
    plink_filename = file.path(subdatadir,i)
    datsubBM <- BEDMatrix(plink_filename)
    
    tmp <- list(outsub$p.value)
    names(tmp) <- i
    pops_plist <- append(pops_plist, tmp)
    
    tmp_nc <- pvals_nc_chisq(outsub, df = k-1)$p.value
    tmp_nc <- list(tmp_nc)
    pops_ncplist <- append(pops_ncplist, tmp_nc)
    
    tmp <- list(outsub$obs.stat)
    names(tmp) <- i
    pops_statlist <- append(pops_statlist, tmp)
  }
}

## nc chisq p-value histograms
pi0s$pi0 <- round(pi0s$pi0,3)
names(pops_ncplist) <- apply(pi0s,1,function(x) paste0(x[1], " pi0=", x[2],3))
pops_tibble <- stack(pops_ncplist) |> setNames(c("pval", "pop"))
pops_tibble <- pops_tibble[!is.na(pops_tibble$pval),]

ggplot(pops_tibble, aes(x = pval, group = pop)) + 
  geom_histogram(bins = 50) +
  scale_x_continuous(limits = c(0,1), expand=c(0,0)) +
  facet_wrap(vars(pop), ncol=4, scales="free_y") +
  theme_bw() + 
  labs(title="NC-Chisq P-value for structure in HO subpopulations",
       x ="P-values",y="Frequency")
ggsave(filename=file.path(subfigdir,"HO_ncpval_subpops.pdf"),width=14,height=14)

## p-value histograms
pi0s$pi0 <- round(pi0s$pi0,3)
names(pops_plist) <- apply(pi0s,1,function(x) paste0(x[1], " pi0=", x[2],3))
pops_tibble <- stack(pops_plist) |> setNames(c("pval", "pop"))
pops_tibble <- pops_tibble[!is.na(pops_tibble$pval),]

ggplot(pops_tibble, aes(x = pval, group = pop)) + 
  geom_histogram(bins = 50) +
  scale_x_continuous(limits = c(0,1), expand=c(0,0)) +
  facet_wrap(vars(pop), ncol=4, scales="free_y") +
  theme_bw() + 
  labs(title="P-value for structure in HO subpopulations",
       x ="P-values",y="Frequency")
ggsave(filename=file.path(subfigdir,"HO_pval_subpops.pdf"),width=14,height=14)

## stat histograms
names(pops_statlist) <- paste0(names(pops_statlist), " Median=", lapply(pops_statlist, function(x) round(median(x,na.rm=TRUE),3)))
pops_tibble <- stack(pops_statlist) |> setNames(c("stat", "pop"))

ggplot(pops_tibble, aes(x = stat, group = pop)) + 
  geom_histogram(bins = 50) +
  facet_wrap(vars(pop), ncol=1, scales="free_y") +
  theme_bw() +
  labs(title="Observed statistics histograms for subpopulations",
       x ="Deviance",y="Frequency")
ggsave(filename=file.path(subfigdir,"HO_stat_subpops.pdf"),width=7,height=15)

# ####################################################################################
# ### All Africa
# datsub <- datBM[metafam_subpops$subpop %in% c("SAfrica","MAfrica","NAfrica"),]
# 
# datsub_maf <- apply(datsub, 2, maf_snp)
# datsub <- datsub[,datsub_maf > .01]
# datsub_maf <- apply(datsub, 2, maf_snp)
# 
# plink_filename = file.path(subdatadir,"AllAfrica")
# write_plink(file=plink_filename, X=t(datsub))
# rm(datsub)
# 
# 
# datsubBM <- BEDMatrix(plink_filename)
# outsub <- jackstraw_lfa(datsubBM, r=k, s=floor(ncol(datsubBM)*.1), B=10)
# outsub <- jackstraw_qc(outsub)
# save(outsub,datsub_maf, file=file.path(suboutdir,paste0("_AllAfrica.Rdata")))
# 
# pdf(file.path(subfigdir,paste0("HO_AllAfrica.pdf")),width=10, height=10)
# par(mfrow=c(2,2))
# hist(outsub$p.value, 30, main=paste0("HO AllAfrica P-values; m=",ncol(datsubBM)," n=",nrow(datsubBM)), xlim=c(0,1))
# qqplot(outsub$obs.stat, outsub$null.stat, main="QQ-plot of obs vs null stats", pch=20)
# abline(0,1,col="red")
# hist(datsub_maf,30,main="MAF", xlim=c(0,.5))
# plot(datsub_maf, outsub$obs.stat, main=paste0("MAF vs obs; cor=",round(cor(datsub_maf, outsub$obs.stat),3)), pch=".")
# dev.off()
# 
# ### All Asia
# datsub <- datBM[metafam_subpops$subpop %in% c("NAsia","SAsia","EAsia"),]
# 
# datsub_maf <- apply(datsub, 2, maf_snp)
# datsub <- datsub[,datsub_maf > .01]
# dim(datsub)
# datsub <- finite_qc(datsub, min.finite=5, dim=2)
# dim(datsub)
# datsub_maf <- apply(datsub, 2, maf_snp)
# 
# plink_filename = file.path(subdatadir,"AllAsia")
# write_plink(file=plink_filename, X=t(datsub))
# rm(datsub)
# 
# datsubBM <- BEDMatrix(plink_filename)
# outsub <- jackstraw_lfa(datsubBM, r=k, s=floor(ncol(datsubBM)*.1), B=10)
# outsub <- jackstraw_qc(outsub)
# save(outsub,datsub_maf, file=file.path(suboutdir,paste0("HO_AllAsia.Rdata")))
# 
# pdf(file.path(subfigdir,paste0("HO_AllAsia.pdf")),width=10, height=10)
# par(mfrow=c(2,2))
# hist(outsub$p.value, 30, main=paste0("HO AllAsia P-values; m=",ncol(datsubBM)," n=",nrow(datsubBM)), xlim=c(0,1))
# qqplot(outsub$obs.stat, outsub$null.stat, main="QQ-plot of obs vs null stats", pch=20)
# abline(0,1,col="red")
# hist(datsub_maf,30,main="MAF", xlim=c(0,.5))
# plot(datsub_maf, outsub$obs.stat, main=paste0("MAF vs obs; cor=",round(cor(datsub_maf, outsub$obs.stat),3)), pch=".")
# dev.off()