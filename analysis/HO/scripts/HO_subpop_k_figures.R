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

# custom pi0est, special cases for very small pvalues
source("../functions/pi0est_mod.R")

# full data outputs
load(file="./outputs/HO_all.Rdata")

k=20
subdatadir <- file.path("data",paste0("subpopulation_maf01_k",k))
subfigdir <- file.path("figures",paste0("subpopulation_maf01_k",k))
suboutdir <- file.path("outputs",paste0("subpopulation_maf01_k",k))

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
    load(file=file.path(suboutdir, paste0("HO_",i,".Rdata")))
    pi0s[pi0s$pops == i,2] <- pi0est_lambda(outsub$p.value)  
    pi0s[pi0s$pops == i,3] <- npop  
  }
}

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
