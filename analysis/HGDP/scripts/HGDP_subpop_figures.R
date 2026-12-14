############################################################
# Making the figures for HGDP subpopulations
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

# custom pi0est, special cases for very small pvalues
source("../functions/pi0est_mod.R")

# full data outputs
load("./outputs/HGDP_all.Rdata")

# subdatadir <- file.path("data","subpopulation_maf01")
subfigdir <- file.path("figures","subpopulation_autok")
suboutdir <- file.path("outputs","subpopulation_autok")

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
    load(file=paste0("./outputs/subpopulation_autok/HGDP_",i,".Rdata"))
    pi0s[pi0s$pops == i,2] <- pi0est_lambda(outsub$p.value)  
    pi0s[pi0s$pops == i,3] <- npop  
  }
}
save(pi0s, file=file.path(suboutdir,paste0("HGDP_subpopulation_pi0s.Rdata")))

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
    load(file=file.path(suboutdir,paste0("HGDP_",i,".Rdata")))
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
pi0s <- pi0s[!is.na(pi0s$pi0),]
pi0s$pi0 <- round(pi0s$pi0,3)
names(pops_ncplist) <- apply(pi0s,1,function(x) paste0(x[1], " pi0=", x[2],3))
pops_tibble <- stack(pops_ncplist) |> setNames(c("pval", "pop"))
pops_tibble <- pops_tibble[!is.na(pops_tibble$pval),]

ggplot(pops_tibble, aes(x = pval, group = pop)) + 
  geom_histogram(bins = 50) +
  scale_x_continuous(limits = c(0,1), expand=c(0,0)) +
  coord_cartesian(ylim = c(0, 43000)) + 
  facet_wrap(vars(pop), ncol=4, scales="free_y") +
  theme_bw() + 
  labs(title="P-value for structure in HGDP subpopulations",
       x ="P-values",y="Frequency")
ggsave(filename="figures/subpopulation_maf01/HGDP_ncpval_subpops.pdf",width=14,height=5)

## p-value histograms
pi0s <- pi0s[!is.na(pi0s$pi0),]
pi0s$pi0 <- round(pi0s$pi0,3)
names(pops_plist) <- apply(pi0s,1,function(x) paste0(x[1], " pi0=", x[2],3))
pops_tibble <- stack(pops_plist) |> setNames(c("pval", "pop"))
pops_tibble <- pops_tibble[!is.na(pops_tibble$pval),]

ggplot(pops_tibble, aes(x = pval, group = pop)) + 
  geom_histogram(bins = 50) +
  scale_x_continuous(limits = c(0,1), expand=c(0,0)) +
  coord_cartesian(ylim = c(0, 43000)) + 
  facet_wrap(vars(pop), ncol=4, scales="free_y") +
  theme_bw() + 
  labs(title="P-value for structure in HGDP subpopulations",
       x ="P-values",y="Frequency")
ggsave(filename="figures/subpopulation_maf01/HGDP_pval_subpops.pdf",width=14,height=5)

## stat histograms
names(pops_statlist) <- paste0(names(pops_statlist), " Median=", lapply(pops_statlist, function(x) round(median(x,na.rm=TRUE),3)))
pops_tibble <- stack(pops_statlist) |> setNames(c("stat", "pop"))

ggplot(pops_tibble, aes(x = stat, group = pop)) + 
  geom_histogram(bins = 100) +
  facet_wrap(vars(pop), ncol=1, scales="free_y") +
  theme_bw() +
  labs(title="Observed statistics histograms for subpopulations",
       x ="Deviance",y="Frequency")
ggsave(filename="figures/subpopulation_maf01/HGDP_stat_subpops.pdf",width=7,height=10)