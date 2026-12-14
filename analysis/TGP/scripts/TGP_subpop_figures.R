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

# custom pi0est, special cases for very small pvalues
source("../functions/pi0est_mod.R")

# full data outputs
load(file="./outputs/TGP_all.Rdata")

subdatadir <- file.path("data","subpopulation_maf01")
subfigdir <- file.path("figures","subpopulation_maf01")
suboutdir <- file.path("outputs","subpopulation_maf01")
k=12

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
    load(file=paste0("./outputs/subpopulation_maf01/TGP_",i,".Rdata"))
    pi0s[pi0s$pops == i,2] <- pi0est_lambda(outsub$p.value)  
    pi0s[pi0s$pops == i,3] <- npop  
  }
}
plot(pi0s$pi0, pi0s$n)
save(pi0s, file=file.path(suboutdir,paste0("TGP_subpopulation_pi0s.Rdata")))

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
    load(file=file.path(suboutdir,paste0("TGP_",i,".Rdata")))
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
pi0s$pi0 <- round(pi0s$pi0,2)
names(pops_ncplist) <- apply(pi0s,1,function(x) paste0(x[1], " pi0=", x[2],3))
#names(pops_ncplist) <- apply(pi0s,1,function(x) paste0(x[1]))
pops_tibble <- stack(pops_ncplist) |> setNames(c("pval", "pop"))
pops_tibble <- pops_tibble[!is.na(pops_tibble$pval),]

ggplot(pops_tibble, aes(x = pval, group = pop)) + 
  geom_histogram(bins = 50) +
  scale_x_continuous(limits = c(0,1), expand=c(0,0)) +
  coord_cartesian(ylim = c(0, 77000)) + 
  facet_wrap(vars(pop), ncol= 5, scales="free_y") +
  theme_bw() + 
  labs(title="P-value for structure in TGP subpopulations",
       x ="Jackstraw-LFA P-values",y="Frequency")
ggsave(filename="figures/subpopulation_maf01/TGP_ncpval_subpops.pdf",width=17.5,height=5)

## nc chisq p-value histograms
pi0s$pi0 <- round(pi0s$pi0,2)
names(pops_plist) <- apply(pi0s,1,function(x) paste0(x[1], " pi0=", x[2],3))
#names(pops_ncplist) <- apply(pi0s,1,function(x) paste0(x[1]))
pops_tibble <- stack(pops_plist) |> setNames(c("pval", "pop"))
pops_tibble <- pops_tibble[!is.na(pops_tibble$pval),]

ggplot(pops_tibble, aes(x = pval, group = pop)) + 
  geom_histogram(bins = 50) +
  scale_x_continuous(limits = c(0,1), expand=c(0,0)) +
  coord_cartesian(ylim = c(0, 77000)) + 
  facet_wrap(vars(pop), ncol= 5, scales="free_y") +
  theme_bw() + 
  labs(title="P-value for structure in TGP subpopulations",
       x ="LFA-Jackstraw P-values",y="Frequency")
ggsave(filename="figures/subpopulation_maf01/TGP_pval_subpops.pdf",width=17.5,height=5)

##############
# trying unicodes
pggdf <- tibble(data=c(rep('EUR  \u03C0\u0302\u2080=0.43',length(pops_tibble$pval[pops_tibble$pop == "EUR"])),
                       rep('EAS  \u03C0\u0302\u2080=0.38',length(pops_tibble$pval[pops_tibble$pop == "EAS"])),
                       rep('AMR  \u03C0\u0302\u2080=0.18',length(pops_tibble$pval[pops_tibble$pop == "AMR"])),
                        rep('SAS  \u03C0\u0302\u2080=0.37',length(pops_tibble$pval[pops_tibble$pop == "SAS"])),
                        rep('AFR  \u03C0\u0302\u2080=0.27',length(pops_tibble$pval[pops_tibble$pop == "AFR"]))),
                p=pops_tibble$pval)
pggdf <- pggdf[!is.na(pggdf$p),]

g = ggplot(pggdf) + geom_histogram(aes(x = p),
                                   breaks = seq(0, 1, 0.01), color = "black", fill = "grey") +
  scale_y_continuous(expand = expansion(c(0, 0.05))) + facet_wrap(vars(data),scales='free_y') + 
  theme_bw(base_size = 12) + xlab("P-values for Population Structure") + ylab("Count")
ggsave(filename="figures/subpopulation_maf01/TGP_pval_subpops.pdf",width=17.5,height=5)

## stat histograms
names(pops_statlist) <- paste0(names(pops_statlist), " Median=", lapply(pops_statlist, function(x) round(median(x,na.rm=TRUE),3)))
pops_tibble <- stack(pops_statlist) |> setNames(c("stat", "pop"))

ggplot(pops_tibble, aes(x = stat, group = pop)) + 
  geom_histogram(bins = 100) +
  facet_wrap(vars(pop), ncol=1, scales="free_y") +
  theme_bw() +
  labs(title="Observed statistics histograms for subpopulations",
       x ="Deviance",y="Frequency")
ggsave(filename="figures/subpopulation_maf01/TGP_stat_subpops.pdf",width=7,height=10)