############################################################
# Make figures of Jackstraw-LFA pvalues from TGP subpops 
############################################################
rm(list=ls())
setwd("~/popdiff/analysis/TGP")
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
load(file="./outputs/TGP_all.Rdata")

subdatadir <- file.path("data","subpopulation_maf01_sHWE")
subfigdir <- file.path("figures","subpopulation_autok")
suboutdir <- file.path("outputs","subpopulation_autok")
dir.create(subfigdir)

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
    load(file=file.path(suboutdir,paste0("TGP_",i,".Rdata")))
    pi0s[pi0s$pops == i,2] <- pi0est_lambda(outsub$p.value)  
    pi0s[pi0s$pops == i,3] <- npop  
  }
}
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
    
    pops_ncplist <- append(pops_ncplist, list(outsub_ncp))
    
    tmp <- list(outsub$obs.stat)
    names(tmp) <- i
    pops_statlist <- append(pops_statlist, tmp)
  }
}

## p-value histograms
pi0s$pi0 <- round(pi0s$pi0,2)
names(pops_plist) <- apply(pi0s,1,function(x) paste0(x[1], " π₀=", x[2],3))
pops_tibble <- stack(pops_plist) |> setNames(c("pval", "pop"))
pops_tibble <- pops_tibble[!is.na(pops_tibble$pval),]

# Create histograms of p-values for each subpopulation with specified breaks
breaks <- seq(0, 1, length.out = 51) # 51 points to create 50 bins
ggplot(pops_tibble, aes(x = pval)) + 
  geom_histogram(breaks = breaks, fill = "steelblue", color = "black", alpha = 0.7) +
  scale_x_continuous(limits = c(0, 1)) +
  facet_wrap(vars(pop), ncol = 3, scales = "free_y") +
  theme_classic() +
  theme(
    strip.background = element_rect(fill = "lightgray"),
    panel.grid.minor = element_blank()
  ) +
  labs(
       x = "LFA-Jackstraw p-values", 
       y = "Count")

ggsave(filename=file.path(subfigdir,"TGP_pval_subpops.pdf"), device = cairo_pdf, width=14,height=9)

## nc chisq p-value histograms
pi0s$pi0 <- round(pi0s$pi0,2)
names(pops_ncplist) <- apply(pi0s,1,function(x) paste0(x[1], " π₀=", x[2],3))
#names(pops_ncplist) <- apply(pi0s,1,function(x) paste0(x[1]))
pops_tibble <- stack(pops_ncplist) |> setNames(c("pval", "pop"))
pops_tibble <- pops_tibble[!is.na(pops_tibble$pval),]

# Create histograms of p-values for each subpopulation with specified breaks
breaks <- seq(0, 1, length.out = 51) # 51 points to create 50 bins
ggplot(pops_tibble, aes(x = pval)) + 
  geom_histogram(breaks = breaks, fill = "steelblue", color = "black", alpha = 0.7) +
  scale_x_continuous(limits = c(0, 1)) +
  facet_wrap(vars(pop), ncol = 3, scales = "free_y") +
  theme_classic() +
  theme(
    strip.background = element_rect(fill = "lightgray"),
    panel.grid.minor = element_blank()
  ) +
  labs(
       x = "LFA-Jackstraw p-values", 
       y = "Count")
ggsave(filename=file.path(subfigdir,"TGP_ncpval_subpops.pdf"),device = cairo_pdf, width=14,height=9)


