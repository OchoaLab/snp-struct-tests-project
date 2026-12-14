############################################################
# Apply sHWE to find LF dim in HO full data
############################################################
rm(list=ls())
setwd("~/popdiff/analysis/HO")
library(lfa)
library(jackstraw)
library(genio)
library(readr)
library(tibble)
library(BEDMatrix)
library(ggplot2)
options(scipen = 10)
k=25 # sHWE paper https://academic.oup.com/genetics/article/213/3/759/5930573
source("../functions/snpQC.R")
source("../functions/jackstrawQC.R")
source("../functions/pi0est_mod.R")
dir.create(file.path("outputs"))
dir.create(file.path("figures"))

# load pval_srmsd
library("simtrait")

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

#########
set.seed(1)
datadir <- file.path("data")
figdir <- file.path("figures")
outdir <- file.path("outputs")

kseq=seq(15,25,by=1)
pval_sHWE <- matrix(data=NA, nrow=ncol(datBM), ncol=length(kseq), dimnames=list(colnames(datBM), kseq))
srmsd <- data.frame(k=kseq,srmsd=NA)

for(j in 1:length(kseq)) {
  print(paste("===", kseq[j], "==="))
  lf_k <- lfa(datBM, kseq[j])
  print(paste("= LFA done ="))
  gof_k <- sHWE(datBM, lf_k, 2)
  print(paste("= sHWE done ="))
  srmsd_k <- pval_srmsd(gof_k, causal_indexes = NULL)
  pval_sHWE[,j] <- gof_k
  srmsd[j,"srmsd"] <- srmsd_k 
}
save(pval_sHWE, srmsd, file=file.path(outdir,paste0("sHWE_k15-25.Rdata")))

kseq=seq(26,36,by=1)
pval_sHWE <- matrix(data=NA, nrow=ncol(datBM), ncol=length(kseq), dimnames=list(colnames(datBM), kseq))
srmsd <- data.frame(k=kseq,srmsd=NA)

for(j in 1:length(kseq)) {
  print(paste("===", kseq[j], "==="))
  lf_k <- lfa(datBM, kseq[j])
  print(paste("= LFA done ="))
  gof_k <- sHWE(datBM, lf_k, 2)
  print(paste("= sHWE done ="))
  srmsd_k <- pval_srmsd(gof_k, causal_indexes = NULL)
  pval_sHWE[,j] <- gof_k
  srmsd[j,"srmsd"] <- srmsd_k 
}
save(pval_sHWE, srmsd, file=file.path(outdir,paste0("sHWE_k26-36.Rdata")))

kseq=seq(37,45,by=1)
pval_sHWE <- matrix(data=NA, nrow=ncol(datBM), ncol=length(kseq), dimnames=list(colnames(datBM), kseq))
srmsd <- data.frame(k=kseq,srmsd=NA)

for(j in 1:length(kseq)) {
  print(paste("===", kseq[j], "==="))
  lf_k <- lfa(datBM, kseq[j])
  print(paste("= LFA done ="))
  gof_k <- sHWE(datBM, lf_k, 2)
  print(paste("= sHWE done ="))
  srmsd_k <- pval_srmsd(gof_k, causal_indexes = NULL)
  pval_sHWE[,j] <- gof_k
  srmsd[j,"srmsd"] <- srmsd_k 
}
save(pval_sHWE, srmsd, file=file.path(outdir,paste0("sHWE_k37-45.Rdata")))


###########################
### visualization
library(ggplot2)
library(tidyr)
library(dplyr)
library(gridExtra)

load(file=file.path(outdir,paste0("sHWE_k15-25.Rdata")))
srmsd15 <- srmsd
load(file=file.path(outdir,paste0("sHWE_k26-36.Rdata")))
srmsd26 <- srmsd
load(file=file.path(outdir,paste0("sHWE_k37-45.Rdata")))
srmsd37 <- srmsd
srmsd <- rbind(srmsd15,srmsd26,srmsd37)
#srmsd <- srmsd[13:29,]

# Create scatter plot of SRMSD values by k with connecting line
min_abs_idx <- which.min(abs(srmsd$srmsd))
point_colors <- rep("black", nrow(srmsd))
point_colors[min_abs_idx] <- "red"

p2 <- ggplot(srmsd, aes(x = k, y = srmsd)) +
  geom_line(linewidth = 1, color = "grey") +
  geom_point(size = 3, aes(color = seq_along(k) == min_abs_idx)) +
  scale_color_manual(values = c("black", "red"), guide = "none") +
  geom_hline(yintercept = -0.01, linetype = "dashed", color = "black") +
  geom_hline(yintercept = 0.01, linetype = "dashed", color = "black") +
  labs(
    title = "HO",
    x = "Number of Logistic Factors (d)",
    y = expression(SRMSD[p])
  ) +
  theme_classic() +
  theme(
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 12)
  )

ggsave(filename = file.path(figdir, "sHWE_srmsd_k15-45_HO.png"), plot = p2, width = 5, height = 4, dpi = 300)