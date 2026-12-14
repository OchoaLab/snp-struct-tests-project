############################################################
# Apply sHWE to find LF dim in HGDP full data
############################################################
rm(list=ls())
setwd("~/popdiff/analysis/HGDP")
library(lfa)
library(jackstraw)
library(genio)
library(readr)
library(tibble)
library(BEDMatrix)
library(ggplot2)
options(scipen = 10)
k=16 # taken from sHWE: https://academic.oup.com/genetics/article/213/3/759/5930573
source("../functions/snpQC.R")
source("../functions/jackstrawQC.R")
source("../functions/pi0est_mod.R")
dir.create(file.path("outputs"))
dir.create(file.path("figures"))

# load pval_srmsd
library("simtrait")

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

#########
set.seed(1)
datadir <- file.path("data")
figdir <- file.path("figures")
outdir <- file.path("outputs")

kseq=seq(12,36,by=1)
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
save(pval_sHWE, srmsd, file=file.path(outdir,paste0("sHWE_k12-36.Rdata")))

###########################
### visualization
library(ggplot2)
library(tidyr)
library(dplyr)
library(gridExtra)
load(file.path(outdir,paste0("sHWE_k12-36.Rdata")))
#srmsd <- srmsd[1:17,]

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
    title = "HGDP",
    x = "Number of Logistic Factors (d)",
    y = expression(SRMSD[p])
  ) +
  theme_classic() +
  theme(
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 12)
  )

ggsave(filename = file.path(figdir, "sHWE_srmsd_k12-36_HGDP.png"), plot = p2, width = 5, height = 4, dpi = 300)