############################################################
# Apply sHWE to find LF dim in HO subpopulations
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

metafam_pops %>% print(width=Inf)

#########
# subpopulations
#########
snpnames <- sapply(colnames(datBM), function(x) substr(x, start=1, stop=regexpr('_',x)-1), USE.NAMES=FALSE)
colnames(datBM) <- snpnames
samplenames <- sapply(rownames(datBM), function(x) substr(x, start=regexpr('_',x)+1,stop=nchar(x)), USE.NAMES=FALSE)
rownames(datBM) <- samplenames
all(rownames(datBM) == datgenio$fam$id)

colnames(datBM) <- datgenio$bim$id
rownames(datBM) <- datgenio$fam$id

#########
set.seed(1)
pops <- unique(metafam_pops$superpop)
k=seq(2,25,by=1)

subdatadir <- file.path("data","subpopulation_maf01_sHWE")
dir.create(subdatadir)
subfigdir <- file.path("figures","subpopulation_maf01_sHWE")
dir.create(subfigdir)
suboutdir <- file.path("outputs","subpopulation_maf01_sHWE")
dir.create(suboutdir)

for(i in pops) {
  npop = sum(metafam_pops$superpop == i)
  print(paste("analyzing", i, "with n =", npop))
  
  if(npop < 100) {
    message("## n < 100: not analyzing a very small pop ##")
  } else {
    datsub <- datBM[metafam_pops$superpop == i,]
    famsub <- datgenio$fam[metafam_pops$superpop == i,]
    datsub_maf <- apply(datsub, 2, maf_snp)
    datsub <- datsub[,datsub_maf > .01]
    bimsub <- datgenio$bim[datsub_maf > .01,]
    print(paste0("Subpops before qc: ", nrow(datsub), " X ",ncol(datsub)))
    
    qc_keep <- finite_qc(datsub, perc_missing=0.9, dim=2, index=TRUE)
    datsub <- datsub[,qc_keep]
    bimsub <- bimsub[qc_keep,]
    print(paste0("Subpops after qc: ", nrow(datsub), " X ", ncol(datsub)))
    
    datsub_maf <- apply(datsub, 2, maf_snp)
    datsub <- datsub[,datsub_maf > .01]
    bimsub <- bimsub[datsub_maf > .01,]
    
    plink_filename = file.path(subdatadir,i)
    write_plink(file=plink_filename, X=t(datsub), bim=bimsub, fam=famsub)
    rm(datsub)
    
    datsubBM <- BEDMatrix(plink_filename)
    
    pval_sHWE <- matrix(data=NA, nrow=ncol(datsubBM), ncol=length(k), dimnames=list(colnames(datsubBM), k))
    srmsd <- data.frame(k=k,srmsd=NA)
    
    for(j in 1:length(k)) {
      print(paste("===", k[j], "==="))
      lf_k <- lfa(datsubBM, k[j])
      print(paste("= LFA done ="))
      gof_k <- sHWE(datsubBM, lf_k, 2)
      print(paste("= sHWE done ="))
      srmsd_k <- pval_srmsd(gof_k, causal_indexes = NULL)
      pval_sHWE[,j] <- gof_k
      srmsd[j,"srmsd"] <- srmsd_k 
    }
    save(pval_sHWE, srmsd, file=file.path(suboutdir,paste0("sHWE_",i,".Rdata")))
  }
}

###########################
### visualization
library(ggplot2)
library(tidyr)
library(dplyr)
library(gridExtra)

subdatadir <- file.path("data","subpopulation_maf01_sHWE")
subfigdir <- file.path("figures","subpopulation_maf01_sHWE")
suboutdir <- file.path("outputs","subpopulation_maf01_sHWE")

for(i in pops) {
  npop = sum(metafam_pops$superpop == i)
  print(paste("analyzing", i, "with n =", npop))
  
  if(npop < 100) {
    message("## n < 100: not analyzing a very small pop ##")
  } else {
    load(file.path(suboutdir,paste0("sHWE_",i,".Rdata")))
    
    # Remove any missing values and subsample pval_sHWE
    pval_complete <- pval_sHWE[complete.cases(pval_sHWE), ]
    pval_complete <- pval_complete[seq(1,nrow(pval_complete),by=100),]
    
    pval_long <- as.data.frame(pval_complete) %>%
      tibble::rownames_to_column("SNP") %>%
      pivot_longer(cols = -SNP, names_to = "k", values_to = "pvalue") %>%
      # Convert k to numeric and then to factor with ordered levels
      mutate(k = factor(as.numeric(k), levels = sort(unique(as.numeric(k))))) %>%
      # Filter out non-finite values and ensure p-values are within valid range
      filter(is.finite(pvalue), pvalue > 0, pvalue <= 1)
    
    # Create color palette with enough distinct colors
    n_cols <- ncol(pval_complete)
    cols <- scales::hue_pal()(n_cols)
    
    # Create QQ plot
    p1 <- ggplot(pval_long, aes(sample = pvalue, color = k)) +
      stat_qq(distribution = qunif, size = 0.2) + 
      geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "black") +  # Add diagonal reference line
      labs(x = "Expected p-value (Uniform[0,1])", y = "Observed p-value (1%)") +
      scale_color_manual(values = cols) +
      theme_classic() +
      guides(color = guide_legend(title = "k")) +
      coord_equal()
    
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
        x = "Number of Latent Factors (k)",
        y = "SRMSD"
      ) +
      theme_classic() +
      theme(
        axis.text = element_text(size = 10),
        axis.title = element_text(size = 12)
      )
    
    # Combine plots side-by-side
    combined_plot <- grid.arrange(p1, p2, ncol = 2, 
                                  top = textGrob(paste("HO", i, "LF Dimension Search"), 
                                                 gp = gpar(fontsize = 14)))
    #combined_plot
    ggsave(file.path(subfigdir, paste0("HO_qq_srmsd_",i,".pdf")), combined_plot, width = 12, height = 5)
    
    ## All histograms
    pval_complete <- pval_sHWE[,1:12]
    # Convert matrix to a tidy format for ggplot
    pval_df_long <- as.data.frame(pval_complete) %>%
      pivot_longer(cols = everything(), 
                   names_to = "k", 
                   values_to = "pvalue") %>%
      # Make k a factor for better plotting order
      mutate(k = factor(as.numeric(k), levels = sort(unique(as.numeric(k)))))
    
    # Calculate the expected count for a uniform distribution (total count / number of bins)
    total_count <- nrow(pval_sHWE)
    n_bins <- 30
    expected_count <- total_count / n_bins
    
    # Create histograms for each k value in a grid with uniform reference line
    ggplot(pval_df_long, aes(x = pvalue)) +
      geom_histogram(bins = n_bins, fill = "white", color = "black") +
      # Add a horizontal line representing uniform distribution
      geom_hline(yintercept = expected_count, color = "red", linetype = "dashed") +
      facet_wrap(~ k, nrow = 3, ncol = 4) +
      scale_x_continuous(limits = c(0, 1)) +
      labs(
        title = paste("HO", i, "sHWE P-values"),
        x = "P-value",
        y = "Count"
      ) +
      theme_classic() +
      theme(
        strip.background = element_rect(fill = "lightgray"),
        strip.text = element_text(size = 10, face = "bold"),
        plot.title = element_text(hjust = 0.5, size = 14)
      )
    
    # Save the plot
    ggsave(file.path(subfigdir, paste0("HO_sHWE_",i,".pdf")), width = 8, height = 6)
  }
}

## Plot all srmsd
pops <- unique(metafam_pops$superpop)
srmsd_df <- data.frame()

for(i in pops) {
  npop = sum(metafam_pops$superpop == i)
  print(paste("analyzing", i, "with n =", npop))
  
  if(npop < 100) {
    message("## n < 100: not analyzing a very small pop ##")
  } else {
    load(file=file.path(suboutdir,paste0("sHWE_",i,".Rdata")))
    srmsd$pop <- i

    srmsd_df <- rbind(srmsd_df, srmsd)
  }
}

# First identify the minimum absolute SRMSD point for each population
srmsd_min <- srmsd_df %>%
  group_by(pop) %>%
  mutate(min_abs_srmsd = min(abs(srmsd))) %>%
  mutate(is_min = (abs(srmsd) == min_abs_srmsd))

# Now plot with the minimum points highlighted in red
srmsd_min %>%
  ggplot(aes(x = k, y = srmsd, group = pop)) +
  geom_line(linewidth = .5, color = "lightgrey") +
  geom_point(aes(color = is_min), size = 1) +
  scale_color_manual(values = c("black", "red"), guide = "none") +
  geom_hline(yintercept = 0, linewidth = .7, color = "#008200") +
  geom_hline(yintercept = -0.01, linewidth = .5, linetype = "dotted", color = "black") +
  geom_hline(yintercept = 0.01, linewidth = .5, linetype = "dotted", color = "black") +
  scale_x_continuous(breaks = unique(srmsd_min$k)[seq(1, length(unique(srmsd_min$k)), by = 3)]) +
  labs(
    x = "Number of Logistic Factors (d)",
    y = expression(SRMSD[p])
  ) +
  theme_classic() +
  theme(
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 12)
  ) +
  facet_wrap(~ pop, ncol = 4, scales = "free_y")

ggsave(filename=file.path(subfigdir,"HO_srmsd_subpops.pdf"), width=10,height=7)
