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
source("../functions/pi0est_mod.R")
dir.create(file.path("outputs"))
dir.create(file.path("figures"))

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

set.seed(1)
pops <- unique(metafam_pops$superpop)

subpop_ks <- data.frame(pop=rep(pops,2), n=NA, k=c(rep(20,11),rep(10,11)), ks.p=NA, ks.statistic=NA)

for(i in 1:nrow(subpop_ks)) {
  npop = sum(metafam_pops$superpop == subpop_ks[i,"pop"])
  subpop_ks[i,"n"] = npop
}

#########
k=15
print(k)
for(i in pops) {
  npop = sum(metafam_pops$superpop == i)
  print(paste("analyzing", i, "with n =", npop))

  if(npop < 100) {
    message("## n < 100: not analyzing a very small pop ##")
  } else {
    subdatadir <- file.path("data","subpopulation_maf01_k15")
    dir.create(subdatadir)
    subfigdir <- file.path("figures","subpopulation_maf01_k15")
    dir.create(subfigdir)
    suboutdir <- file.path("outputs","subpopulation_maf01_k15")
    dir.create(suboutdir)

    datsub <- datBM[metafam_pops$superpop == i,]
    famsub <- datgenio$fam[metafam_pops$superpop == i,]
    datsub_maf <- apply(datsub, 2, maf_snp)
    datsub <- datsub[,datsub_maf > .01]
    bimsub <- datgenio$bim[datsub_maf > .01,]
    print(paste0("after subpops + before qc: ", nrow(datsub), " X ",ncol(datsub)))
    qc_rm <- finite_qc(datsub, min.finite=5, dim=2, index=TRUE)
    datsub <- datsub[,qc_rm]
    bimsub <- bimsub[qc_rm,]
    print(paste0("after qc: ", nrow(datsub), " X ",ncol(datsub)))
    datsub_maf <- apply(datsub, 2, maf_snp)

    plink_filename = file.path(subdatadir,i)
    write_plink(file=plink_filename, X=t(datsub), bim=bimsub, fam=famsub)
    rm(datsub)

    datsubBM <- BEDMatrix(plink_filename)
    outsub <- jackstraw_lfa(datsubBM, r=k, FUN = function(x) lfa( x, k ), s=floor(ncol(datsubBM)*.1), B=10, permute_alleles=TRUE)
    outsub <- jackstraw_qc(outsub)
    save(outsub, datsub_maf, file=file.path(suboutdir,paste0("HO_",i,".Rdata")))

    outsub_ncp <- pvals_nc_chisq(outsub, df = k-1)$p.value
    ks_ncp <- ks.test(outsub$p.value, outsub_ncp)
    subpop_ks[subpop_ks$pop == i & subpop_ks$k == k,"ks.p"] = ks_ncp$p.value
    subpop_ks[subpop_ks$pop == i & subpop_ks$k == k,"ks.statistic"] = ks_ncp$statistic
    }
}


#########
k=5
print(k)
for(i in pops) {
  npop = sum(metafam_pops$superpop == i)
  print(paste("analyzing", i, "with n =", npop))

  if(npop < 100) {
    message("## n < 100: not analyzing a very small pop ##")
  } else {
    subdatadir <- file.path("data","subpopulation_maf01_k5")
    dir.create(subdatadir)
    subfigdir <- file.path("figures","subpopulation_maf01_k5")
    dir.create(subfigdir)
    suboutdir <- file.path("outputs","subpopulation_maf01_k5")
    dir.create(suboutdir)

    datsub <- datBM[metafam_pops$superpop == i,]
    famsub <- datgenio$fam[metafam_pops$superpop == i,]
    datsub_maf <- apply(datsub, 2, maf_snp)
    datsub <- datsub[,datsub_maf > .01]
    bimsub <- datgenio$bim[datsub_maf > .01,]
    print(paste0("after subpops + before qc: ", nrow(datsub), " X ",ncol(datsub)))
    qc_rm <- finite_qc(datsub, min.finite=5, dim=2, index=TRUE)
    datsub <- datsub[,qc_rm]
    bimsub <- bimsub[qc_rm,]
    print(paste0("after qc: ", nrow(datsub), " X ",ncol(datsub)))
    datsub_maf <- apply(datsub, 2, maf_snp)

    plink_filename = file.path(subdatadir,i)
    write_plink(file=plink_filename, X=t(datsub), bim=bimsub, fam=famsub)
    rm(datsub)

    datsubBM <- BEDMatrix(plink_filename)
    outsub <- jackstraw_lfa(datsubBM, r=k, FUN = function(x) lfa( x, k ), s=floor(ncol(datsubBM)*.1), B=10, permute_alleles=TRUE)
    outsub <- jackstraw_qc(outsub)
    save(outsub, datsub_maf, file=file.path(suboutdir,paste0("HO_",i,".Rdata")))

    outsub_ncp <- pvals_nc_chisq(outsub, df = k-1)$p.value
    ks_ncp <- ks.test(outsub$p.value, outsub_ncp)
    subpop_ks[subpop_ks$pop == i & subpop_ks$k == k,"ks.p"] = ks_ncp$p.value
    subpop_ks[subpop_ks$pop == i & subpop_ks$k == k,"ks.statistic"] = ks_ncp$statistic
  }
}

#########
k=20
print(k)
for(i in pops) {
  npop = sum(metafam_pops$superpop == i)
  print(paste("analyzing", i, "with n =", npop))
  
  if(npop < 100) {
    message("## n < 100: not analyzing a very small pop ##")
  } else {
    subdatadir <- file.path("data","subpopulation_maf01_k20")
    dir.create(subdatadir)
    subfigdir <- file.path("figures","subpopulation_maf01_k20")
    dir.create(subfigdir)
    suboutdir <- file.path("outputs","subpopulation_maf01_k20")
    dir.create(suboutdir)
    
    datsub <- datBM[metafam_pops$superpop == i,]
    famsub <- datgenio$fam[metafam_pops$superpop == i,]
    datsub_maf <- apply(datsub, 2, maf_snp)
    datsub <- datsub[,datsub_maf > .01]
    bimsub <- datgenio$bim[datsub_maf > .01,]
    print(paste0("after subpops + before qc: ", nrow(datsub), " X ",ncol(datsub)))
    qc_rm <- finite_qc(datsub, min.finite=5, dim=2, index=TRUE)
    datsub <- datsub[,qc_rm]
    bimsub <- bimsub[qc_rm,]
    print(paste0("after qc: ", nrow(datsub), " X ",ncol(datsub)))
    datsub_maf <- apply(datsub, 2, maf_snp)
    
    plink_filename = file.path(subdatadir,i)
    write_plink(file=plink_filename, X=t(datsub), bim=bimsub, fam=famsub)
    rm(datsub)
    
    datsubBM <- BEDMatrix(plink_filename)
    outsub <- jackstraw_lfa(datsubBM, r=k, FUN = function(x) lfa( x, k ), s=floor(ncol(datsubBM)*.1), B=10, permute_alleles=TRUE)
    outsub <- jackstraw_qc(outsub)
    save(outsub, datsub_maf, file=file.path(suboutdir,paste0("HO_",i,".Rdata")))
    
    outsub_ncp <- pvals_nc_chisq(outsub, df = k-1)$p.value
    ks_ncp <- ks.test(outsub$p.value, outsub_ncp)
    subpop_ks[subpop_ks$pop == i & subpop_ks$k == k,"ks.p"] = ks_ncp$p.value
    subpop_ks[subpop_ks$pop == i & subpop_ks$k == k,"ks.statistic"] = ks_ncp$statistic
  }
}


#########
k=10
print(k)
for(i in pops) {
  npop = sum(metafam_pops$superpop == i)
  print(paste("analyzing", i, "with n =", npop))
  
  if(npop < 100) {
    message("## n < 100: not analyzing a very small pop ##")
  } else {
    subdatadir <- file.path("data","subpopulation_maf01_k10")
    dir.create(subdatadir)
    subfigdir <- file.path("figures","subpopulation_maf01_k10")
    dir.create(subfigdir)
    suboutdir <- file.path("outputs","subpopulation_maf01_k10")
    dir.create(suboutdir)
    
    datsub <- datBM[metafam_pops$superpop == i,]
    famsub <- datgenio$fam[metafam_pops$superpop == i,]
    datsub_maf <- apply(datsub, 2, maf_snp)
    datsub <- datsub[,datsub_maf > .01]
    bimsub <- datgenio$bim[datsub_maf > .01,]
    print(paste0("after subpops + before qc: ", nrow(datsub), " X ",ncol(datsub)))
    qc_rm <- finite_qc(datsub, min.finite=5, dim=2, index=TRUE)
    datsub <- datsub[,qc_rm]
    bimsub <- bimsub[qc_rm,]
    print(paste0("after qc: ", nrow(datsub), " X ",ncol(datsub)))
    datsub_maf <- apply(datsub, 2, maf_snp)
    
    plink_filename = file.path(subdatadir,i)
    write_plink(file=plink_filename, X=t(datsub), bim=bimsub, fam=famsub)
    rm(datsub)
    
    datsubBM <- BEDMatrix(plink_filename)
    outsub <- jackstraw_lfa(datsubBM, r=k, FUN = function(x) lfa( x, k ), s=floor(ncol(datsubBM)*.1), B=10, permute_alleles=TRUE)
    outsub <- jackstraw_qc(outsub)
    save(outsub, datsub_maf, file=file.path(suboutdir,paste0("HO_",i,".Rdata")))
    
    outsub_ncp <- pvals_nc_chisq(outsub, df = k-1)$p.value
    ks_ncp <- ks.test(outsub$p.value, outsub_ncp)
    subpop_ks[subpop_ks$pop == i & subpop_ks$k == k,"ks.p"] = ks_ncp$p.value
    subpop_ks[subpop_ks$pop == i & subpop_ks$k == k,"ks.statistic"] = ks_ncp$statistic
  }
}

save(subpop_ks, file="outputs/subpopulation_subsampling/subpop_ks.Rdata")

### compute KS for the original k=25
subpop_ks_k25 <- data.frame(pop=rep(pops,1), n=NA, k=c(rep(25,11)), ks.p=NA, ks.statistic=NA)

for(i in 1:nrow(subpop_ks_k25)) {
  npop = sum(metafam_pops$superpop == subpop_ks_k25[i,"pop"])
  subpop_ks_k25[i,"n"] = npop
}

for(i in pops) {
  npop = sum(metafam_pops$superpop == i)
  print(paste("analyzing", i, "with n =", npop))
  
  if(npop < 100) {
    message("## n < 100: not analyzing a very small pop ##")
  } else {
    subdatadir <- file.path("data","subpopulation_maf01")
    subfigdir <- file.path("figures","subpopulation_maf01")
    suboutdir <- file.path("outputs","subpopulation_maf01")

    load(file=file.path(suboutdir,paste0("HO_",i,".Rdata")))
  
    outsub_ncp <- pvals_nc_chisq(outsub, df = k-1)$p.value
    ks_ncp <- ks.test(outsub$p.value, outsub_ncp)
    subpop_ks_k25[subpop_ks_k25$pop == i & subpop_ks_k25$k == k,"ks.p"] = ks_ncp$p.value
    subpop_ks_k25[subpop_ks_k25$pop == i & subpop_ks_k25$k == k,"ks.statistic"] = ks_ncp$statistic
  }
}

save(subpop_ks_k25, file="outputs/subpopulation_subsampling/subpop_ks_k25.Rdata")
#load(file="outputs/subpopulation_subsampling/subpop_ks.Rdata")

subpop_ks_all <- rbind(within(subpop_ks_k25, rm("ks.p")), subpop_ks)

plot <- ggplot(data = subpop_ks_all, aes(x = k, y = ks.statistic, group = pop, color = pop)) +
  geom_point() +                   # Add points
  geom_line() +                    # Connect points with lines by group
  labs(title = "Scatter Plot of k vs. ks.statistic",
       x = "k",
       y = "KS Statistic") +
  theme_minimal()                 # Use a minimal theme

# Display the plot
print(plot)




# Create a new variable combining 'pop' and 'n' for the legend
subpop_ks_all$group_with_n <- paste(subpop_ks_all$pop, "(n =", subpop_ks_all$n, ")")

# Create the scatter plot
plot <- ggplot(data = subpop_ks_all, aes(x = k, y = ks.statistic, group = group_with_n, color = group_with_n)) +
  geom_point() +                   # Add points
  geom_line() +                    # Connect points with lines by group
  labs(title = "nc-chisq estimation wrt to k in HO subpops",
       x = "LF dimension (k)",
       y = "KS test statistic",
       color = "Population (# sample)") +  # Update legend title
  theme_minimal()                 # Use a minimal theme

# Display the plot
print(plot)
ggsave("figures/subpopulation_subsampling/Accuracy-nc-chisq-HO.png", width=10, height=5)