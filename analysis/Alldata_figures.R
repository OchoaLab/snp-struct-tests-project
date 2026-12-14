rm(list=ls())
setwd("~/popdiff/analysis/")
require(ggplot2)
library(grid)
library(tibble)
library(jackstraw)
library(qqman)
library(genio)
library(tidyverse)

source("functions/pi0est_mod.R")

theme_complete_bw <- function(base_size = 12, base_family = "") 
{
  theme_grey(base_size = base_size, base_family = base_family) %+replace% 
    theme(
      aspect.ratio=1,
      axis.line =         element_blank(),
      axis.text.x =       element_text(size = base_size * 0.8 , lineheight = 0.9, colour = "black", vjust = 1),
      axis.text.y =       element_text(size = base_size * 0.8, lineheight = 0.9, colour = "black", hjust = 1),
      axis.ticks =        element_line(colour = "black"),
      axis.title.x =      element_text(size = base_size, vjust = 0.5),
      axis.title.y =      element_text(size = base_size, angle = 90, vjust = 0.5),
      axis.ticks.length = unit(0.15, "cm"),
      axis.ticks.margin = unit(0.1, "cm"),
      
      legend.background = element_rect(colour=NA), 
      legend.key =        element_rect(fill = NA, colour = "black", size = 0.25),
      legend.key.size =   unit(1.2, "lines"),
      legend.text =       element_text(size = base_size * 0.8),
      legend.title =      element_text(size = base_size * 0.8, face = "bold", hjust = 0),
      legend.position =   "right",
      
      panel.background = element_rect(fill = "white", colour = NA), 
      panel.border =     element_rect(fill = NA, colour = "grey50"), 
      panel.grid.major = element_line(colour = "grey90", size = 0.2), 
      panel.grid.minor = element_line(colour = "grey98", size = 0.5), 
      panel.margin =     unit(0.25, "lines"),
      
      strip.background = element_rect(fill = "grey", colour = "grey"), 
      strip.text.x =     element_text(colour = "black", size = base_size),
      strip.text.y =     element_text(colour = "black", size = base_size, angle = -90),
      
      plot.background =  element_rect(colour = NA, fill = "white"),
      plot.title =       element_text(size = base_size * 1.2),
      plot.margin =      unit(c(1, 1, 0.5, 0.5), "lines"))
}

K=100

manhattan <- function(x, chr="CHR", bp="BP", p="P", snp="SNP", 
                      col=c("gray10", "gray60"), chrlabs=NULL,
                      suggestiveline=FALSE, genomewideline=FALSE, 
                      highlight=NULL, logp=TRUE, annotatePval = NULL, annotateTop = TRUE, pch=20, cex=.3, ...) {
  
  # Not sure why, but package check will warn without this.
  CHR=BP=P=index=NULL
  
  # Check for sensible dataset
  ## Make sure you have chr, bp and p columns.
  if (!(chr %in% names(x))) stop(paste("Column", chr, "not found!"))
  if (!(bp %in% names(x))) stop(paste("Column", bp, "not found!"))
  if (!(p %in% names(x))) stop(paste("Column", p, "not found!"))
  ## warn if you don't have a snp column
  if (!(snp %in% names(x))) warning(paste("No SNP column found. OK unless you're trying to highlight."))
  ## make sure chr, bp, and p columns are numeric.
  if (!is.numeric(x[[chr]])) stop(paste(chr, "column should be numeric. Do you have 'X', 'Y', 'MT', etc? If so change to numbers and try again."))
  if (!is.numeric(x[[bp]])) stop(paste(bp, "column should be numeric."))
  if (!is.numeric(x[[p]])) stop(paste(p, "column should be numeric."))
  
  # Create a new data.frame with columns called CHR, BP, and P.
  # d=data.frame(CHR=x[[chr]], BP=x[[bp]], P=x[[p]], pos = NA, index = NA) # with millions of SNPs, create dataframe at once 
  #  rather than dynamically allocated(see line 72-73, and remove line 87 and line 91 )
  
  # If the input data frame has a SNP column, add it to the new data frame you're creating.
  if (!is.null(x[[snp]])) d = data.frame(CHR=x[[chr]], BP=x[[bp]], P=x[[p]], pos = NA, index = NA ,SNP=x[[snp]], stringsAsFactors = FALSE) else 
    d = data.frame(CHR=x[[chr]], BP=x[[bp]], P=x[[p]], pos = NA, index = NA)
  
  
  d <- d[order(d$CHR, d$BP), ]
  #d$logp <- ifelse(logp, yes=-log10(d$P), no=d$P)
  if (logp) {
    d$logp <- -log10(d$P)
  } else {
    d$logp <- d$P
  }
  
  d$index = rep.int(seq_along(unique(d$CHR)), times = tapply(d$SNP,d$CHR,length))  # replcace the for loop of line 92-96 to improve efficiency
  
  nchr = length(unique(d$CHR))
  if (nchr==1) { ## For a single chromosome
    ## Uncomment the next two linex to plot single chr results in Mb
    #options(scipen=999)
    #d$pos=d$BP/1e6
    d$pos=d$BP
    #  ticks=floor(length(d$pos))/2+1          ## unused, from code line: 169
    xlabel = paste('Chromosome',unique(d$CHR),'position')
    #  labs = ticks          ## unused, from code line: 169
  } else { ## For multiple chromosomes
    lastbase=0
    ticks=NULL
    for (i in unique(d$index)) {
      if (i==1) {
        d[d$index==i, ]$pos=d[d$index==i, ]$BP
      } else {
        ## chromosome position maybe not start at 1, eg. 9999. So gaps may be produced. 
        lastbase = lastbase +max(d[d$index==(i-1),"BP"])   # replace line 128
        d[d$index == i,"BP"] = d[d$index == i,"BP"]-min(d[d$index==i,"BP"]) +1
        d[d$index == i, "pos"] = d[d$index == i,"BP"] + lastbase    # replace line 129
        # lastbase=lastbase+tail(subset(d,index==i-1)$BP, 1)
        # d[d$index==i, ]$pos=d[d$index==i, ]$BP+lastbase
        
      }
      # Old way: assumes SNPs evenly distributed
      # ticks=c(ticks, d[d$index==i, ]$pos[floor(length(d[d$index==i, ]$pos)/2)+1])
      # New way: doesn't make that assumption
      # ticks = c(ticks, (min(d[d$index == i,]$pos) + max(d[d$index == i,]$pos))/2 + 1)  # see line 136, to reduce the burden of for loop 
    }
    ticks <-tapply(d$pos,d$index,quantile,probs=0.5)   # replace line 135
    xlabel = 'Chromosome'
    #labs = append(unique(d$CHR),'') ## I forgot what this was here for... if seems to work, remove.
    labs <- unique(d$CHR)
  }
  
  # Initialize plot
  xmax = ceiling(max(d$pos) * 1.03)
  xmin = floor(max(d$pos) * -0.03)
  
  # The old way to initialize the plot
  # plot(NULL, xaxt='n', bty='n', xaxs='i', yaxs='i', xlim=c(xmin,xmax), ylim=c(ymin,ymax),
  #      xlab=xlabel, ylab=expression(-log[10](italic(p))), las=1, pch=20, ...)
  
  
  # The new way to initialize the plot.
  ## See http://stackoverflow.com/q/23922130/654296
  ## First, define your default arguments
  def_args <- list(xaxt='n', bty='n', xaxs='i', yaxs='i', las=1, pch=pch, cex=cex,
                   cex.axis=2, cex.lab=2,
                   xlim=c(xmin,xmax), ylim=c(0,ceiling(max(d$logp))),
                   xlab=xlabel, ylab=expression(-log[10](italic(p))))
  
  ## Next, get a list of ... arguments
  #dotargs <- as.list(match.call())[-1L]
  dotargs <- list(...)
  # Increase left margin
  par(mar = c(5, 7, 4, 2) + 0.1, mgp = c(4, 1.5, 0))
  ## And call the plot function passing NA, your ... arguments, and the default
  ## arguments that were not defined in the ... arguments.
  do.call("plot", c(NA, dotargs, def_args[!names(def_args) %in% names(dotargs)]))
  
  # If manually specifying chromosome labels, ensure a character vector and number of labels matches number chrs.
  if (!is.null(chrlabs)) {
    if (is.character(chrlabs)) {
      if (length(chrlabs)==length(labs)) {
        labs <- chrlabs
      } else {
        warning("You're trying to specify chromosome labels but the number of labels != number of chromosomes.")
      }
    } else {
      warning("If you're trying to specify chromosome labels, chrlabs must be a character vector")
    }
  }
  
  # Add an axis. 
  if (nchr==1) { #If single chromosome, ticks and labels automatic.
    axis(1, cex.axis=2, ...)
  } else { # if multiple chrs, use the ticks and labels you created above.
    axis(1, at=ticks, labels=labs, cex.axis=2, ...)
  }
  
  # Create a vector of alternatiting colors
  #col=rep(col, max(d$CHR))  # replaced by line 187
  col = rep_len(col, max(d$index))  ## mean this one?  the results are same
  
  # Add points to the plot
  if (nchr==1) {
    with(d, points(pos, logp, pch=pch, cex=cex, col=col[1], ...))
  } else {
    # if multiple chromosomes, need to alternate colors and increase the color index (icol) each chr.
    icol=1
    for (i in unique(d$index)) {
      #with(d[d$index==unique(d$index)[i], ], points(pos, logp, col=col[icol], pch=20, ...))
      points(d[d$index==i,"pos"], d[d$index==i,"logp"], col=col[icol], pch=pch, cex=cex, ...)
      icol=icol+1
    }
  }
  
  # Add suggestive and genomewide lines
  if (suggestiveline) abline(h=suggestiveline, col="blue")
  if (genomewideline) abline(h=genomewideline, col="red")
  
  # Highlight snps from a character vector
  if (!is.null(highlight)) {
    if (any(!(highlight %in% d$SNP))) warning("You're trying to highlight SNPs that don't exist in your results.")
    d.highlight=d[which(d$SNP %in% highlight), ]
    with(d.highlight, points(pos, logp, col="green3",  pch=pch, cex=cex, ...)) 
  }
  
  # Highlight top SNPs
  if (!is.null(annotatePval)) {
    # extract top SNPs at given p-val
    if (logp) {
      topHits = subset(d, P <= annotatePval)
    } else
      topHits = subset(d, P >= annotatePval)
    par(xpd = TRUE)
    # annotate these SNPs
    if (annotateTop == FALSE) {
      if (logp) {
        with(subset(d, P <= annotatePval), 
             textxy(pos, -log10(P), offset = 0.625, labs = topHits$SNP, cex = 0.45), ...)
      } else
        with(subset(d, P >= annotatePval), 
             textxy(pos, P, offset = 0.625, labs = topHits$SNP, cex = 0.45), ...)
    }
    else {
      # could try alternative, annotate top SNP of each sig chr
      topHits <- topHits[order(topHits$P),]
      topSNPs <- NULL
      
      for (i in unique(topHits$CHR)) {
        
        chrSNPs <- topHits[topHits$CHR == i,]
        topSNPs <- rbind(topSNPs, chrSNPs[1,])
        
      }
      if (logp ){
        textxy(topSNPs$pos, -log10(topSNPs$P), offset = 0.625, labs = topSNPs$SNP, cex = 0.5, ...)
      } else
        textxy(topSNPs$pos, topSNPs$P, offset = 0.625, labs = topSNPs$SNP, cex = 0.5, ...)
    }
  }  
  par(xpd = FALSE)
}

#######################################
# plot the nc-chisq jackstraw p-values
#######################################
load("./HGDP/outputs/HGDP_all.Rdata")
HGDP <- out
k= 18
HGDP_nc = pvals_nc_chisq(HGDP, df = k-1)
HGDP_nc$p.value[HGDP_nc$p.value < .Machine$double.xmin] = .Machine$double.xmin
print("# HGDP genome-wide significant SNPs and proportion of significant SNP #")
print(sum(HGDP_nc$p.value < 5 * 10^(-8), na.rm=TRUE))
print(sum(HGDP_nc$p.value < 5 * 10^(-8), na.rm=TRUE) / sum(!is.na(HGDP_nc$p.value)))

load("./HO/outputs/HO_all.Rdata")
HO <- out
k= 36
HO_nc = pvals_nc_chisq(HO, df = k-1)
HO_nc$p.value[HO_nc$p.value < .Machine$double.xmin] = .Machine$double.xmin
print("# HO genome-wide significant SNPs and proportion of significant SNP #")
print(sum(HO_nc$p.value < 5 * 10^(-8), na.rm=TRUE))
print(sum(HO_nc$p.value < 5 * 10^(-8), na.rm=TRUE) / sum(!is.na(HO_nc$p.value)))

load("./TGP/outputs/TGP_all.Rdata")
TGP <- out
k=42
TGP_nc = pvals_nc_chisq(TGP, df = k-1)
TGP_nc$p.value[TGP_nc$p.value < .Machine$double.xmin] = .Machine$double.xmin
print("# HO genome-wide significant SNPs and proportion of significant SNP #")
print(sum(TGP_nc$p.value < 5 * 10^(-8), na.rm=TRUE))
print(sum(TGP_nc$p.value < 5 * 10^(-8), na.rm=TRUE) / sum(!is.na(TGP_nc$p.value)))

plist <- list(HGDP=HGDP$p.value, HO=HO$p.value, TGP=TGP$p.value)
statlist <- list(HGDP=HGDP$obs.stat, HO=HO$obs.stat, TGP=TGP$obs.stat)

# pdf(file.path(paste0("nc_pval_3data_hist.pdf")), width=4.7*3, height=5)
# par(mfrow=c(1,3))
# for (i in 1:3){
#   hist(plist[[i]], 100, main=paste0(names(plist)[i]), col="grey", xlim=c(0,1))
# }
# dev.off()

pggdf <- tibble(data=c(rep('HGDP  \u03C0\u0302\u2080=7.63e-4',length(HGDP_nc$p.value)), rep('HO  \u03C0\u0302\u2080=6.71e-6',length(HO_nc$p.value)), rep('TGP  \u03C0\u0302\u2080=1.46e-2',length(TGP_nc$p.value))),
                p=c(HGDP_nc$p.value, HO_nc$p.value, TGP_nc$p.value))
pggdf <- pggdf[!is.na(pggdf$p),]

g = ggplot(pggdf) + geom_histogram(aes(x = p, y = (..count..)/sum(..count..)),
                                   breaks = seq(0, 1, 0.05), color = "black", fill = "grey") +
  scale_y_continuous(expand = expansion(c(0, 0.05))) + facet_wrap(vars(data)) + 
  theme_bw(base_size = 12) + xlab("LFA-Jackstraw P-values") + ylab("Proportion")

g = ggplot(pggdf) + geom_histogram(aes(x = p),
                                   breaks = seq(0, 1, 0.01), color = "black", fill = "grey") +
  scale_y_continuous(expand = expansion(c(0, 0.05))) + facet_wrap(vars(data),scales='free_y') + 
  theme_bw(base_size = 12) + xlab("LFA-Jackstraw P-values") + ylab("Count")

ggsave(filename="pval_nc_3data.png", width=10, height=5, plot=g)

# Manhattan plots with nc chisq p-values for population structure
# read HGDP data
filepath <- paste0("./HGDP/data/data")
datbim <- genio::read_bim(filepath)

if (dim(datbim)[1] != length(HGDP_nc$p.value) ) { print("length mismatch") }

pbim = tibble(datbim, pvalue=HGDP_nc$p.value)
pbim$chr <- as.numeric(pbim$chr)
pbim=pbim[!is.na(pbim$pvalue),]

pdf(file="./HGDP/figures/HGDP_pvalue_manhattan.pdf", width = 12, height = 7)
manhattan(pbim, chr="chr", bp="pos", snp="id", p="pvalue", main="LFA-Jackstraw P-values in HGDP")
dev.off()

jpeg(file="./HGDP/figures/HGDP_pvalue_manhattan.jpg", width = 1440, height = 1440/2, quality = 100)
manhattan(pbim, chr="chr", bp="pos", snp="id", p="pvalue",cex=.3)
dev.off()

# read HO data
filepath <- paste0("./HO/data/data")
datbim <- genio::read_bim(filepath)

if (dim(datbim)[1] != length(HO_nc$p.value) ) { print("length mismatch") }

pbim = tibble(datbim, pvalue=HO_nc$p.value)
pbim$chr <- as.numeric(pbim$chr)
pbim=pbim[!is.na(pbim$pvalue),]

pdf(file="./HO/figures/HO_pvalue_manhattan.pdf", width = 12, height = 7)
manhattan(pbim, chr="chr", bp="pos", snp="id", p="pvalue", main="LFA-Jackstraw P-values in HO")
dev.off()

jpeg(file="./HO/figures/HO_pvalue_manhattan.jpg", width = 1440, height = 1440/2, quality = 100)
manhattan(pbim, chr="chr", bp="pos", snp="id", p="pvalue")
dev.off()

# read TGP data
filepath <- paste0("./TGP/data/data")
datbim <- genio::read_bim(filepath)

if (dim(datbim)[1] != length(TGP_nc$p.value) ) { print("length mismatch") }

pbim = tibble(datbim, pvalue=TGP_nc$p.value)
pbim$chr <- as.numeric(pbim$chr)
pbim=pbim[!is.na(pbim$pvalue),]

pdf(file="./TGP/figures/TGP_pvalue_manhattan.pdf", width = 12, height = 7)
manhattan(pbim, chr="chr", bp="pos", snp="id", p="pvalue", main="LFA-Jackstraw P-values in TGP")
dev.off()

jpeg(file="./TGP/figures/TGP_pvalue_manhattan.jpg", width = 1440, height = 1440/2, quality = 100)
manhattan(pbim, chr="chr", bp="pos", snp="id", p="pvalue")
dev.off()


#######################################
# plot the original jackstraw p-values
#######################################

## Save pi0 as a CSV file
pi0_3data <- data.frame(
  pi0 = c(
    pi0est_lambda(HGDP$p.value),
    pi0est_lambda(HO$p.value),
    pi0est_lambda(TGP$p.value)
  ),
  row.names = c("HGDP", "HO", "TGP")
)
write.csv(pi0_3data, "pi0_3data.csv", row.names = FALSE)

pggdf <- tibble(data=c(rep('HGDP  \u03C0\u0302\u2080=7.63e-4',length(HGDP$p.value)), rep('HO  \u03C0\u0302\u2080=6.71e-6',length(HO$p.value)), rep('TGP  \u03C0\u0302\u2080=1.46e-2',length(TGP$p.value))),
                p=c(HGDP$p.value, HO$p.value, TGP$p.value))
pggdf <- pggdf[!is.na(pggdf$p),]

g = ggplot(pggdf) + geom_histogram(aes(x = p),
                                   breaks = seq(0, 1, 0.01), color = "black", fill = "grey") +
  scale_y_continuous(expand = expansion(c(0, 0.05))) + facet_wrap(vars(data),scales='free_y') + 
  theme_bw(base_size = 12) + xlab("LFA-Jackstraw p-values") + ylab("Count")

ggsave(filename="pval_3data.png", width=10, height=5, plot=g)


pggdf <- tibble(data=c(rep('HGDP',length(HGDP$p.value)), rep('HO',length(HO$p.value)), rep('TGP',length(TGP$p.value))),
                p=c(HGDP$p.value, HO$p.value, TGP$p.value))
pggdf <- pggdf[!is.na(pggdf$p),]

# g = ggplot(pggdf) + geom_histogram(aes(x = p, y = (..count..)/sum(..count..)),
#                                    breaks = seq(0, 1, 0.05), color = "black", fill = "grey") +
#   scale_y_continuous(expand = expansion(c(0, 0.05))) + facet_wrap(vars(data)) + 
#   theme_classic(base_size = 12) + xlab("P-values for Population Structure") + ylab("Proportion")

g = ggplot(pggdf) + geom_histogram(aes(x = p),
                               breaks = seq(0, 1, 0.025), color = "black", fill = "grey") +
  scale_y_continuous(expand = expansion(c(0, 0.05))) + facet_wrap(vars(data),scales='free_y') + 
  theme_classic(base_size = 12) + xlab("LFA-Jackstraw P-values") + ylab("Count")

ggsave(filename="pval_3data.png", width=8, height=4, plot=g)

### ONE-SIDED (GREATER) ONLY
allks = rbind(as.data.frame(qqplot(seq(1:length(HGDP$p.value))/length(HGDP$p.value), HGDP$p.value, plot.it=FALSE)),
              as.data.frame(qqplot(seq(1:length(HO$p.value))/length(HO$p.value), HO$p.value, plot.it=FALSE)),
              as.data.frame(qqplot(seq(1:length(TGP$p.value))/length(TGP$p.value), TGP$p.value, plot.it=FALSE))
              )
method = c(rep("HGDP", length(HGDP$p.value[!is.na(HGDP$p.value)])), rep("HO", length(HO$p.value)), rep("TGP", length(TGP$p.value)))
mydat = c(as.data.frame(allks$x), as.data.frame(allks$y), as.data.frame(method))
mydat = as.data.frame(mydat)

grap = ggplot(mydat, aes(sample=allks.y)) + stat_qq(distribution = qunif) + 
  facet_grid(. ~ method) + theme_complete_bw() + theme(panel.margin = unit(1.2, "lines")) +
  ylab("P-values") + xlab("Theoretical Uniform(0,1)") + geom_abline(slope = 1, intercept = 0, color="red", linetype=2)

# # for coloring
# colkey = c("HGDP"="black", "HO"="darkgoldenrod3", "TGP"="purple")
# mydat = c(as.data.frame(allks$x), as.data.frame(allks$y), as.data.frame(method))
# mydat = as.data.frame(mydat)
# 
# grap = ggplot(mydat, aes(sample=allks.y,colour=method)) + stat_qq(distribution = qunif) + scale_colour_manual(name="Methods", values=colkey) +
#   facet_grid(. ~ method) + theme_complete_bw() + theme(panel.margin = unit(1.2, "lines"), legend.background = element_rect(fill = "#ffffffaa", colour = NA)) +  ylab("P-values") + xlab("Theoretical Uniform(0,1)") + geom_abline(slope = 1, intercept = 0, color="red", linetype=2)
