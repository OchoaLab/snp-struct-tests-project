############################################################
# Apply sHWE to find LF dim in TGP full data
############################################################
#setwd("~/popdiff/analysis/TGP")
library(BEDMatrix)
library(lfa)
library(simtrait)

# assume we're in scripts/, need to move down
setwd( '..' )
if ( !dir.exists( 'outputs' ) )
    dir.create( "outputs" )

# get K from arguments
args <- commandArgs( trailingOnly = TRUE )
k <- as.numeric( args[1] )
# k %in% 2:12 # at least

# read the TGP data
datBM <- BEDMatrix( "data/data", simple_names = TRUE )

set.seed(1)

file_lfa <- paste0("outputs/LF-k", k, ".Rdata")
if ( file.exists( file_lfa ) ) {
    load( file_lfa )
} else {
    lf_k <- lfa(datBM, k)
    print(paste("= LFA done ="))
    # save for lengthy runs
    save(lf_k, file=file_lfa )
}

pval_sHWE_k <- sHWE(datBM, lf_k, 2)
print(paste("= sHWE done ="))

srmsd_k <- pval_srmsd( pval_sHWE_k, causal_indexes = NULL )

save(pval_sHWE_k, srmsd_k, file=paste0("outputs/sHWE-k", k, ".Rdata") )
