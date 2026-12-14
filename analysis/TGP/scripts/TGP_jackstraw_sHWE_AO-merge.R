#setwd("~/popdiff/analysis/TGP")

library(genio)

kseq <- seq( 2, 50, by = 1 )
srmsd <- data.frame( k = kseq, srmsd = NA )

# assume we're in scripts/, need to move down
setwd( '../outputs/' )

# read BIM for some missing info
bim <- read_bim( '../data/data' )

# initialize now that we know how many SNPs we have, and their IDs
pval_sHWE <- matrix(
    data = NA,
    nrow = nrow( bim ),
    ncol = length(kseq),
    dimnames = list( bim$id, kseq )
)

# load results separated by k, merge into single structures
for( j in 1 : length( kseq ) ) {
    load( paste0( "sHWE-k", kseq[ j ], ".Rdata" ) )
    # loads: pval_sHWE_k, srmsd_k
    pval_sHWE[ , j ] <- pval_sHWE_k
    srmsd[ j, "srmsd" ] <- srmsd_k 
}

# saved merged version
save( pval_sHWE, srmsd, file = "sHWE.Rdata" )
