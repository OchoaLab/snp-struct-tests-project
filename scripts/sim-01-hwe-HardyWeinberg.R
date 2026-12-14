library(HardyWeinberg)
library(genio)
library(optparse) # for terminal options
library(readr)

# constants
name_data <- 'data'
name_out <- 'hwe-r'

### ARGV ###

# define options
option_list <- list(
    make_option("--bfile", type = "character", default = NA, 
                help = "Base name for input plink files (.BED/BIM/FAM)", metavar = "character"),
    make_option("--lrt", action = "store_true", default = FALSE, 
                help = "Use likelihood ratio test (LRT) instead of default chi squared test"),
    make_option(c("-r", "--rep"), type = "integer", default = 1,
                help = "Replicate number", metavar = "int")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

# get values
name <- opt$bfile
lrt <- opt$lrt
rep <- opt$rep

# stop if name is missing
if ( is.na(name) )
    stop('`--bfile` terminal option is required!')

# update output name if needed
name_out <- paste0( name_out, if ( lrt ) '-lrt' else '-chisq' )

# move to where the data is
setwd( '../simulations/' )
setwd( name )
setwd( paste0( 'rep-', rep ) )

### TEST ###

# load entire dataset to memory
X <- read_plink( name_data )$X

# calculate HWE p-values and other stats
# test from other project (hwe-fst) showed several things
# - only these two are any good in Binomial data, the rest have horrible distributions
# - for Chisq, default continuity correction (cc=0.5) sucks, no correction is better!
if ( lrt ) {
    pvals <- apply( X, 1L, function(x) HWLratio( table( factor( x, levels = 0L:2L ) ), verbose = FALSE )$pval )
} else {
    pvals <- apply( X, 1L, function(x) HWChisq( table( factor( x, levels = 0L:2L ) ), cc = 0, verbose = FALSE )$pval )
}

### SAVE ###

# save all p-values
write_lines( pvals, paste0( 'pvals-', name_out, '.txt.gz' ) )
