library(simtrait)
library(optparse) # for terminal options
library(readr)
library(tibble)
library(genio)
library(qvalue)

# computes SRMSDp, AUCPR, pi0, for various methods

# constants
methods <- c(
    'hwe-plink',
    'hwe-plink-midp',
    'hwe-r-chisq',
    'hwe-r-lrt',
    'fixed-labels-10',
    'fixed-labels-10-m0.1',
    'jackstraw-lfa-10',
    'jackstraw-lfa-permute-alleles-10',
    'jackstraw-lfa-permute-alleles-10-ncp',
    'jackstraw-pca-10',
    'jackstraw-alstructure-10',
    'lfa-10',
    'pca-10',
    'alstructure-10'
)

### ARGV ###

# define options
option_list <- list(
    make_option("--bfile", type = "character", default = NA, 
                help = "Base name for input plink files (.BED/BIM/FAM)", metavar = "character"),
    make_option(c("-r", "--rep"), type = "integer", default = 1,
                help = "Replicate number", metavar = "int")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

# get values
name <- opt$bfile
rep <- opt$rep

# stop if name is missing
if ( is.na(name) )
    stop('`--bfile` terminal option is required!')

# move to where the data is
setwd( '../simulations/' )
setwd( name )
setwd( paste0( 'rep-', rep ) )

### CALCULATIONS ###

# to know when we can calculate AUCs
# NULL (default) means all loci are "non-causal" (unstructured)
causal_indexes <- NULL

# find out if this file exists, if it does then there are structured loci too, otherwise all are unstructured
file_m_loci_unstruc <- 'm_loci_unstruc.txt'
if ( file.exists( file_m_loci_unstruc ) ) {
    # load value
    m_loci_unstruc <- as.integer( read_lines( file_m_loci_unstruc ) )
    # also get total number of loci from genotype data
    m_loci <- count_lines( 'data.bim' )
    # define causal indexes correctly now
    causal_indexes <- ( m_loci_unstruc + 1L ) : m_loci
}

for ( method in methods ) {
    file_in  <- paste0( 'pvals-', method, '.txt.gz' )
    file_out <- paste0( 'eval-', method, '.txt.gz' )
    # do not overwrite existing files
    if ( file.exists( file_out ) )
        next
    # silently skip missing input files too
    if ( !file.exists( file_in ) )
        next
    
    # load data
    pvals <- as.numeric( read_lines( file_in ) )
    # calculate desired statistic!
    srmsdp <- pval_srmsd( pvals, causal_indexes )
    
    # calculate pi0 using the most obvious general technique
    # unfortunate hack avoids a fatal error observed at small sample sizes for hwe-plink-midp (not included in main paper; maybe similar range errors occur for other methods so meh)
    # this is the default series
    lambda <- seq(0.05, 0.95, 0.05)
    # exclude values larger than the largest p-value (otherwise error quoted below is observed)
    ## Error in smooth.spline(lambda, pi0, df = smooth.df) :  missing or infinite values in inputs are not allowed
    ## Calls: pi0est -> smooth.spline
    lambda <- lambda[ lambda < max( pvals, na.rm = TRUE ) ]
    pi0 <- pi0est( pvals, lambda = lambda )$pi0
    
    # write data into a tibble, for merging later!
    data <- tibble(
        method = method,
        rep = rep,
        srmsdp = srmsdp,
        pi0 = pi0
    )
    # calculate and add aucpr if it makes sense for this data
    if ( !is.null( causal_indexes ) )
        data$aucpr <- pval_aucpr( pvals, causal_indexes )
    # save data!
    write_tsv( data, file_out )
}
