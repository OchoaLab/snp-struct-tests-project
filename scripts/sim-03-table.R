library(optparse) # for terminal options
library(readr)
library(dplyr)    # for bind_rows

# collect statistics from all methods and reps into a single table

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
    make_option("--n_rep", type = "integer", default = NA, 
                help = "Total number of replicates", metavar = "int"),
    make_option("--pi0est", action = "store_true", default = FALSE, 
                help = "Gather `pi0est` files instead of default `eval`.")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

# get values
name <- opt$bfile
n_rep <- opt$n_rep
pi0est <- opt$pi0est

# stop if required options are missing
if ( is.na(name) )
    stop('`--bfile` terminal option is required!')
if ( is.na( n_rep ) )
    stop( 'Option `--n_rep` is required!' )

# move to where the data is
setwd( '../simulations/' )
setwd( name )

### CALCULATIONS ###

# tibble to grow
data <- NULL

# this decides which files to process (pi0est is rare choice for a minor test)
file_base <- if ( pi0est ) 'pi0est' else 'eval'

# load pre-calculated AUCs and SRMSDs
for ( rep in 1 : n_rep ) {
    for ( method in methods ) {
        # input includes replicates
        file_in <- paste0( 'rep-', rep, '/', file_base, '-', method, '.txt.gz' )
        # silently skip missing input files
        if ( !file.exists( file_in ) )
            next
        # load data now!
        data_rep <- read_tsv( file_in, show_col_types = FALSE )
        data <- bind_rows( data, data_rep )
    }
}

# save in simulation's base, below reps
write_tsv( data, paste0( file_base, '.txt.gz' ) )
