library(genio)
library(optparse) # for terminal options
library(readr)

# constants
name_data <- 'data'
model <- 'fixed-labels'

### ARGV ###

# define options
option_list <- list(
    make_option("--bfile", type = "character", default = NA, 
                help = "Base name for input plink files (.BED/BIM/FAM)", metavar = "character"),
    make_option(c("-d", '--num_labs'), type = "integer", default = 1,
                help = "Number of labels", metavar = "int"),
    make_option(c("-r", "--rep"), type = "integer", default = 1,
                help = "Replicate number", metavar = "int"),
    make_option(c("-m", "--migration"), type = "double", default = 0, 
                help = "Migration rate (proportion of individuals from each population randomly placed in other populations)", metavar = "double")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

# get values
name <- opt$bfile
d <- opt$num_labs
rep <- opt$rep
migration <- opt$migration

# stop if name is missing
if ( is.na(name) )
    stop('`--bfile` terminal option is required!')
# make sure migration values are probabilities
if ( migration < 0 )
    stop( '`--migration` value must be positive!' )
if ( migration > 1 )
    stop( '`--migration` value must be less than 1!' )

# update output name to indicate model and number of labels
name_out <- paste0( model, '-', d )
# add migration rate to name if non-default
if ( migration > 0 )
    name_out <- paste0( name_out, '-m', migration )

# move to where the data is
setwd( '../simulations/' )
setwd( name )
setwd( paste0( 'rep-', rep ) )

### TEST ###

# load genotypes
X <- read_plink( name_data )$X

# get n from genotype data
n <- ncol( X )

# calculate labels
labs <- ceiling( (1:n)*d/n )
if ( migration > 0 ) {
    # add noise by migrating people to different populations randomly
    # make a copy of original, which we edit in loop
    labs_new <- labs
    # edit every subpopulation separately
    for ( k in 1 : d ) {
        # identify individuals originally assigned to population k
        indexes <- which( labs == k )
        # select a random subset of them to edit
        # these subsets have a fixed size (the size isn't random); individuals are unique
        n_k <- length( indexes ) * migration
        indexes <- sample( indexes, n_k )
        # randomly assign new populations (never the original one) to these individuals
        labs_new[ indexes ] <- sample( setdiff( 1:d, k ), n_k, replace = TRUE )
    }
    # replace original labels with new ones now that editing is complete
    labs <- labs_new
}
# turn to character, otherwise it's treated as continuous covariate!!!
# below function wants labs as a matrix, hack it by using a single column
labs <- cbind( as.character( labs ) )

# use F-test, same as PCA, this is unexported
pvals <- jackstraw:::FSTAT( X, labs, parametric = TRUE )$p.value

### SAVE ###

# save all p-values
write_lines( pvals, paste0( 'pvals-', name_out, '.txt.gz' ) )
