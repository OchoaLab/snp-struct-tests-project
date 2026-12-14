library(optparse) # for terminal options
library(readr)
library(tibble)
library(qvalue)

# the qvalue package has several options for estimating pi0, namely smooth vs bootstrap, though there's an older classical bootstrap too.
# let's test which is best

# constants
# in this test we want to use a method that we know performs very well broadly, it doesn't make sense to test bad methods
method <- 'jackstraw-lfa-permute-alleles-10'
# 'fixed-labels-10-m0.1' # this is a potential alternate that did nearly as well while being internally fairly different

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
# setwd( 'admix-n1000-m500000-k3-f0.01-s0.5-g1/pi0-0.1/rep-1' ) # HACK


### CALCULATIONS ###

file_in  <- paste0( 'pvals-', method, '.txt.gz' )
file_out <- paste0( 'pi0est-', method, '.txt.gz' )
# do not overwrite existing files
if ( file.exists( file_out ) )
    stop()
# silently skip missing input files too
if ( !file.exists( file_in ) )
    stop()

# load data
pvals <- as.numeric( read_lines( file_in ) )

# calculate pi0 using the most obvious general technique
# unfortunate hack avoids a fatal error observed at small sample sizes for hwe-plink-midp (not included in main paper; maybe similar range errors occur for other methods so meh)
# this is the default series
lambda <- seq(0.05, 0.95, 0.05)
# exclude values larger than the largest p-value (otherwise error quoted below is observed)
## Error in smooth.spline(lambda, pi0, df = smooth.df) :  missing or infinite values in inputs are not allowed
## Calls: pi0est -> smooth.spline
lambda <- lambda[ lambda < max( pvals, na.rm = TRUE ) ]

# try default smoother method
obj_smooth <- pi0est( pvals, lambda = lambda )
pi0_smooth <- obj_smooth$pi0

# try bootstrap version now
obj_boot <- pi0est( pvals, lambda = lambda, pi0.method = 'bootstrap' )
pi0_boot <- obj_boot$pi0

# write data into a tibble, for merging later!
data <- tibble(
    method = method,
    rep = rep,
    pi0_smooth = pi0_smooth,
    pi0_boot = pi0_boot
)
# save data!
write_tsv( data, file_out )

