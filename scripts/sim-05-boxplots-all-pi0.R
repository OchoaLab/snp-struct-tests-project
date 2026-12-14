library(optparse) # for terminal options
library(tidyverse)
library(ggpubr)
library(ochoalabtools)
source('eval_plot.R')

# constants
# pi0 series, in exact string format required
pi0s <- c( paste0( '0.', 1:9 ), '1.0')
# rule-of-thumb sRMSD cut
srmsd_cut <- 0.01
# load list of methods to keep, in desired order, and their nice names
methods <- read_tsv( 'methods.txt', show_col_types = FALSE )

### ARGV ###

# define options
option_list <- list(
    make_option("--bfile", type = "character", default = NA, 
                help = "Base name for input plink files (.BED/BIM/FAM)", metavar = "character")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

# get values
name <- opt$bfile

# stop if required options are missing
if ( is.na(name) )
    stop('`--bfile` terminal option is required!')

# move to where the data is
setwd( '../simulations/' )
setwd( name )

### LOAD DATA ###

data <- NULL
for ( pi0 in pi0s ) {
    # load pre-calculated data
    data0 <- read_tsv( paste0( 'pi0-', pi0, '/eval.txt.gz' ), show_col_types = FALSE )
    # add true pi0 value, missing from tables
    data0$pi0_true <- as.numeric( pi0 )
    # append
    data <- bind_rows( data, data0 )
}

# keep main methods only
data <- data %>% filter( method %in% methods$code )

# confirm that the rest are complete
# this is not an absolute necessity, so continue with a warning otherwise
x <- table( data$method )
indexes <- x != 100 # 100 = 10 * 10 (number of reps times number of pi0s)
if( any( indexes ) )
    warning( 'These methods are incomplete: ', names( x )[ indexes ] )


### PLOT ###

# HWE only first
eval_plot(
    'eval-hwe',
    data %>% filter( grepl( 'hwe', method ) ),
    xvar = "pi0_true",
    xlab = expression( 'True ' * pi[0] )
)

# main plot
eval_plot(
    'eval',
    data %>% filter( !grepl( '(pca|hwe-plink|hwe-r-lrt)', method ) ),
    xvar = "pi0_true",
    xlab = expression( 'True ' * pi[0] )
)

# plot comparing PCA to LFA versions only
eval_plot(
    'eval-pca',
    data %>% filter( grepl( '(pca|lfa)', method ) ),
    xvar = "pi0_true",
    xlab = expression( 'True ' * pi[0] )
)
