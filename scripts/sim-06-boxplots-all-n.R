library(optparse) # for terminal options
library(tidyverse)
library(ggpubr)
library(ochoalabtools)
source('eval_plot.R')

# constants
# n series
n_inds <- ( 1:10 ) * 100
# rule-of-thumb sRMSD cut
srmsd_cut <- 0.01
# load list of methods to keep, in desired order, and their nice names
methods <- read_tsv( 'methods.txt', show_col_types = FALSE )

# define options
option_list = list(
    make_option(c("-m", "--m_loci"), type = "integer", default = 500000, 
                help = "number of loci", metavar = "int"),
    make_option(c("-p", "--prop_unstruc"), type = "double", default = 0.1, 
                help = "Proportion of SNPs that are unstructured (pi0_true), the rest are structured", metavar = "double"),
    make_option(c("-k", "--k_subpops"), type = "integer", default = 3, 
                help = "admixture intermediate subpopulations", metavar = "int"),
    make_option(c("-f", "--fst"), type = "double", default = 0.01, 
                help = "FST (fixation index)", metavar = "double"),
    make_option(c("-s", "--bias_coeff"), type = "double", default = 0.5, 
                help = "admixture bias coeff", metavar = "double"),
    make_option(c("-g", "--generations"), type = "integer", default = 1, 
                help = "number of generations, for realistic local kinship", metavar = "int")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

# get values
m_loci <- opt$m_loci
pi0_true <- opt$prop_unstruc
k_subpops <- opt$k_subpops
fst <- opt$fst
bias_coeff <- opt$bias_coeff
generations <- opt$generations

### LOAD DATA ###

# move to where the data is
setwd( '../simulations/' )

data <- NULL
for ( n_ind in n_inds ) {
    # each base has n in it, so this is the least awkward way to load stuff (still meh)
    name <- paste0(
        'admix',
        '-n', n_ind,
        '-m', m_loci,
        '-k', k_subpops,
        '-f', fst,
        '-s', bias_coeff,
        '-g', generations,
        '/pi0-', pi0_true
    )
    # load pre-calculated data
    data0 <- read_tsv( paste0( name, '/eval.txt.gz' ), show_col_types = FALSE )
    # add n value, missing from tables
    data0$n <- n_ind
    # append
    data <- bind_rows( data, data0 )
}

# keep main methods only
data <- data %>% filter( method %in% methods$code )

# confirm that the rest are complete
# this is not an absolute necessity, so continue with a warning otherwise
x <- table( data$method )
indexes <- x != 100 # 100 = 10 * 10 (number of reps times number of ns)
if( any( indexes ) )
    warning( 'These methods are incomplete: ', names( x )[ indexes ] )


### PLOT ###

# HWE only first
eval_plot(
    'eval-ns-hwe',
    data %>% filter( grepl( 'hwe', method ) ),
    xvar = "n",
    xlab = 'Number of individuals (n)',
    pi0_true_line = pi0_true
)

# main plot
eval_plot(
    'eval-ns',
    data %>% filter( !grepl( '(pca|hwe-plink|hwe-r-lrt)', method ) ),
    xvar = "n",
    xlab = 'Number of individuals (n)',
    pi0_true_line = pi0_true
)

# plot comparing PCA to LFA versions only
eval_plot(
    'eval-ns-pca',
    data %>% filter( grepl( '(pca|lfa)', method ) ),
    xvar = "n",
    xlab = 'Number of individuals (n)',
    pi0_true_line = pi0_true
)
