library(jackstraw)
library(lfa)
library(alstructure)
library(BEDMatrix)
library(genio)
library(optparse) # for terminal options
library(readr)

# constants
name_data <- 'data'
name_out <- 'jackstraw-'
models <- c('lfa', 'pca', 'alstructure')

### ARGV ###

# define options
option_list <- list(
    make_option("--bfile", type = "character", default = NA, 
                help = "Base name for input plink files (.BED/BIM/FAM)", metavar = "character"),
    make_option('--model', type = "character", default = NA,
                help = paste0( "Name of model to apply Jackstraw to: ", toString( models ) ), metavar = "character"),
    make_option(c("-d", '--num_lf'), type = "integer", default = 1,
                help = "Number of latent factors", metavar = "int"),
    make_option(c("-r", "--rep"), type = "integer", default = 1,
                help = "Replicate number", metavar = "int"),
    make_option("--permute_alleles", action = "store_true", default = FALSE, 
                help = "Use allele permutation instead of genotype permutation, applies to `lfa` only.")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

# get values
name <- opt$bfile
model <- opt$model
d <- opt$num_lf
rep <- opt$rep
permute_alleles <- opt$permute_alleles

# stop if name is missing
if ( is.na(name) )
    stop('`--bfile` terminal option is required!')
if ( is.na(model) )
    stop('`--model` terminal option is required!')
if ( !( model %in% models ) )
    stop('`--model` value must be one of these: ', toString( models ) )

# update output name to indicate model, whether permute_alleles was used, and number of latent factors
name_out <- paste0( name_out, model, if ( permute_alleles ) '-permute-alleles' else '', '-', d )

# move to where the data is
setwd( '../simulations/' )
setwd( name )
setwd( paste0( 'rep-', rep ) )

### TEST ###

# load entire dataset to memory for PCA and alstructure (no other way)
# but LFA supports BEDMatrix (memory efficient), in fact it's the only way to run it on benchmark data on home computer
X <- switch(
    model,
    lfa = BEDMatrix( name_data ),
    pca = read_plink( name_data )$X,
    alstructure = read_plink( name_data )$X
)

# calculate p-values
out <- switch(
    model,
    lfa = jackstraw_lfa( X, d, FUN = function(x) lfa( x, d ), permute_alleles = permute_alleles ),
    pca = jackstraw_pca( X, d ),
    alstructure = jackstraw_alstructure( X, d, FUN = function(x) t( alstructure(x, d_hat = d)$Q_hat ) )
)
pvals <- out$p.value

### SAVE ###

# save all p-values
write_lines( pvals, paste0( 'pvals-', name_out, '.txt.gz' ) )

if ( model %in% c('lfa', 'alstructure') ) {
    # for these two models only we can calculate higher precision p-values assuming a non-central chi squared null distribution, which in practice holds very well here!
    # (for PCA this fails because stats have wrong F distribution)
    
    # save this whole thing while experiments are ongoing
    save( out, file = paste0( 'RAW_', name_out, '.RData' ) )

    # calculate high-precision p-values 
    out2 <- pvals_nc_chisq( out, d-1 )

    # save these too
    write_lines( out2$p.value, paste0( 'pvals-', name_out, '-ncp.txt.gz' ) )

    ## # visualize fit to null data using qq plot
    ## library(tidyverse)
    ## data <- tibble( x = as.vector( out$null.stat ) )
    ## # too big to plot, subsample!
    ## data <- data[ sample.int( nrow( data ), 1e4 ), ]
    ## dparams <- list( df = d-1, ncp = out2$ncp[1] )
    ## ggplot( data, aes( sample = x ) ) +
    ##     stat_qq( distribution = qchisq, dparams = dparams ) +
    ##     stat_qq_line( distribution = qchisq, dparams = dparams ) +
    ##     theme_classic() +
    ##     labs( x = 'Expected quantile', y = 'Observed quantile' )

    ## # in linear scale, p-values look great!
    ## plot( pvals, out2$p.value, pch = '.' )
    ## plot( pvals, out2$p.value, pch = '.', log = 'xy' )
}
