library(lfa)
library(gcatest)
library(corpcor) # for fast.svd
library(alstructure)
library(BEDMatrix)
library(genio)
library(optparse) # for terminal options
library(readr)

# constants
name_data <- 'data'
models <- c('lfa', 'pca', 'alstructure')

### ARGV ###

# define options
option_list <- list(
    make_option("--bfile", type = "character", default = NA, 
                help = "Base name for input plink files (.BED/BIM/FAM)", metavar = "character"),
    make_option('--model', type = "character", default = NA,
                help = paste0( "Name of model to run without Jackstraw: ", toString( models ) ), metavar = "character"),
    make_option(c("-d", '--num_lf'), type = "integer", default = 1,
                help = "Number of latent factors", metavar = "int"),
    make_option(c("-r", "--rep"), type = "integer", default = 1,
                help = "Replicate number", metavar = "int")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

# get values
name <- opt$bfile
model <- opt$model
d <- opt$num_lf
rep <- opt$rep

# stop if name is missing
if ( is.na(name) )
    stop('`--bfile` terminal option is required!')
if ( is.na(model) )
    stop('`--model` terminal option is required!')
if ( !( model %in% models ) )
    stop('`--model` value must be one of these: ', toString( models ) )

# update output name to indicate model and number of latent factors
name_out <- paste0( model, '-', d )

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

# calculate latent factors
LF <- switch(
    model,
    lfa = lfa( X, d ),
    pca = fast.svd( X )$v[ , 1 : d, drop = FALSE ],
    alstructure = t( alstructure(X, d_hat = d)$Q_hat )
)

# finish calculating p-values
if ( model == 'pca' ) {
    # PCA uses F-test, this is unexported
    pvals <- jackstraw:::FSTAT( X, LF, parametric = TRUE )$p.value
} else {
    # processing shared by lfa and alstructure
    devdiff <- delta_deviance_lf(
        X = X,
        LF0 = matrix(1, nrow(LF), 1), # construct explicit intercept for null
        LF1 = LF # LF includes intercept, Q effectively includes intercept because rows sum to 1
    )
    # d counts intercept (both models), so degrees of freedom of this test is d-1
    pvals <- pchisq(devdiff, d-1, lower.tail = FALSE)
}

### SAVE ###

# save all p-values
write_lines( pvals, paste0( 'pvals-', name_out, '.txt.gz' ) )
