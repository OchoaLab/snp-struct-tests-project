# enhances subpopulation fst table by adding sample sizes and pi0 estimates

library(readr)
library(qvalue)
library(genio)
library(ochoalabtools)

# constants
# for bootstrap CI estimates
n_boot <- 1000
alpha <- 0.95
# set to TRUE to redo p-value histograms (default skip them)
make_hists <- FALSE

# go where the data is
setwd( '../analysis' )

# load FST data
data <- read_tsv( 'fst.txt', show_col_types = FALSE )

# create output columns
data$pi0 <- NA
data$pi0_CIL <- NA
data$pi0_CIU <- NA

pi0est_robust <- function( pvals ) {
    # another hack: with extremely significant cases, default spline method fails utterly badly
    # default works most of the time
    lambda <- seq( 0.05, 0.95, 0.05 )
    # set a smart non-default when maximum is not big enough
    max_p <- max( pvals, na.rm = TRUE )
    if ( max_p < 0.2 ) {
        # in this rare special case, the sequence results in less than 4 lambda values, which causes an error
        # this sets up an alternate sequence that guarantees 4 values
        lambda <- ( 1 : 4 ) / 5 * max_p
    } else if ( max_p < 0.95 ) {
        lambda <- seq( 0.05, max_p, 0.05 )
    }
    # calculate pi0 and return
    pi0est( pvals, lambda = lambda )$pi0
}

# now navigate each dataset, where precalculated pi0 values exist
# pattern matches FST table's data, so just navigate its rows
for ( i in 1L : nrow( data ) ) {
    # awkward path...
    if ( data$dataset[i] == data$subpop[i] ) {
        file_in <- paste0( data$dataset[i], '/outputs/', data$dataset[i], '_all.Rdata' )
    } else {
        file_in <- paste0( data$dataset[i], '/outputs/subpopulation_autok/', data$dataset[i], '_', data$subpop[i], '.Rdata' )
    }
    load( file_in )
    # loads: datsub_maf, outsub
    # except full datasets load: dat_maf, out
    # rename below for consistency
    if ( data$dataset[i] == data$subpop[i] )
        outsub <- out

    # calculate pi0 estimates using a robust algorithm
    data$pi0[i] <- pi0est_robust( outsub$p.value )

    # new step, repeat with bootstrap samples!
    pi0_bootstrap <- vector( 'numeric', n_boot )
    for ( j in 1 : n_boot ) {
        pi0_bootstrap[j] <- pi0est_robust( sample( outsub$p.value, replace = TRUE ) )
    }
    # get percentile CIs
    x <- quantile( pi0_bootstrap, probs = c( alpha / 2, 1 - alpha / 2 ) )
    data$pi0_CIL[i] <- x[1]
    data$pi0_CIU[i] <- x[2]

    if ( make_hists ) {
        # for additional checks, should make a p-value histogram!
        if ( data$dataset[i] == data$subpop[i] ) {
            file_out <- paste0( data$dataset[i], '/figures/p-hist' )
        } else {
            dir_out <- paste0( data$dataset[i], '/figures/subpopulation_autok/p-hist/' )
            if ( !dir.exists( dir_out ) )
                dir.create( dir_out )
            file_out <- paste0( dir_out, data$subpop[i] )
        }
        fig_start( file_out )
        hist( outsub$p.value, freq = FALSE, main = '', xlab = 'p-value' )
        abline( h = data$pi0[i], col = 'red', lty = 2 )
        fig_end()
    }
}

# write new table
write_tsv( data, 'fst-pi0.txt' )
