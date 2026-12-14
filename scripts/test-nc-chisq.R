# simulate some data to figure out method and validate

library(tidyverse)
library(ochoalabtools)
library(ggpubr)
library(simtrait)
library(jackstraw)

# degrees of freedom of test, a known parameter!
df <- 1
# sample size
ms <- c( 1e4, 1e5, 1e6 )
# key thing we want to estimate here!
ncp_min <- 1
ncp_max <- 5
ncps <- ncp_min + ( 0 : 100 ) / 100 * ( ncp_max - ncp_min )

data <- NULL

# try a range of data, to have a preliminary assessment
for ( m in ms ) {
    for ( ncp in ncps ) {
        # simulated data
        x <- rchisq( m, df, ncp )

        # use package function to perform calculations
        # here all data is null and we want to look at p-values of null data to think about goodness of fit
        out <- pvals_nc_chisq( df = df, null.stat = x, obs.stat = x )
        ests <- out$ncp
        
        # quantify SRMSDp
        srmsdp <- pval_srmsd( out$p.value, NULL )
        
        # arrange into a data frame
        data <- bind_rows( data, tibble( m = m, ncp = ncp, est_mle = ests[1] , est_mom = ests[2], srmsdp = srmsdp ) )
    }
}

# save data elsewhere
setwd( '../simulations/' )
dir_out <- 'nc-chisq'
if (!dir.exists( dir_out ) )
    dir.create( dir_out )
setwd( dir_out )

# save this table for later
write_tsv( data, 'test-nc-chisq.txt.gz' )

# plot data too

# this is discrete, plots better this way!
data$m <- as.factor( data$m )

fig_start( 'test-nc-chisq', width = 9 )
p1 <- ggplot( data, aes( x = ncp, y = est_mle, col = m ) ) +
    geom_abline( slope = 1, intercept = 0, linetype = 'dashed', color = 'gray' ) +
    geom_line() +
    theme_classic()
p2 <- ggplot( data, aes( x = ncp, y = est_mle - ncp, col = m ) ) +
    geom_hline( yintercept = 0, linetype = 'dashed', color = 'gray' ) +
    geom_line() +
    theme_classic()
p3 <- ggplot( data, aes( x = ncp, y = srmsdp, col = m ) ) +
    geom_hline( yintercept = 0, linetype = 'dashed', color = 'gray' ) +
    geom_line() +
    theme_classic()
ggarrange( p1, p2, p3, nrow = 1, ncol = 3, labels = 'AUTO', common.legend = TRUE, legend = 'right' )
fig_end()
