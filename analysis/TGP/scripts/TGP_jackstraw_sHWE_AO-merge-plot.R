#setwd("~/popdiff/analysis/TGP")

library(tidyverse)
library(ochoalabtools)

# assume we're in scripts/, need to move down
setwd( '../outputs/' )

# saved merged version
load( "sHWE.Rdata" )

fig_start( 'sHWE', wh = fig_scale( 1 ) )
ggplot( srmsd, aes( x = k, y = srmsd ) ) +
    geom_line() +
    geom_hline( yintercept=c(0, 0.01, -0.01), col = 'gray' ) +
    theme_classic()
fig_end()

# report minimum
srmsd %>% filter( abs( srmsd ) == min( abs( srmsd ) ) )
