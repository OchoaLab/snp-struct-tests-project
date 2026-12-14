library(tidyverse)
library(genio)
library(ochoalabtools)
library(ggpubr)

# this creates an illustration figure showing how null p-value uniformity and calibrated power interact to result in pi0 estimates, with some misspecified examples to make the point that effects can cancel out somewhat

# constants
# data to look at
name <- 'admix-n1000-m500000-k3-f0.1-s0.5-g1'
rep <- 1
# value of simulation to pick for example
pi0_true <- 0.5
# rule-of-thumb sRMSD cut
srmsd_cut <- 0.01
# just use the most representative methods
methods_main <- c(
    'hwe-r-chisq',
    'fixed-labels-10-m0.1',
    'jackstraw-lfa-permute-alleles-10',
    'lfa-10'
)
# load list of methods to keep, in desired order, and their nice names
methods <- read_tsv( 'methods.txt', show_col_types = FALSE )

# move to where the data is
setwd( paste0( '../simulations/', name, '/pi0-', pi0_true, '/rep-', rep ) )

### CALCULATIONS ###

# load value
m_loci_unstruc <- as.integer( read_lines( 'm_loci_unstruc.txt' ) )
# also get total number of loci from genotype data
m_loci <- count_lines( 'data.bim' )
# define causal indexes correctly now
causal_indexes <- ( m_loci_unstruc + 1L ) : m_loci

# load p-values
data <- NULL
eval <- NULL
for ( method in methods_main ) {
    # load data
    file_in  <- paste0( 'pvals-', method, '.txt.gz' )
    pvals <- as.numeric( read_lines( file_in ) )

    # put data in a tidy data frame
    data_i <- tibble(
        method = method,
        pval = pvals,
        Case = 'Unstructured'
    )
    data_i$Case[ causal_indexes ] <- 'Structured'
    data <- bind_rows( data, data_i )

    # load previously calculated evaluation results
    eval_i <- read_tsv( paste0( 'eval-', method, '.txt.gz' ), col_types = 'ciddd' )
    eval <- bind_rows( eval, eval_i )
}

############
### PLOT ###
############

# rename method values
data <- data %>% mutate( method = methods$nice[ match( method, methods$code ) ] )
# make sure order is as desired too
data <- data %>% mutate( method = factor( method, levels = methods$nice ) )
# best to rename to Method here
data <- data %>% rename( Method = method )
# same for eval
eval <- eval %>% mutate( method = methods$nice[ match( method, methods$code ) ] )
eval <- eval %>% mutate( method = factor( method, levels = methods$nice ) )
eval <- eval %>% rename( Method = method )

# easy way to make all "classic"
theme_set(theme_classic())
# and ensure (1) titles are always centered, and (2) there are no legends (in all of these cases it's always redundant)
theme_update(plot.title = element_text(hjust = 0.5), legend.position="none" )

wh <- fig_scale( 4/3.6 )
fig_start( 'pval-densities', width = wh[1], height = wh[2] )
p1 <- ggplot( data, aes( x = pval, fill = Method ) ) + # , fill = Case
    geom_histogram( aes(y = after_stat(density)), boundary = 0, position = 'stack' ) +
#    facet_wrap( vars( method ) ) +
    facet_grid( Case ~ Method, scales = "free_y" ) +
    geom_hline( yintercept = 1, linetype = 'dashed', color = 'gray' ) +
    labs( x = 'P-value', y = 'Density', title = 'P-value distributions' ) +
    theme( panel.spacing.x = unit( 0.5, "cm" ) ) # increase x-axis spacing so numbers arent overlapping
p2 <- ggplot( eval, aes( x = Method, y = srmsdp, fill = Method ) ) +
    geom_bar( stat = "identity" ) +
    labs( y = expression( SRMSD[p] ), title = 'Calibration' ) +
    geom_hline( yintercept = srmsd_cut, linetype = 'dashed', color = 'gray' ) +
    theme( axis.text.x = element_text( angle = 90, vjust = 0.5, hjust = 1 ) )
p3 <- ggplot( eval, aes( x = Method, y = aucpr, fill = Method ) ) +
    geom_bar( stat = "identity" ) +
    labs( y = expression( AUC[PR] ), title = 'Calibrated power' ) +
    theme( axis.text.x = element_text( angle = 90, vjust = 0.5, hjust = 1 ) )
p4 <- ggplot( eval, aes( x = Method, y = pi0, fill = Method ) ) +
    geom_bar( stat = "identity" ) +
    labs( y = expression( 'Estimated ' * pi[0] ), title = 'Proportion unstructured' ) +
    geom_hline( yintercept = pi0_true, linetype = 'dashed', color = 'gray' ) +
    theme( axis.text.x = element_text( angle = 90, vjust = 0.5, hjust = 1 ) )
# set up final row together
p234 <- ggarrange( p2, p3, p4, nrow = 1, labels = c('B', 'C', 'D') )
# now final figure
ggarrange( p1, p234, nrow = 2, heights = c(2, 1.6), labels = 'A' )
fig_end()
