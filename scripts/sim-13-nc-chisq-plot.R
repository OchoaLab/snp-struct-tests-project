library(optparse) # for terminal options
library(tidyverse)
library(ggpubr)
library(ochoalabtools)
library(scales) # for label_parse
library(jackstraw) # for pvals_nc_chisq

# constants
# pi0 series, in exact string format required
pi0s <- c( paste0( '0.', 1:9 ), '1.0')
# FST used for this part
fst_big <- 0.1
# n series
n_inds <- ( 1:10 ) * 100
# fst series
fsts <- ( 1:10 ) / 100

# rule-of-thumb sRMSD cut
srmsd_cut <- 0.01

# manually build my own methods table for this particular application
methods <- tibble(
    code = paste0( 'jackstraw-lfa-permute-alleles-10', c('', '-ncp') ),
    short = c( 'raw', 'ncp' )
)

# define options
option_list = list(
    make_option(c("-n", "--n_ind"), type = "integer", default = 1000,
                help = "number of individuals", metavar = "int"),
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
n_ind <- opt$n_ind
m_loci <- opt$m_loci
pi0_true <- opt$prop_unstruc
k_subpops <- opt$k_subpops
fst <- opt$fst
bias_coeff <- opt$bias_coeff
generations <- opt$generations

### LOAD DATA ###

# move to where the data is
setwd( '../simulations/' )

# use globals: m_loci, k_subpops, bias_coeff, generations
loader <- function( data, n_ind, fst, pi0_true, series ) {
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
    # add n, true fst and pi0 values, missing from tables
    data0$n <- n_ind
    data0$fst <- fst
    data0$pi0_true <- as.numeric( pi0_true )
    data0$series <- series
    # append and return
    bind_rows( data, data0 )
}

# repeat loads are ok for facets actually

data <- NULL
# for #5
# n=1000, f=0.1, p=0.1:1.0
for ( pi0_tmp in pi0s ) {
    data <- loader( data, n_ind, fst_big, pi0_tmp, 'pi0_true' )
}
# for #6
# n=100:1000, f=0.01, p=0.1 (no overlap with earlier because f is different in all cases)
for ( n_ind_tmp in n_inds ) {
    data <- loader( data, n_ind_tmp, fst, pi0_true, 'n' )
}
# for #7
# n=1000, f=0.01:0.1, p=0.1 (only overlaps are f=0.01 (with #6) and f=0.1 (with #5))
for ( fst_tmp in fsts ) {
    data <- loader( data, n_ind, fst_tmp, pi0_true, 'fst' )
}

# keep main methods only
data <- data %>% filter( method %in% methods$code )

# confirm that the rest are complete
# this is not an absolute necessity, so continue with a warning otherwise
x <- table( data$method )
indexes <- x != 300 # 300 = 10 * (10 + 10 + 10) (number of reps times number of pi0s, ns, and fsts)
if( any( indexes ) )
    warning( 'These methods are incomplete: ', names( x )[ indexes ] )

### TIDYING ###

# rename method values to SHORT
data <- data %>% mutate( method = methods$short[ match( method, methods$code ) ] )

# what does a simple scatter plot look like?
# I think best version pivots several times...
# first longer, to merge down the three values we want to plot
data2 <- pivot_longer( data, c(aucpr, srmsdp, pi0), names_to = 'metric', values_to = 'value')

# then need to pivot wider, to have each method as a separate column
data3 <- pivot_wider( data2, names_from = method, values_from = value )

### PLOT ###

# for nicer mathy labels
xy_types_expr <- c(
    srmsdp = "SRMSD[p]",
    aucpr = "AUC[PR]",
    pi0 = "'Estimated ' * pi[0]",
    pi0_true = "'True ' * pi[0]",
    n = "'Number of individuals (n)'",
    fst = "F[ST]"
)

# set order of metrics to match usual narrative (doesn't seem to work together with labeller)
#data3 <- data3 %>% mutate( metric = factor( metric, levels = c('srmsdp', 'aucpr', 'pi0') ) )

# replace short series names with their "expression" versions (for colors)
data3 <- data3 %>% mutate( series = xy_types_expr[ series ] )

p1 <- ggplot( data3, aes( x = raw, y = ncp, col = series ) ) +
    geom_abline( slope = 1, intercept = 0, linetype = 'dashed', color = 'gray' ) +
    geom_blank( data = tibble( series = 'F[ST]', metric = 'srmsdp', raw = c(-srmsd_cut, srmsd_cut), ncp = c(-srmsd_cut, srmsd_cut) ) ) +
    geom_point() +
    theme_classic() +
    facet_wrap( vars( metric ), scales = 'free', labeller = as_labeller( xy_types_expr, default = label_parsed ) ) +
    labs(
        x = 'LFA-Jackstraw empirical value',
        y = expression('LFA-Jackstraw non-central ' * chi^2 * ' value'),
        col = 'Parameter varied'
    ) +
    scale_color_discrete( labels = label_parse() ) # so color labels are treated as expressions

# what I'm missing next to these large-scale results are examples from a single replicate

# everything is hardcoded here, for relatively high n and fst values
# adapated from: sim-01-jackstraw.R
# loads `out` only
load( 'admix-n1000-m500000-k3-f0.1-s0.5-g1/pi0-0.1/rep-1/RAW_jackstraw-lfa-permute-alleles-10.RData' )
# construct trivial tibble for ggplot mostly
x <- tibble( x = as.numeric( out$null.stat ) )
# filter as we do inside ncp_est, necessary for a decent plot
x <- x %>% filter( !is.na( x ) & is.finite( x ) & x >= 0 )
# fit NC-ChiSq
d <- 10
ncp <- ncp_est( x$x, d-1 )

p2 <- ggplot(x, aes(x = x)) +
    geom_histogram( aes( y = after_stat( density ) ), binwidth = 1 ) +
    stat_function(
        aes( col = "'Non-central ' * chi^2" ),
        fun = dchisq, 
        args = list(df = d-1, ncp = ncp[1])
    ) +
    stat_function(
        aes( col = "'Central ' * chi^2" ),
        fun = dchisq, 
        args = list(df = d-1, ncp = 0)
    ) +
    theme_classic() +
    labs( x = 'LFA-Jackstraw null test statistic', y = 'Density', col = 'Model' ) +
    scale_color_discrete( labels = label_parse() ) # so color labels are treated as expressions

# final plot!
fig_start( 'nc-chisq', wh = 1.3 * fig_scale( 1.5 ) )
ggarrange( p2, p1, nrow = 2, labels = 'AUTO' )
fig_end()

# report NCP
message( 'NCP: ', ncp[1] )
