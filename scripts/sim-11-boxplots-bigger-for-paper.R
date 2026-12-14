library(optparse) # for terminal options
library(tidyverse)
library(ggpubr)
library(ochoalabtools)

# constants
# pi0 series, in exact string format required
pi0s <- c( paste0( '0.', 1:9 ), '1.0')
# FST used for this part
fst_big <- 0.1
# n series
n_inds <- ( 1:10 ) * 100
# fst series
fsts <- ( 1:10 ) / 100

# for quantiles
probs <- (0:4)/4
probs_names <- c('min', 'ql', 'median', 'qu', 'max')
# transparency values for quartiles and extrema
alpha_q <- 0.4
alpha_e <- 0.2

# rule-of-thumb sRMSD cut
srmsd_cut <- 0.01
# load list of methods to keep, in desired order, and their nice names
methods <- read_tsv( 'methods.txt', show_col_types = FALSE )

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

# rename method values
data <- data %>% mutate( method = methods$nice[ match( method, methods$code ) ] )
# make sure order is as desired too
data <- data %>% mutate( method = factor( method, levels = methods$nice ) )
# rename method so it looks nicer
data <- data %>% rename( Method = method )

# now some pivoting for plots to make sense
# we will want these variables in the y axis:
data <- data %>% pivot_longer( c('srmsdp', 'aucpr', 'pi0'), names_to = 'y_type', values_to = 'y' )
# and these in the x axis:
data <- data %>% pivot_longer( c('n', 'fst', 'pi0_true'), names_to = 'x_type', values_to = 'x' )

# because we recorded everything in each series, filter back to x_types that match the series name
# series is no longer needed after this
data <- data %>% filter( x_type == series )

# summarize data to get means and standard errors
# repeat for each metric
# though weirdly involved, really we're grouping by everything except rep
datax <- data %>% group_by( x, x_type, y_type, Method ) %>% reframe( y = quantile(y, probs, na.rm = TRUE), prob = probs_names ) %>% spread( prob, y )

### PLOT ###

# from here on we tweak data for visual purposes only

# for nicer mathy labels
xy_types_expr <- c(
    srmsdp = "SRMSD[p]",
    aucpr = "AUC[PR]",
    pi0 = "'Estimated ' * pi[0]",
    pi0_true = "'True ' * pi[0]",
    n = "'Number of individuals (n)'",
    fst = "F[ST]"
)
# so order is as intended
y_type_order <- c('srmsdp', 'aucpr', 'pi0')
x_type_order <- c('pi0_true', 'fst', 'n')
datax <- datax %>% mutate(
                       y_type = factor( y_type, levels = y_type_order ),
                       x_type = factor( x_type, levels = x_type_order )
                   )

# second, sort of fake "data" for srmsdp band, in order to facet it correctly
data_srmsdp <- tibble(
    y_type = factor( 'srmsdp', levels = y_type_order ),
    yintercept = 0
)
# repeat for flat lines for true pi0, bottom row only and only last two columns!
data_pi0_fixed <- tibble(
    y_type = factor( 'pi0', levels = y_type_order ),
    x_type = factor( c('n', 'fst'), levels = x_type_order ),
    yintercept = pi0_true
)
# repeat for diagonal true pi0 line, for a single facet only
data_pi0_diag <- tibble(
    y_type = factor( 'pi0', levels = y_type_order ),
    x_type = factor( 'pi0_true', levels = x_type_order ),
    slope = 1,
    intercept = 0
)

# big plot!
big_plot <- function( name_out, data ) {
    
    wh <- fig_scale( 4 / 3 )
    
    fig_start( name_out, width = wh[1], height = wh[2] )
    
    print(
        ggplot( data, aes( x = x, y = median, col = Method ) ) +
        # use `data_srmsdp` to restrict appearance to that row of facets
        # background band of calibrated values
        geom_rect( data = data_srmsdp, xmin = -Inf, xmax = Inf, ymin = -srmsd_cut, ymax = srmsd_cut, fill = 'gray85', inherit.aes = FALSE ) +
        ## expand_limits(y = srmsd_cut * c(-1, 1) ) +
        # zero line too
        geom_hline( aes( yintercept = yintercept ), data = data_srmsdp, linetype = 'dashed', color = 'gray' ) +
        # diagonal true pi0 line, one panel only
        geom_abline( aes( slope = slope, intercept = intercept ), data = data_pi0_diag, linetype = 'dashed', color = 'gray' ) +
        # flat true pi0 lines, for two panels only
        geom_hline( aes( yintercept = yintercept ), data = data_pi0_fixed, linetype = 'dashed', color = 'gray' ) +
        # quartile bands
        geom_ribbon( aes( ymin = ql, ymax = qu, fill = Method ), alpha = alpha_q, color = NA ) +
        ## # extrema bands
        ## geom_ribbon( aes( ymin = min, ymax = max, fill = Method ), alpha = alpha_e, color = NA ) +
        # median lines
        geom_line() +
        theme_classic() +
        facet_grid(
            y_type ~ x_type,
            scales = 'free',
            switch = 'both',
            labeller = as_labeller( xy_types_expr, default = label_parsed ),
            axes = 'all'
        ) +
        theme(strip.background = element_blank(),
              strip.placement = "outside") +
        labs( x = NULL, y = NULL )
    )
    
    fig_end()
}

# main plot
big_plot( 'eval-big', datax %>% filter( !grepl( '(PCA|HWE-Exact|HWE-MidP|HWE-LRT)', Method ) ) )
# HWE only
big_plot( 'eval-big-hwe', datax %>% filter( grepl( 'HWE', Method ) ) )
# PCA vs LFA
big_plot( 'eval-big-pca', datax %>% filter( grepl( 'PCA|LFA', Method ) ) )
