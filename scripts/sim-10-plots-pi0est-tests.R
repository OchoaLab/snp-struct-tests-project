library(optparse) # for terminal options
library(tidyverse)
library(ochoalabtools)

# constants
# pi0 series, in exact string format required
pi0s <- c( paste0( '0.', 1:9 ), '1.0')

# for quantiles
probs <- (0:4)/4
probs_names <- c('min', 'ql', 'median', 'qu', 'max')
# transparency values for quartiles and extrema
alpha_q <- 0.4
alpha_e <- 0.2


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
    data0 <- read_tsv( paste0( 'pi0-', pi0, '/pi0est.txt.gz' ), show_col_types = FALSE )
    # add true pi0 value, missing from tables
    data0$pi0_true <- as.numeric( pi0 )
    # append
    data <- bind_rows( data, data0 )
}

### PLOT ###

# since we want to include both pi0 estimates as different methods, need to pivot_longer
data <- data %>% pivot_longer( cols = c('pi0_smooth', 'pi0_boot'), names_to = 'estimator', names_prefix = 'pi0_', values_to = 'pi0' )

# summarize data to get means and standard errors
data1 <- data %>% group_by( pi0_true, estimator ) %>% reframe( y = quantile( pi0, probs, na.rm = TRUE), prob = probs_names ) %>% spread( prob, y )

# desired plot!
fig_start( 'pi0est', width = 6, height = 4 )
ggplot( data1, aes( x = pi0_true, y = median, col = estimator ) ) +
    # quartile bands
    geom_ribbon( aes( ymin = ql, ymax = qu, fill = estimator ), alpha = alpha_q, color = NA ) +
    ## # extrema bands
    ## geom_ribbon( aes( ymin = min, ymax = max, fill = estimator ), alpha = alpha_e, color = NA ) +
    # median lines
    geom_line() +
    theme_classic() +
    geom_abline( slope = 1, intercept = 0, linetype = 'dashed', color = 'gray' )
fig_end()

