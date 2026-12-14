library(optparse) # for terminal options
library(tidyverse)
library(ochoalabtools)
library(popkin)
library(ggpubr)

# constants
# n series
n_inds <- ( 1:10 ) * 100
# fst series
fsts <- ( 1:10 ) / 100
# rule-of-thumb sRMSD cut
srmsd_cut <- 0.01
# plot one method only, the best one as far as we know
method_keep <- 'jackstraw-lfa-permute-alleles-10'


# define options
option_list = list(
    make_option(c("-m", "--m_loci"), type = "integer", default = 500000, 
                help = "number of loci", metavar = "int"),
    make_option(c("-p", "--prop_unstruc"), type = "double", default = 0.1, 
                help = "Proportion of SNPs that are unstructured (pi0_true), the rest are structured", metavar = "double"),
    make_option(c("-k", "--k_subpops"), type = "integer", default = 3, 
                help = "admixture intermediate subpopulations", metavar = "int"),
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
bias_coeff <- opt$bias_coeff
generations <- opt$generations

### LOAD DATA ###

# move to where the data is
setwd( '../simulations/' )

data <- NULL
for ( n_ind in n_inds ) {
    for ( fst in fsts ) {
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
        # add n and fst values, missing from tables
        data0$n <- n_ind
        data0$fst <- fst
        # append
        data <- bind_rows( data, data0 )
    }
}

# keep only desired method
data <- data[ data$method %in% method_keep, ]

# confirm that the desired method is complete
# expect 10 x 10 x 10 (num reps, num fst, num n)
if ( nrow( data ) != 1000 )
    warning( 'Desired method is incomplete!' )


### PLOT ###

# awkwardly transfer data to matrix
df_to_mat <- function( data, name ) {
    M <- matrix( NA, length( n_inds ), length( fsts ) )
    rownames( M ) <- n_inds
    colnames( M ) <- fsts
    for ( n_ind in n_inds ) {
        for ( fst in fsts ) {
            M[ n_ind == n_inds, fst == fsts ] <- data[[name]][ data$fst == fst & data$n == n_ind ]
        }
    }
    return( M )
}


# summarize data to get means only
data1 <- data %>%
    summarize(
        srmsdp = mean( srmsdp ),
        aucpr = mean( aucpr ),
        pi0 = mean( pi0 ),
        .by = c( n, fst, method )
    )

fig_start( 'eval-ns-fsts', width = 9, height = 2.65, mar_t = 2, mar_l = 3.5 )
plot_popkin(
    list(
        df_to_mat( data1, 'srmsdp' ),
        df_to_mat( data1, 'aucpr' ),
        df_to_mat( data1, 'pi0' )
    ),
    names = TRUE,
    leg_per_panel = TRUE,
    leg_title = c( expression( bold( SRMSD[p] ) ),  expression( bold( AUC[PR] ) ), expression( bold( 'Estimated ' * pi[0] ) ) ),
    leg_width = 0.3,
    ylab = 'Number of individuals (n)',
    xlab = expression(bold(F[ST]))
)
fig_end()

# pre-calculate desired errors to model
data <- data %>% mutate( pi0_err_scaled = ( pi0 - pi0_true ) / ( 1 - pi0_true ) )
# repeat for averaged data (for plots)
data1 <- data1 %>% mutate( pi0_err_scaled = ( pi0 - pi0_true ) / ( 1 - pi0_true ) )

# Fit a bunch of reasonable models to compare!

# try the original model, but fit in linear scale to improve distribution of residuals in this scale
obj_power_law <- nls(
    pi0_err_scaled ~ a / ( n^b * fst^c ),
    data = data,
    start = c( a=1, b=1, c=1 )
)
data1$pi0_err_scaled_pred_power_law <- predict( obj_power_law, data1 )

# try a model with a logistic response
# after considering how log(fst), log(n) interact with logistic function, it should be equivalent to this model
obj_abc <- nls(
    pi0_err_scaled ~ 1 / ( 1 + a * n^b * fst^c ),
    data = data,
    start = c( a=1, b=1, c=1 )
)
data1$pi0_err_scaled_pred_abc <- predict( obj_abc, data1 )

# intermediate versions
obj_ab <- nls(
    pi0_err_scaled ~ 1 / ( 1 + a * n^b * fst ),
    data = data,
    start = c( a=1, b=1 )
)
data1$pi0_err_scaled_pred_ab <- predict( obj_ab, data1 )
obj_ac <- nls(
    pi0_err_scaled ~ 1 / ( 1 + a * n * fst^c ),
    data = data,
    start = c( a=1, c=1 )
)
data1$pi0_err_scaled_pred_ac <- predict( obj_ac, data1 )

# consider a simplified case where exponents are just 1
obj_a <- nls(
    pi0_err_scaled ~ 1 / ( 1 + a * n * fst ),
    data = data,
    start = c( a=1 )
)
data1$pi0_err_scaled_pred_a <- predict( obj_a, data1 )

# a sort of obvious strawman
obj_lm <- nls(
    pi0_err_scaled ~ a - b * n - c * fst,
    data = data,
    start = c( a = 1, b = 1, c = 1 )
)
data1$pi0_err_scaled_pred_lm <- predict( obj_lm, data1 )


# produce summary for this object, assuming a lot of structure
row_nls <- function( obj, name, data = NULL ) {
    coefs <- coef( summary( obj ) )
    dfs <- summary( obj )$df
    vars <- rownames( coefs )
    # append row
    data <- bind_rows(
        data,
        tibble(
            name = name,
            ## n_param = dfs[1],
            ## df = dfs[2],
            # residual standard error, ~ df * sqrt( rss )
            RSE = summary( obj )$sigma,
            AIC = AIC( obj ),
            BIC = BIC( obj ),
            a = coefs['a', 'Estimate'],
            pa = coefs['a', 'Pr(>|t|)'],
            b = if ('b' %in% vars) coefs['b', 'Estimate'],
            pb = if ('b' %in% vars) coefs['b', 'Pr(>|t|)'],
            c = if ('c' %in% vars) coefs['c', 'Estimate'],
            pc = if ('c' %in% vars) coefs['c', 'Pr(>|t|)']
        )
    )
    # return updated data
    data
}

report <- row_nls( obj_abc, 'Sigmoid' )
report <- row_nls( obj_ab, 'Sigmoid $c=1$', report )
report <- row_nls( obj_ac, 'Sigmoid $b=1$', report )
report <- row_nls( obj_a, 'Sigmoid $b=c=1$', report )
report <- row_nls( obj_power_law, 'Power law', report )
report <- row_nls( obj_lm, 'Linear model', report )

# set precision in numeric columns
# only AIC and BIC are allowed higher precision
report$AIC <- format( report$AIC, digits = 5 )
report$BIC <- format( report$BIC, digits = 5 )
for ( name in c('RSE', 'a', 'b', 'c', 'pa', 'pb', 'pc') )
    report[[ name ]] <- format( report[[ name ]], digits = 3 )

# replace exact zero p-values with inequality indicating machine precision
zero_pval <- paste0( '$<$ ', format( .Machine$double.xmin, digits = 3 ) )
report[ report == ' 0.00e+00' ] <- zero_pval
report[ report == ' 0.0e+00' ] <- zero_pval # one column had fewer digits

# save table as nice report for paper, to load automatically
write_tsv( report, 'eval-ns-fsts-pi0-fit.txt' )

# to make a nice plot, need to pivot!
data2 <- data1 %>% pivot_longer(
                       cols = starts_with( 'pi0_err_scaled_pred_' ),
                       names_to = 'pred',
                       names_prefix = 'pi0_err_scaled_pred_',
                       values_to = 'pi0_err_scaled_pred'
                   )

# rename and sort prediction models
models <- tibble(
    code = c(
        'abc',
        'ab',
        'ac',
        'a',
        'power_law',
        'lm'
    ),
    nice = c(
        'Sigmoid',
        'Sigmoid c=1',
        'Sigmoid b=1',
        'Sigmoid b=c=1',
        'Power law',
        'Linear'
    )
)
data2 <- data2 %>% mutate(
                       pred = factor(
                           models$nice[ match( pred, models$code ) ],
                           levels = models$nice
                       )
                   )

# plot!

ylab <- expression( 'logit(' * pi[0] * ' Scaled Error' * ')' )

fig_start( 'eval-ns-fsts-pi0-fit', width = 12/1.3, height = 5.8/1.3 )

# plot series of curves to show that they form lines
p1 <- ggplot( data1, aes( x = fst, y = qlogis( pi0_err_scaled ), col = as.factor( n ) ) ) +
    geom_line() +
    theme_classic() +
    scale_x_log10() + 
    labs( x = expression( F[ST] ), y = ylab, col = 'n' ) +
    # 3-row legend!
    guides( col = guide_legend( nrow = 3, title.position = "top" ) )

p2 <- ggplot( data1, aes( x = n, y = qlogis( pi0_err_scaled ), col = as.factor( fst ) ) ) +
    geom_line() +
    theme_classic() +
    scale_x_log10() +
    labs( x = 'n', y = ylab, col = expression( F[ST] ) ) +
    # 3-row legend!
    guides( col = guide_legend( nrow = 3, title.position = "top" ) )

# compare model fits!
p3 <- ggplot( data2, aes( x = pi0_err_scaled, y = pi0_err_scaled_pred, col = pred ) ) +
    geom_abline( slope = 1, intercept = 0, linetype = 'dashed', color = 'gray' ) +
    geom_line() +
    theme_classic() +
    labs(
        x = expression( 'Mean ' * pi[0] * ' Scaled Error'),
        y = expression( 'Predicted ' * pi[0] * ' Scaled Error'),
        col = "Prediction Model"
    ) +
    # 3-row legend!
    guides( col = guide_legend( nrow = 3, title.position = "top" ) )

ggarrange( p1, p2, p3, nrow = 1, labels = c('A', 'B', 'C'), align = 'h', legend = 'bottom' )
fig_end()    
