# look at relationship between estimated pi0s, sample size and FST, fit some models and visualize

library(tidyverse)
library(ggpubr)
library(ochoalabtools)
#library(minpack.lm)

# go where the data is
setwd( '../analysis' )

# load FST data
data <- read_tsv( 'fst-pi0.txt', show_col_types = FALSE )

# transform pi0 using logit, which is prediction of bias assuming `pi0_true == 0`
data <- data %>% mutate(
                     pi0_logit = qlogis( pi0 ),
                     pi0_logit_CIL = qlogis( pi0_CIL ),
                     pi0_logit_CIU = qlogis( pi0_CIU )
                 )

# fit the same models we considered on the simulated data
obj_power_law <- nls(
    pi0 ~ a / ( n^b * fst^c ),
    data = data,
    start = c( a=1, b=1, c=1 )
)
obj_abc <- nls(
    pi0 ~ 1 / ( 1 + a * n^b * fst^c ),
    data = data,
    start = c( a=1, b=1, c=1 )
)
obj_ab <- nls(
    pi0 ~ 1 / ( 1 + a * n^b * fst ),
    data = data,
    start = c( a=1, b=1 )
)
obj_ac <- nls(
    pi0 ~ 1 / ( 1 + a * n * fst^c ),
    data = data,
    start = c( a=1, c=1 )
)
obj_a <- nls(
    pi0 ~ 1 / ( 1 + a * n * fst ),
    data = data,
    start = c( a=1 )
)
obj_lm <- nls(
    pi0 ~ a - b * n - c * fst,
    data = data,
    start = c( a = 1, b = 1, c = 1 )
)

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

# save table as nice report for paper, to load automatically
write_tsv( report, 'pi0-n-fst-model-fits.txt' )

# PLOTS

# add minor nudges so every label is unobstructed (at least in main, but close enough for detailed cases)
nudge_y <- 0.015
nudge_x <- 0.3 # needs to be much bigger than nudge-y
data <- data %>% mutate( nudge_x = 0, nudge_y = nudge_y )
# these are the individual edits
subpops_under <- c( 'HGDP', 'EAS', 'EAST_ASIA', 'HO', 'Europe', 'MiddleEast', 'CENTRAL_SOUTH_ASIA', 'MAfrica' )
data$nudge_y[ data$subpop %in% subpops_under ] <- - nudge_y
# populations on the left have a y-nudge of zero
subpops_left <- c( 'Americas', 'SAsia', 'NAsia', 'Oceania' )
data$nudge_x[ data$subpop %in% subpops_left ] <- - nudge_x
data$nudge_y[ data$subpop %in% subpops_left ] <- 0


errorbar_width <- 0.2

wh <- fig_scale( 4/3 )
fig_start( 'pi0-n-fst', width = wh[1], height = wh[2] )

# visualize in original scale (for y only)
ggplot( data, aes( x = log( n * fst ), y = pi0, col = dataset ) ) +
    # use best model only
    geom_function( fun = function(x) 1 / ( 1 + coefficients(obj_a) * exp( x ) ), col = 'black' ) +
    geom_point() +
    geom_errorbar( aes( ymin = pi0_CIL, ymax = pi0_CIU, width = errorbar_width ) ) +
    theme_classic() + 
    geom_text( aes( label = subpop ), size = 2, nudge_x = data$nudge_x, nudge_y = data$nudge_y ) +
    labs( x = expression( log( n * F[ST] ) ), y = expression( 'Estimated ' * pi[0] ), col = 'Dataset' ) # , col = 'Fit scale and Model'

fig_end()
