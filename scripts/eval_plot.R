# for quantiles
probs <- (0:4)/4
probs_names <- c('min', 'ql', 'median', 'qu', 'max')
# transparency values for quartiles and extrema
alpha_q <- 0.4
alpha_e <- 0.2

# global vars: methods,
# package deps: tidyverse
eval_plot <- function( name_out, data, xvar = NA, xlab = NA, pi0_true_line = NA ) {
    if (is.na( xvar ) )
        stop( 'Please define `xvar`!' )
    
    # rename method values
    data <- data %>% mutate( method = methods$nice[ match( method, methods$code ) ] )
    # make sure order is as desired too
    data <- data %>% mutate( method = factor( method, levels = methods$nice ) )
    # rename method so it looks nicer
    data <- data %>% rename( Method = method )
    
    # summarize data to get means and standard errors
    # repeat for each metric 
    data1 <- data %>% group_by( !!sym( xvar ), Method ) %>% reframe( y = quantile( srmsdp, probs, na.rm = TRUE), prob = probs_names ) %>% spread( prob, y )
    data2 <- data %>% group_by( !!sym( xvar ), Method ) %>% reframe( y = quantile( aucpr, probs, na.rm = TRUE), prob = probs_names ) %>% spread( prob, y )
    data3 <- data %>% group_by( !!sym( xvar ), Method ) %>% reframe( y = quantile( pi0, probs, na.rm = TRUE), prob = probs_names ) %>% spread( prob, y )

    fig_start( name_out, width = 10, height = 2.7 )

    p1 <- ggplot( data1, aes( x = !!sym( xvar ), y = median, col = Method ) ) +
        # background band of calibrated values
        geom_rect( xmin = -Inf, xmax = Inf, ymin = -srmsd_cut, ymax = srmsd_cut, fill = 'gray85', inherit.aes = FALSE ) +
        expand_limits(y = srmsd_cut * c(-1, 1) ) +
        # zero line too
        geom_hline( yintercept = 0, linetype = 'dashed', color = 'gray' ) + 
        # quartile bands
        geom_ribbon( aes( ymin = ql, ymax = qu, fill = Method ), alpha = alpha_q, color = NA ) +
        ## # extrema bands
        ## geom_ribbon( aes( ymin = min, ymax = max, fill = Method ), alpha = alpha_e, color = NA ) +
        # median lines
        geom_line() +
        theme_classic() +
        labs( x = xlab, y = expression( SRMSD[p] ) )

    p2 <- ggplot( data2, aes( x = !!sym( xvar ), y = median, col = Method ) ) +
        geom_ribbon( aes( ymin = ql, ymax = qu, fill = Method ), alpha = alpha_q, color = NA ) +
        ## geom_ribbon( aes( ymin = min, ymax = max, fill = Method ), alpha = alpha_e, color = NA ) +
        geom_line() +
        theme_classic() +
        labs( x = xlab, y = expression( AUC[PR] ) )

    p3 <- ggplot( data3, aes( x = !!sym( xvar ), y = median, col = Method ) ) +
        geom_ribbon( aes( ymin = ql, ymax = qu, fill = Method ), alpha = alpha_q, color = NA ) +
        ## geom_ribbon( aes( ymin = min, ymax = max, fill = Method ), alpha = alpha_e, color = NA ) +
        geom_line() +
        theme_classic() +
        labs( x = xlab, y = expression( 'Estimated ' * pi[0] ) )

    # one case plots true pi0 on x-axis, so desired value is on diagonal, but rest of cases have fixed true pi0 (horizontal line) and something else on x-axis
    p3 <- p3 + if ( is.na( pi0_true_line ) ) {
                   geom_abline( slope = 1, intercept = 0, linetype = 'dashed', color = 'gray' )
               } else {
                   geom_hline( yintercept = pi0_true_line, linetype = 'dashed', color = 'gray' )                   
               }
    
    # combine into panels!
    print(
        ggarrange( p1, p2, p3, nrow = 1, labels = c('A', 'B', 'C'), common.legend = TRUE, legend = 'right' )
    )

    fig_end()
}
