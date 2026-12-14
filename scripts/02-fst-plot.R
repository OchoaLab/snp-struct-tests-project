# barplot of all FST estimates per subpop

library(readr)
library(ochoalabtools)

# go where the data is
setwd( '../analysis' )

# read precalculated FST table
data <- read_tsv( 'fst.txt', show_col_types = FALSE )

# shrink long labels
data$subpop[ data$subpop == 'CENTRAL_SOUTH_ASIA' ] <- 'CS_ASIA'

# merged identifies for big barplot
data$subpop2 <- paste0( data$dataset, '/', data$subpop )

# total cases clean up a bit (it repeats name otherwise)
indexes <- data$dataset == data$subpop
data$subpop2[ indexes ] <- data$dataset[ indexes ]

# re-sort table by FST
data <- data[ order( data$fst ), ]

# plot!
fig_start(
    'fst',
    mar_b = 6
)
barplot(
    data$fst,
    names.arg = data$subpop2,
    las = 2,
    cex.names = 0.5,
    ylab = expression(bold(F[ST]))
)
mtext( 'Subpopulation', side = 1, line = 5 )
fig_end()
