# make a pretty table to load/include directly in paper (fix decimals, etc)

library(tidyverse)

# go where the data is
setwd( '../analysis' )

# load FST data
data <- read_tsv( 'fst-pi0.txt', show_col_types = FALSE )

# reorder columns for better presentation, also mean-kinship wasn't used in any modeling
data <- data %>% select( -mean_kinship ) %>% relocate( n, m, .before = fst )

# handle excessive precision
data$fst <- format( data$fst, digits = 2 )
data$pi0 <- format( data$pi0, digits = 3 )
data$pi0_CIL <- format( data$pi0_CIL, digits = 3 )
data$pi0_CIU <- format( data$pi0_CIU, digits = 3 )

# some subpop names have underscores, LaTeX wants those escaped
data <- data %>% mutate( subpop = gsub( '_', "\\_", subpop, fixed = TRUE ) )

# done!
write_tsv( data, 'fst-pi0-pretty.txt' )
