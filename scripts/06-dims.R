library(readr)
library(genio)

fam <- read_fam( 'data' )
data <- read_tsv( 'pops-annot.txt', comment = '#', show_col_types=FALSE )

indexes <- match( fam$fam, data$pop )
fam$superpop <- data$superpop[ indexes ]

nrow( fam )
length( unique( fam$fam ) )
length( unique( fam$superpop ) )

