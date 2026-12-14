library(BEDMatrix)

# Neo previously identified cases where all non-missing genotypes were 1, which are a problem for our model potentially
# (all zeros or all 2s are avoided due to MAF filters).
# hopefully those have gone away after our more aggressive missingness filters, let's check

# go where data is
setwd( '../analysis' )

# to get back to base easily
dir_orig <- getwd()

names <- c( 'HGDP', 'HO', 'TGP' )

for ( name in names ) {
    message( name )
    setwd( name )
    setwd( 'data' ) # one more subdir
    X <- BEDMatrix( 'data' )
    m <- ncol( X )

    for ( i in 1 : m ) {
        # get row
        xi <- X[ , i ]
        if ( all( xi == 1, na.rm = TRUE ) )
            message( 'All hets locus: ', i )
    }

    setwd( dir_orig )
}
