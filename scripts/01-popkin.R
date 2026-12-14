# gets popkin and FST estimates in parallel for all subpopulations!

library(BEDMatrix)
library(popkin)
library(genio)
library(parallel)
library(tibble)
library(readr)

# go where the data is
setwd( '../analysis' )

# get list of files to process
files <- c() # grow as we go
datasets <- c('HGDP', 'HO', 'TGP')
for ( dataset in datasets ) {
    # start with self
    files <- c( files, paste0( dataset, '/data/data.bed' ) )
    # add subpopulations
    dir <- paste0( dataset, '/data/subpopulation_maf01_sHWE' )
    # list of files to process, full path
    files <- c( files, list.files( dir, pattern='\\.bed$', full.names=TRUE ) )
}

# remove all bed extensions now, for convenience
files <- sub( '\\.bed$', '', files )

# function that processes each file
popkin_wrap <- function ( file ) {
    # want number of loci regardless
    m <- count_lines( file, 'bim' )
    if ( file.exists( paste0( file, '.grm.bin' ) ) ) {
        # use precalculated matrices if present
        kinship <- read_grm( file )$kinship
    } else {
        # calculate kinship for first time
        # load BEDMatrix object
        X <- BEDMatrix( file, simple_names = TRUE, p = m )
        # also FAM table
        fam <- read_fam( file )
        # run popkin without labels
        kinship <- popkin( X )
        # save as binary GRM
        # ID subtable will contain sub-subpops this way!
        write_grm( file, kinship, fam = fam )
    }
    # calculate FST, mean kinship, and sample size
    FST <- fst( kinship )
    mean_kinship <- mean( kinship )
    n <- nrow( kinship )
    return( c( FST, mean_kinship, n, m ) ) 
}

# run in parallel, collect FSTs!
# because we use BEDMatrix, memory usage should be very low
fsts <- mclapply( files, popkin_wrap, mc.cores = detectCores() )

# organize into a nice, simple table
# first clean this a little bit
files <- sub( '/data', '', files ) # applies to all cases
files <- sub( '/subpopulation_maf01_sHWE', '', files ) # subpopulation cases only
files <- strsplit( files, '/' )
# separate data as vectors
dataset <- sapply( files, function(x) x[1] )
subpop <- sapply( files, function(x) x[2] )
mean_kinships <- sapply( fsts, function(x) x[2] )
ns <- sapply( fsts, function(x) x[3] )
ms <- sapply( fsts, function(x) x[4] )
fsts <- sapply( fsts, function(x) x[1] ) # do last to overwrite safely
# now join into tibble!
data <- tibble( dataset = dataset, subpop = subpop, fst = fsts, mean_kinship = mean_kinships, n = ns, m = ms )
# cases where subpop=='data' are total, replace with dataset name as it shows up better in plots this way
indexes <- data$subpop == 'data'
data$subpop[ indexes ] <- data$dataset[ indexes ]
# print table to text file
write_tsv( data, 'fst.txt' )

