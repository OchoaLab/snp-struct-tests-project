# popkin plots per subpop

library(readr)
library(genio)
library(popkin)
library(ochoalabtools)

# go where the data is
setwd( '../analysis' )

# read precalculated FST table
data <- read_tsv( 'fst.txt', show_col_types = FALSE )

# reconstruct path to individual files to process
data$file_in <- paste0( data$dataset, '/data/subpopulation_maf01_sHWE/', data$subpop )
data$file_out <- paste0( data$dataset, '/figures/subpopulation_maf01_sHWE/kinship/', data$subpop )

# total datasets are treated slightly differently
indexes <- data$dataset == data$subpop
data$file_in[ indexes ] <- paste0( data$dataset[ indexes ], '/data/data' )
data$file_out[ indexes ] <- paste0( data$dataset[ indexes ], '/figures/kinship' )

# need to load subpop annotations!
datasets <- unique( data$dataset )
annots <- list()
for ( dataset in datasets ) {
    # path to annotations file
    annot_file <- paste0( dataset, '/data/pops-annot.txt' )
    # read it and store to larger list
    annots[[ dataset ]] <- read_tsv( annot_file, comment = '#', show_col_types = FALSE )
    # also create output directories if needed
    dir_out <- paste0( dataset, '/figures/subpopulation_maf01_sHWE/kinship/' )
    if ( !dir.exists( dir_out ) )
        dir.create( dir_out )
}

# function that processes a single input dataset
plot_popkin_subpop <- function( file_in, file_out, annot ) {
    # skip if output file already exists (do not automatically regenerate!)
    if ( file.exists( paste0( file_out, '.pdf' ) ) )
        return()
    
    # read GRM
    grm <- read_grm( file_in )
    kinship <- grm$kinship
    fam <- grm$fam

    # reorder all data
    indexes <- order( match( fam$fam, annot$pop ) )
    fam <- fam[ indexes, ]
    kinship <- kinship[ indexes, indexes ]

    # plot!
    fig_start(
        file_out,
        width = 6,
        height = 5
    )
    plot_popkin(
        inbr_diag( kinship ),
        labs = fam$fam,
        labs_line = 0.2,
        labs_lwd = 0.1,
        labs_las = 2,
        labs_cex = 0.4,
        leg_width = 0.2,
        mar = 3.5
    )
    fig_end()
}

# loop through files
for ( i in 1 : nrow( data ) ) {
    file_in <- data$file_in[i]
    file_out <- data$file_out[i]
    annot <- annots[[ data$dataset[i] ]]
    plot_popkin_subpop( file_in, file_out, annot )
}
