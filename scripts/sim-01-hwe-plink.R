library(genbin)
library(optparse) # for terminal options
library(readr)

# constants
name_data <- 'data'
name_out <- 'hwe-plink'

### ARGV ###

# define options
option_list <- list(
    make_option("--bfile", type = "character", default = NA, 
                help = "Base name for input plink files (.BED/BIM/FAM)", metavar = "character"),
    make_option("--midp", action = "store_true", default = FALSE, 
                help = "Use `midp` option (to pass to plink2)"),
    make_option(c("-r", "--rep"), type = "integer", default = 1,
                help = "Replicate number", metavar = "int")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

# get values
name <- opt$bfile
midp <- opt$midp
rep <- opt$rep

# stop if name is missing
if ( is.na(name) )
    stop('`--bfile` terminal option is required!')

# update output name if needed
if ( midp )
    name_out <- paste0( name_out, '-midp' )

# move to where the data is
setwd( '../simulations/' )
setwd( name )
setwd( paste0( 'rep-', rep ) )

### TEST ###

# calculate HWE p-values and other stats
data <- plink_hardy( name_data, midp = midp )
pvals <- data$p

### SAVE ###

# save all p-values
write_lines( pvals, paste0( 'pvals-', name_out, '.txt.gz' ) )

### cleanup ###

delete_files_plink_hardy( name_data )
delete_files_log( name_data )
