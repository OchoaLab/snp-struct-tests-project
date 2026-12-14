library(genio)
library(readr)
library(bnpsd)
library(optparse) # for terminal options

### ARGV ###

# small sample sizes suffice for type I error evals via SRMSD

# define options
option_list = list(
    make_option(c("-n", "--n_ind"), type = "integer", default = 1000,
                help = "number of individuals", metavar = "int"),
    make_option(c("-m", "--m_loci"), type = "integer", default = 500000, 
                help = "number of loci", metavar = "int"),
    make_option(c("-r", "--rep"), type = "integer", default = 1,
                help = "Replicate number", metavar = "int")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

# get values
n_ind <- opt$n_ind
m_loci <- opt$m_loci
rep <- opt$rep

### OUTPUT ###

name_out <- paste0( 'unstructured-n', n_ind, '-m', m_loci, '/rep-', rep )

setwd( '../simulations/' )
dir.create( name_out, recursive = TRUE )
setwd( name_out )

### SIM ###

obj <- draw_all_unstructured( n_ind, m_loci )
X <- obj$X
p_anc <- obj$p_anc

### SAVE ###

write_plink( 'data', X )
# no immediate plans to use it, but save it just in case
write_lines( p_anc, 'p_anc.txt.gz' )
