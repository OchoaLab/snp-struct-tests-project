library(bnpsd)
library(simgenphen)
library(genio)
library(readr)
library(optparse) # for terminal options

### ARGV ###

# define options
option_list = list(
    make_option(c("-n", "--n_ind"), type = "integer", default = 1000,
                help = "number of individuals", metavar = "int"),
    make_option(c("-m", "--m_loci"), type = "integer", default = 500000, 
                help = "number of loci", metavar = "int"),
    make_option(c("-r", "--rep"), type = "integer", default = 1,
                help = "Replicate number", metavar = "int"),
    make_option(c("-p", "--prop_unstruc"), type = "double", default = 0.5, 
                help = "Proportion of SNPs that are unstructured, the rest are structured", metavar = "double"),
    make_option(c("-k", "--k_subpops"), type = "integer", default = 3, 
                help = "admixture intermediate subpopulations", metavar = "int"),
    make_option(c("-f", "--fst"), type = "double", default = 0.3, 
                help = "FST (fixation index)", metavar = "double"),
    make_option(c("-s", "--bias_coeff"), type = "double", default = 0.5, 
                help = "admixture bias coeff", metavar = "double"),
    make_option(c("-g", "--generations"), type = "integer", default = 1, 
                help = "number of generations, for realistic local kinship", metavar = "int")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

# get values
n_ind <- opt$n_ind
m_loci <- opt$m_loci
rep <- opt$rep
prop_unstruc <- opt$prop_unstruc
k_subpops <- opt$k_subpops
fst <- opt$fst
bias_coeff <- opt$bias_coeff
generations <- opt$generations


### OUTPUT ###

name_out <- paste0(
    'admix',
    '-n', n_ind,
    '-m', m_loci,
    '-k', k_subpops,
    '-f', fst,
    '-s', bias_coeff,
    '-g', generations,
    '/pi0-', prop_unstruc,
    '/rep-', rep
)

setwd( '../simulations/' )
dir.create( name_out, recursive = TRUE )
setwd( name_out )

### SIM ###

# calculate number of loci that are differentiated vs unstructured
m_loci_unstruc <- round( prop_unstruc * m_loci )
m_loci_struc <- m_loci - m_loci_unstruc

### unstructured part

obj <- draw_all_unstructured( n_ind, m_loci_unstruc )
X <- obj$X
p_anc <- obj$p_anc

### admix

# first construct population parameters
# (relatedness but no loci)
data_pop <- sim_pop(
    n_ind = n_ind,
    k_subpops = k_subpops,
    bias_coeff = bias_coeff,
    fst = fst,
    G = generations
)

# now draw genotypes!
data_geno <- sim_geno(
    data_pop$admix_proportions_1,
    data_pop$inbr_subpops,
    data_pop$fam,
    data_pop$ids,
    m_loci_struc
)

# concatenate at end
X <- rbind( X, data_geno$X )
p_anc <- c( p_anc, data_geno$p_anc )

### SAVE ###

write_plink( 'data', X )
# first these many loci are unstructured, need to identify them for RMSD/AUC calculations later
write_lines( m_loci_unstruc, 'm_loci_unstruc.txt' )

# no immediate plans to use it, but save it just in case
write_lines( p_anc, 'p_anc.txt.gz' )
save( data_pop, file = 'simgenphen.RData' ) # may be overkill, but maybe this is small enough
