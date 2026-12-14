finite_qc = function(X, perc_missing=0.9, dim=2, index=TRUE) {
  if(dim == 1) {
    n <- ncol(X)
    #remove SNPs with too many missing values 
    n.finite <- apply(X, 1, function(x) sum(is.finite(x)))
    print(paste("# SNPs with missing data > perc_missing: ", sum(n.finite <= floor(perc_missing * n))))
    #remove if there's only one genotype
    unique.x <- apply(X, 1, function(x) length(unique(na.omit(x))))
    print(paste("# SNPs having one genotype: ", sum(unique.x == 1)))
    
    keep.index <- (n.finite > floor(perc_missing * n)) & (unique.x > 1)
    if(!index) X <- X[keep.index, ]
  } else if(dim == 2){
    n <- nrow(X)
    #remove SNPs with too many missing values
    n.finite <- apply(X, 2, function(x) sum(is.finite(x)))
    print(paste("# SNPs with missing data > perc_missing: ", sum(n.finite <= floor(perc_missing * n))))
    #remove if there's only one genotype
    unique.x <- apply(X, 2, function(x) length(unique(na.omit(x))))
    print(paste("# SNPs having one genotype: ", sum(unique.x == 1)))
    
    keep.index <- (n.finite > floor(perc_missing * n)) & (unique.x > 1)
    if(!index) X <- X[,keep.index]
  } else {
    stop("dim must be 1 (row-wise) or 2 (col-wise; BEDMatrix)")
  }

  if(index) {
    return(keep.index)
  } else {
    return(X)
  }
}

maf = function(X) {
  return(apply(X, 1, maf_snp))
}

maf_snp = function(x) {
  AA = sum(x==2, na.rm=TRUE)
  AB = sum(x==1, na.rm=TRUE)
  BB = sum(x==0, na.rm=TRUE)
  PA = (2*AA + AB)/(2*length(na.omit(x)))
  PB = (2*BB + AB)/(2*length(na.omit(x)))
  return(min(PA, PB))
}
