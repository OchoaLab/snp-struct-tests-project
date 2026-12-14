#' Pi0 estimation using a non-analytical bootstrap algorithm
#'
#' This is a function to estimate pi0 using the bootstrap, directly dervied from the qvalue version 1.43 (Bioconductor 3.0).
#' Try \code{qvalue::pi0est} or other pi0 estimation methods. This function is preserved because in the newer qvalue package (version > 2.0), the bootstrap method is replaced by a closed form solution.
#' In practice, the closed form solution may fail due to a very small pi0 (e.g., generally small p-values) or others.
#'
#' @param p a vector of p-values.
#' @param lambda the value of the tuning parameter to estimate pi0 (optional)
#' @param robust an indicator of whether it is desired to make the estimate more robust for small p-values and a direct finite sample estimate of pFDR (optional)
#'
#' @return \code{pi0est_bootstrap} returns a pi0 estimate
#'
#' @author John D. Storey, Alan Dabney
#' 
#' @export
pi0est_bootstrap <- function(p=NULL, lambda=seq(0,0.90,0.05), robust=FALSE) {
  if(min(p)<0 || max(p)>1) {
    print("ERROR: p-values not in valid range.")
    return(0)
  }
  if(length(lambda)>1 && length(lambda)<4) {
    print("ERROR: If length of lambda greater than 1, you need at least 4 values.")
    return(0)
  }
  if(length(lambda)>1 && (min(lambda) < 0 || max(lambda) >= 1)) { ## change by Alan:  check for valid range for lambda
    print("ERROR: Lambda must be within [0, 1).")
    return(0)
  }
  m <- length(p)
  
  if(length(lambda)==1) {
    if(lambda<0 || lambda>=1) { ## change by Alan:  check for valid range for lambda
      print("ERROR: Lambda must be within [0, 1).")
      return(0)
    }
    
    message(paste("Using a single lambda value of ",lambda,"."))
    pi0 <- mean(p >= lambda)/(1-lambda)
    pi0 <- min(pi0,1)
  } else {
    message(paste("Using",length(lambda), "lambda values."))
    
    pi0 <- rep(0,length(lambda))
    for(i in 1:length(lambda)) {
      pi0[i] <- mean(p >= lambda[i])/(1-lambda[i])
    }
    
    minpi0 <- min(pi0)
    mse <- rep(0,length(lambda))
    pi0.boot <- rep(0,length(lambda))
    for(i in 1:100) {
      p.boot <- sample(p,size=m,replace=TRUE)
      for(i in 1:length(lambda)) {
        pi0.boot[i] <- mean(p.boot>lambda[i])/(1-lambda[i])
      }
      mse <- mse + (pi0.boot-minpi0)^2
    }
    pi0 <- min(pi0[mse==min(mse)])
    pi0 <- min(pi0,1)
  }
  if(pi0 <= 0) {
    print("ERROR: The estimated pi0 <= 0. Check that you have valid p-values or use another lambda method.")
    return(0)
  }
  return(pi0)
}

#' More helpful messages and robust estimation of Pi0
#'
#' @param pvalues a vector of p-values.
#' @export
pi0est_robust <- function(pvalues) {
  pmax = max(pvalues, na.rm=TRUE)
  if(pmax < .9) {
    error(paste("Examine the p-values histogram. Max p-value =",pmax))
    return(NA)
  }
  
  message(paste("Trying running the default qvalue::pi0est."))
  pi0 <- try(qvalue::pi0est(pvalues)$pi0, silent = TRUE)
  
  if ("try-error" %in% class(pi0)) {
    message(paste("Found an error in running qvalue::pi0est, as above."))
    message(paste("Running the bootstrap algorithm on p-values."))
    
    pi0 <- try(pi0est_bootstrap(pvalues,lambda=seq(0.05,pmax-.01,0.05)), silent=TRUE)
  }
  
  return(pi0)
}

#' Alex's fix for the pi0est spline method
pi0est_lambda <- function(p) {
  # another hack: with extremely significant cases, default spline method fails utterly badly
  # default works most of the time
  lambda <- seq( 0.05, 0.95, 0.05 )
  # set a smart non-default when maximum is not big enough
  max_p <- max( p, na.rm = TRUE )
  if ( max_p < 0.2 ) {
    # in this rare special case, the sequence results in less than 4 lambda values, which causes an error
    # this sets up an alternate sequence that guarantees 4 values
    lambda <- ( 1 : 4 ) / 5 * max_p
  } else if ( max_p < 0.95 ) {
    lambda <- seq( 0.05, max_p, 0.05 )
  }
  # calculate pi0 and save
  pi0 <- qvalue::pi0est( p, lambda = lambda )$pi0
  return(pi0)
}