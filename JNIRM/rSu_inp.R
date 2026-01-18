#' Gibbs update for multiplicative effects covariance
#' 
#' @usage rSu(U) 
#' @param U n X K current value of U
#' @author Selena Wang
#' @export rSu_inp
#'
rSu_inp<-function(U) 
{
  K <- ncol(U)
  n <- nrow(U)

  S=1/rgamma(1, (1 + nrow(U)*K)/2, (1 + sum(t(U)%*%U))/2)
  
  list("Su" = S*diag(K))
  
  
}


