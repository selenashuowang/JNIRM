#' Gibbs sampling of U for the network model
#' 
#' A Gibbs sampler for updating the multiplicative effect matrices U.
#' 
#' @usage rU_network(Z, U, s2 = 1, rho, offset)
#' @param Z n X n normal relational matrix
#' @param U n X K matrix containing current value of U
#' @param Su K X K matrix containing covariance of U
#' @param s2 dyadic variance
#' @param rho dyadic correlation
#' @param offset a matrix of the same dimension as Z. It is assumed that 
#' Z-offset follows a SRRM, so the offset should contain any multiplicative 
#' effects (such as \code{U\%*\% t(U) } )
#' @return \item{U}{a new value of U}
#' @author Selena Wang
#' @examples
#' 
#' U0<-matrix(rnorm(30,2),30,2) 
#' E<- U0%*%t(U0) + matrix(rnorm(30^2),30,30) 
#  rU_network(E,U0) 
#' 
#' @export rU_network
rU_network<-function(Z,U,Su, s2=1,rho, offset=0)
{
  n<-nrow(Z)
  E<-Z-offset
  K<-ncol(U) ; n<-nrow(U) 
  
  ivU <- solve(Su)
  
  ## decorrelate
  Se<-matrix(c(1,rho,rho,1),2,2)*s2
  iSe2<-mhalf(solve(Se))
  td<-iSe2[1,1] ; to<-iSe2[1,2]
  
  Es<-td*E+to*t(E)
  
  ## update each U[i,]
  for(i in rep(sample(1:n),4))
  {
    l<-( apply(U*Es[i,],2,sum) -  U[i,]*Es[i,i] )*(td + to)
    iQ<- solve(  ivU +    (td + to)^2*( crossprod(U) - U[i,]%*%t(U[i,]) ) ) 
    U[i,]<- iQ%*%l + t(chol(iQ))%*%rnorm(K) 
  }
  
  U
}







