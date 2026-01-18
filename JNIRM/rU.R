#' Gibbs sampling of U
#' 
#' A Gibbs sampler for updating the multiplicative effect matrices U.
#' 
#' @usage rU(Z, U, s2 = 1, rho, offset)
#' @param Z n X n normal relational matrix
#' @param U n X K matrix containing current value of U
#' @param Theta D X n current value of Theta
#' @param Stheta D X D covariance of Theta
#' @param Sutheta D X K covariance between U and Theta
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
#  rU(E,U0) 
#' 
#' @export rU
rU<-function(Z,U,Theta, Stheta, Sutheta, Su, s2=1,rho, offset=0)
{
  E<-Z-offset
  K<-ncol(U) ; n<-nrow(U) 
  
  invUTheta <- (-1)*solve(Stheta - Sutheta %*% solve(Su) %*% t(Sutheta)) %*% Sutheta %*% solve(Su)
  
  invThetaU <- (-1)* solve( Su - t(Sutheta) %*% solve(Stheta) %*% Sutheta) %*% t(Sutheta) %*% solve(Stheta)
  
  
  ivU <- solve(Su - t(Sutheta) %*% solve(Stheta) %*% Sutheta)

  ## decorrelate
  Se<-matrix(c(1,rho,rho,1),2,2)*s2
  iSe2<-mhalf(solve(Se))
  td<-iSe2[1,1] ; to<-iSe2[1,2]
  
  Es<-td*E+to*t(E)
  
    for(i in rep(sample(1:n),4))
    {
      l<- ((apply(U*Es[i,],2,sum) -  U[i,]*Es[i,i] )*(td + to) 
      - .5*t(invUTheta) %*% Theta[,i]- .5*invThetaU %*% Theta[,i])
      iQ<- solve(  ivU +    (td + to)^2*( crossprod(U) - U[i,]%*%t(U[i,]) ) ) 
      U[i,]<- iQ%*%l + t(chol(iQ))%*%rnorm(K) 
    }


  ## update each U[i,]


  U
}







