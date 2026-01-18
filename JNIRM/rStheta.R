#' Gibbs update for multiplicative effects covariance
#' 
#' @usage rSutheta(U,Theta,Sutheta0=NULL,etautheta=NULL)
#' @param Theta D X n current value of Theta
#' @param Stheta D X D covariance of Theta
#' @param Stheta0 prior (inverse) scale matrix for the prior distribution
#' @param etatheta prior degrees of freedom for the prior distribution
#' @author Selena Wang
#' @export rStheta
#'
rStheta<-function(Theta,Stheta, Stheta0=NULL,etatheta=NULL) 
{
  D <- nrow(Theta)
  n <- ncol(Theta)
  if(is.null(Stheta0)){ Stheta0<-diag(D) } 
  if(is.null(etatheta)){ etatheta<-D+2 }
  Q=t(Theta)
  S=solve(rwish(solve(Stheta0*etatheta+t(Q) %*% Q), etatheta+n))
  
    list("Stheta" = S)


}


