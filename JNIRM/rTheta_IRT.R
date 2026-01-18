#' Gibbs sampling of Theta in the IRT model
#' 
#' A Gibbs sampler for updating the Person latent effect Theta.
#' 
#' @usage rTheta_IRT(H, Beta, Alpha, Theta, Stheta, s1 = 1)
#' @param H n X m normal item response matrix
#' @param Beta m X 1 item intercept vector
#' @param Alpha D X m item intercept vector
#' @param Theta D X n current value of Theta
#' @param s1 item response variance
#' @param Stheta D X D covariance of Theta
#' @return \item{Theta}{a new value of Theta}
#' @author Selena Wang
#' @export rTheta_IRT
rTheta_IRT<-function(H, Beta, Alpha, Theta , s1, Stheta)
{
  D<-nrow(Theta) ; n<-ncol(Theta); m = ncol(H)
  
  t<-H - matrix(rep(1,n)) %*% t(Beta)

  ivTheta <- solve(Stheta )
  
 
if(D>1){
  ## update each Theta[i,]
  for(i in rep(sample(1:n),4))
  {
    l<-(rowSums(Alpha*t[i,]) /s1)
    
    iQ<- solve(  ivTheta + ( Alpha %*% t(Alpha) )/s1  )
    
    Theta[,i]<- iQ%*%l + t(chol(iQ))%*%rnorm(D) 
    
  }
}else{
  for(i in rep(sample(1:n),4))
  {
    l<-(sum(Alpha*t[i,]) /s1 )
    
    iQ<- solve(  ivTheta + sum( Alpha^2 )/s1  )
    
    Theta[,i]<- iQ%*%l + t(chol(iQ))%*%rnorm(D) 
    
  }
}


  



  t(Theta) 
}







