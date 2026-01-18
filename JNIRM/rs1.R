#' Gibbs update for item response variance
#' 
#' Gibbs update for item response variance
#' 
#' 
#' @usage rs1(H, offset=0,nu1=NULL,s10=NULL)
#' @param H n X m normal item response matrix
#' @param offset matrix of the same dimension as H. It is assumed that H-offset
#' is equal to noise, so the offset should contain any additive and 
#' multiplicative effects (such as \code{ Beta + Alpha*Theta  } 
#' @param nu1 prior degrees of freedom 
#' @param s10 prior estimate of s2
#' @return a new value of s1
#' @author Selena Wang
#' @export rs1
rs1 <-function(H,offset=0,nu1=NULL,s10=NULL)
  { 
    Ep <- H-offset
    N <- nrow(H)
    M <- ncol(H)
    if(is.null(nu1)){ nu1<-1 } 
    if(is.null(s10)){ s10<-1 } 

    1/rgamma(1, (N*M+s10)/2 , (sum(Ep^2)+nu1*s10)/2 )
  }
