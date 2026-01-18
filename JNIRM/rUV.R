#' Gibbs sampling of U and V
#' 
#' A Gibbs sampler for updating the multiplicative effect matrices U and V
#' 
#' @param Z n X n normal relational matrix
#' @param Theta current value of Theta
#' @param U current value of U
#' @param V current value of V 
#' @param S covariance of (U V Theta) 
#' @param rho dyadic correlation
#' @param s2 dyadic variance
#' @param offset a matrix of the same dimension as Z. It is assumed that   
#' Z-offset is equal to the multiplicative effects plus dyadic noise, so the 
#' offset should contain any additive effects (such as \code{Xbeta(X,beta+ 
#' outer(a,b,"+")  }  )
#'
#' @return \item{U}{a new value of U} \item{V}{a new value of V}
#' @author Selena Wang
#' @export rUV
rUV <-
function(Z,Theta, U,V,S,rho,s2=1,offset=0)
{ 
  E<-Z-offset

  K<-ncol(U) 
  D<-ncol(Theta)

  Se<-matrix(c(1,rho,rho,1),2,2)*s2
  iSe2<-mhalf(solve(Se))
  g<-iSe2[1,1] ; d<-iSe2[1,2]

  for(r in sample(1:K))
  {
    Er<- E - U[,-r]%*%t(V[,-r]) ;  Es<- (g^2+d^2)*Er+2*g*d*t(Er)

    ## update Ur
    vr<-V[,r]
    ## get conditional variance
    b1<- S[c(r,(2*K+1):(2*K+D)),-c(r,(2*K+1):(2*K+D))]%*%solve(S[-c(r,(2*K+1):(2*K+D)),-c(r,(2*K+1):(2*K+D))])
    ## D+1 by D+1 matrix of conditional variance matrix
    v1<- S[c(r,(2*K+1):(2*K+D)),c(r,(2*K+1):(2*K+D))] - b1%*%S[-c(r,(2*K+1):(2*K+D)),c(r,(2*K+1):(2*K+D))]
    ## D+1 by N matrix of conditional mean
    m1<- b1%*% t(cbind(U[,-r],V))
    
    ## block matrix of the conditional variance matrix
    Su = matrix(v1[1,1], nrow=1, ncol=1)
    Stheta = matrix(v1[(1+1):(1+D),(1+1):(1+D) ], nrow=D, ncol=D)
    Sutheta =matrix(v1[(1+1):(1+D),1], nrow = D, ncol = 1)
    
    ## inverse of the block matrix
    
    ivTheta <- solve(Stheta - Sutheta %*% solve(Su) %*% t(Sutheta))
    invUTheta <- (-1)*solve(Stheta - Sutheta %*% solve(Su) %*% t(Sutheta)) %*% Sutheta %*% solve(Su)
    invThetaU <- (-1)* solve( Su - t(Sutheta) %*% solve(Stheta) %*% Sutheta) %*% t(Sutheta) %*% solve(Stheta)
    ivU <- solve(Su - t(Sutheta) %*% solve(Stheta) %*% Sutheta)
    

    invSu <- (solve(v1) %*% m1)[1,]


    ssv<-max(sum(vr^2),1e-6)
    a<- (g^2+d^2)*ssv+c(ivU) ; c<- -2*g*d/(a^2+a*2*g*d* ssv) 
    ## W%*%r
    Esv<-Es%*%vr 
    n0<-(- t(0.5*invThetaU %*% t(Theta)) - t(0.5* t(invUTheta) %*% t(Theta)) + invSu)
    m1<- Esv/a + c*vr*sum((Esv+n0)*vr)  + n0/a  
    #Vh<-sqrt(1/a)*diag(nrow(E))+(vr%*%t(vr))*(sqrt(1/a+ssv*c)-sqrt(1/a))/ssv 
    ah<-sqrt(1/a) ; bh<-(sqrt(1/a+ ssv*c)- sqrt(1/a) )/ssv ; e<-rnorm(nrow(E)) 
    U[,r]<- m1 + ah*e + bh*vr*sum(vr*e) 
    ##

    ## update Vr 
    ur<-U[,r] 
    rv<-K+r
    b0<- S[c(rv,(2*K+1):(2*K+D)),-c(rv,(2*K+1):(2*K+D))]%*%
      solve(S[-c(rv,(2*K+1):(2*K+D)),-c(rv,(2*K+1):(2*K+D))])
    ## D+1 by D+1 matrix of conditional variance
    v0<- S[c(rv,(2*K+1):(2*K+D)),c(rv,(2*K+1):(2*K+D))] - 
      b0%*%S[-c(rv,(2*K+1):(2*K+D)),c(rv,(2*K+1):(2*K+D))]
    ## D+1 by N matrix of conditional mean
    m0<- b0%*% t(cbind(U,V[,-r]))
    
    ## block matrix of the conditional variance matrix
    Su = matrix(v0[1,1], nrow=1, ncol=1)
    Stheta = matrix(v0[(1+1):(1+D),(1+1):(1+D) ], nrow=D, ncol=D)
    Sutheta =matrix(v0[(1+1):(1+D),1], nrow = D, ncol = 1)
    
    ## inverse of the block matrix
    
    ivTheta <- solve(Stheta - Sutheta %*% solve(Su) %*% t(Sutheta))
    invUTheta <- (-1)*solve(Stheta - Sutheta %*% solve(Su) %*% t(Sutheta)) %*% Sutheta %*% solve(Su)
    invThetaU <- (-1)* solve( Su - t(Sutheta) %*% solve(Stheta) %*% Sutheta) %*% t(Sutheta) %*% solve(Stheta)
    ivU <- solve(Su - t(Sutheta) %*% solve(Stheta) %*% Sutheta)
    
    
    invSu <- (solve(v0) %*% m0)[1,]


    ssu<-max(sum(ur^2),1e-6)
    a<- (g^2+d^2)*ssu+c(ivU) ; c<- -2*g*d/(a^2+a*2*g*d* ssu)
    tEsu<-t(Es)%*%ur
    n0<-(- t(0.5*invThetaU %*% t(Theta)) - t(0.5* t(invUTheta) %*% t(Theta)) + invSu)
    m1<- tEsu/a + c*ur*sum((tEsu+n0)*ur)  + n0/a  
    #Vh<-sqrt(1/a)*diag(nrow(E))+(ur%*%t(ur))*(sqrt(1/a+ssu*c)-sqrt(1/a))/ssu
    ah<-sqrt(1/a) ; bh<-(sqrt(1/a+ ssu*c)- sqrt(1/a) )/ssu ; e<-rnorm(nrow(E)) 
    V[,r]<- m1 + ah*e + bh*ur*sum(ur*e) 
    ###
  }

list(U=U,V=V)
}
