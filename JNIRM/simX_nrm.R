#' Simulate a normal relational matrix
#' 
#' Simulates a normal relational matrix
#' 
#' 
#' @usage simX_nrm(EX, rho, s2)
#' @param EX square matrix giving the expected value of the relational matrix
#' @param rho dyadic correlation
#' @param s2 dyadic variance
#' @return a square matrix
#' @author Selena Wang
#' @export simX_nrm
simX_nrm <-
function(EX,rho,s2) 
{
  XS<-simZ(EX,rho,s2) 
  diag(XS)<-NA 
  XS
}
