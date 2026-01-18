#' Simulate a normal item response matrix
#' 
#' Simulates a normal item response matrix
#' 
#' 
#' @usage simY_nrm(EY, s1)
#' @param EY square matrix giving the expected value of the item response matrix
#' @param s1 variance
#' @return a N by M matrix
#' @author Selena Wang
#' @export simY_nrm
simY_nrm <-
function(EY,s1) 
{
  YS<-simH(EY,s1) 
  YS
}
