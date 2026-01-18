#' Goodness of fit statistics for item responses
#' 
#' Goodness of fit statistics 
#' 
#' 
#' @usage gofstats_responses(Y)
#' @param Y an item response matrix
#' @return a vector of gof statistics
#' @author Selena Wang
#' @examples
#' 
#' 
#' 
#' @export gofstats_responses
gofstats_responses<-function(Y)
{
  colmean<- colMeans(Y,na.rm=TRUE) 
  M=length(colmean)
  


  gof<-c(colmean) 

  gof[is.na(gof)]<-0 

  names(gof)<-c(paste("colmean_responses",seq(1,M),sep=""))
  gof
}




