#' Procrustes transformation
#' 
#' @usage rS_transformation(S,S_target, D, K) 
#' @param S (D+K) X (D+K) current value of S
#' @param S_target (D+K) X (D+K) target value of transformation
#' @author Selena Wang
#' @export rS_transformation
#'
rS_transformation<-function(S,S_target) 
{

  tmp =Procrustes(S, S_target,
                    translate = FALSE,
                    dilate = FALSE,
                    sumsq = FALSE)$X.new

  list("Su" = tmp)
  
}


