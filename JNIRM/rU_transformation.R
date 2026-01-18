#' Procrustes transformation
#' 
#' @usage rS_transformation(S,S_target, D, K) 
#' @param S (D+K) X (D+K) current value of S
#' @param S_target (D+K) X (D+K) target value of transformation
#' @param D number of dimensions in the item responses
#' @param K number of dimensions in the social network
#' @author Selena Wang
#' @export rS_transformation
#'
rU_transformation<-function(U,U_target) 
{
  
  tmp =Procrustes(U, U_target,
                  translate = FALSE,
                  dilate = FALSE,
                  sumsq = FALSE)
  
  list("U"=tmp$X.new, "R"=tmp$R)
  
  
}
