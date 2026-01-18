#' @title Assess the fit of the latent variable model when the data is binary using cross validation
#'
#' @description assess the out-of-sample fit of the model using ROC curves and auc values
#'
#' @param model a model returned by the jnirt, lvnm or lvirt function
#' @param fold number of folds for the K-fold cross validation
#' @param Iter number of iterations for the cross validation
#'
#' @return list containing:
#'  \itemize{
#'  \item \code{aucs} a list of the area under the curve
#'  }
#'
#' @export
#'
#' @examples



cv_Auc_leaveoneout_network<-function(model, K=NULL, D=NULL){
 
  if (!is.null(model$family_network) & is.null(model$family_responses)){
    X=model$X
    auc = matrix(NA, nrow = 1, ncol = nrow(model$X))
    colnames(auc)=paste("iter",seq(1,nrow(model$X)),sep="")
    rownames(auc)=c("network")
    
    for (n in 1:nrow(model$X)){
      
      X.t = leaveoneout_network(X)[[n]]
      
      if((sd(c(X.t$test), na.rm = TRUE) !=0)){
  
        
        tmp<-lvnm(X=X.t$training, family_network=model$family_network,indices =model$input$indices,
                   K=K, model = model$input$model,independent = model$input$independent,
                   rvar = model$input$rvar , cvar = model$input$cvar, dcor = model$input$dcor, 
                   seed = 1, nscan = model$input$nscan, burn = model$input$burn, odens = model$input$odens,
                   print = FALSE, gof=FALSE, 
                   prior=model$input$prior)
        
        a=roc(c(X.t$test),c(tmp$EZ),auc.polygon=FALSE, grid=FALSE,
              ylab="true positive rate",xlab="false positive rate",xlim=c(1,0),plot=TRUE,auc=TRUE,main=NULL, font.axis = 2,bty="n", cex.axis =1.2,ann=FALSE,  col="black",legacy.axes = TRUE, lwd=5)
        
        
        auc[1,n] = a$auc
        #auc[2,n] = NA
      }
      

 
    }
  }
    
  
 
  
  auc

}

