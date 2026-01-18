library(MASS)
library(boot)
library(latentnet)
library(lvm4net)
library(amen)
library(amen)
library(pROC)

set.seed(18)

sourceEntireFolder <- function(folderName, verbose=FALSE, showWarnings=TRUE) {
  files <- list.files(folderName, full.names=TRUE)
  
  # Grab only R files
  files <- files[ grepl("\\.[rR]$", files) ]
  
  if (!length(files) && showWarnings)
    warning("No R files in ", folderName)
  
  for (f in files) {
    if (verbose)
      cat("sourcing: ", f, "\n")
    ## TODO:  add caught whether error or not and return that
    try(source(f, local=FALSE, echo=FALSE), silent=!verbose)
  }
  return(invisible(NULL))
}

## path to code
sourceEntireFolder("/Users/selena/Library/CloudStorage/OneDrive-IndianaUniversity/old_projects/dissertation/JNIRT_code/1223", verbose=FALSE, showWarnings=TRUE) 


#path to data

setwd("/Users/selena/Library/CloudStorage/OneDrive-IndianaUniversity/old_projects/dissertation/data")


# Y is the item responses
Y

# X is the network
X=networks

N=nrow(X)
M=ncol(Y)

## just the network
b=lvnm(X, family_network="bin", K=2, model = "UV",
       rvar = TRUE , cvar = TRUE, dcor = TRUE, 
       seed = 1, nscan = 2, burn = 1, odens = 1,
       print = TRUE, gof=TRUE, 
       prior=list())


## just the attributes
c=lvirt(Y, family_responses ="bin", D=1, 
       seed = 1, nscan = 2, burn = 1, odens = 1,
       print = TRUE, gof=TRUE, 
       prior=list())




indices=matrix(sample(1:nrow(X),10, replace = FALSE), nrow=2)
indices_irt<-matrix(c(sample(1:nrow(X),5, replace = FALSE),
                      sample(1:ncol(Y),5, replace = FALSE)), nrow=2, byrow = TRUE)

## joint network and attributes
a=jnirt(X=X, Y=Y,family_network="bin",family_responses="bin", K=2,D=1, model = "UV",
        rvar = FALSE , cvar = FALSE, dcor = FALSE, 
        seed = 1, nscan = 2, burn = 0, odens = 1,indices = indices, indices_irt = indices_irt,
        print = TRUE, gof=TRUE, 
        prior=list())



