#' @title Linear Correlation
#' @description This function computed the linear correlation between two vectors or a correlation matrix for an input matrix.
#' 
#' The following methods to compute linear correlations are implemented in this function:
#'  
#' @param x a numeric \code{vector}, \code{matrix}, or \code{data.frame}.
#' @param y a numeric \code{vector} that should be correlated with \code{x}.
#' @param method the method to compute the linear correlation between \code{x} and \code{y}.
#' @param test.na a boolean value indicating whether input data should be checked for \code{NA} values.
#' @param epsilon currently not used by any correlation method.
#' @param num.threads currently not used by any correlation method.
#' @author Hajk-Georg Drost
#' @details
#'  
#'    \itemize{
#'   \item \code{method = "pearson"} : Pearson's correlation coefficient (centred).
#'   \item \code{method = "pearson2"} : Pearson's uncentred correlation coefficient.
#'   \item \code{method = "sq_pearson"} . Squared Pearson's correlation coefficient.
#'   \item \code{method = "kendall"} : Kendall's correlation coefficient.
#'   \item \code{method = "spearman"} : Spearman's correlation coefficient.
#'   } 
#'   
#'  Further Details:
#'   
#'  \itemize{
#'  \item \emph{Pearson's correlation coefficient (centred)} : 
#'  } 
#' @export 
lin.cor <- function(x, y = NULL, method = "pearson", test.na = FALSE, epsilon = 0.00001, num.threads = NULL){
        
        if(is.null(y)){
                if(!is.matrix(x) && !is.data.frame(x))
                   stop("x should be either a data.frame or matrix object.")
                   
                x <- as.matrix(x)
                cor.coef <- matrix(NA_real_,ncol(x),ncol(x))
        } else {
                if((!is.vector(x)) && (!is.vector(y)))
                        stop("x and y should be vectors.")
                
                cor.coef <- vector("numeric",1)
        }
        
        if(method == "pearson"){
                
                if(inherits(x, "matrix")){
                        cor.coef <- pairwise.cor(x, pearson_corr_centred, test.na)
                } else if ((is.vector(x)) && (is.vector(y))){
                        cor.coef <- pearson_corr_centred(x, y, test.na)
                }
        }
        
        if(method == "pearson2"){
                
                if(inherits(x, "matrix")){
                        cor.coef <- pairwise.cor(x, pearson_corr_uncentred, test.na)
                } else if ((is.vector(x)) && (is.vector(y))){
                        cor.coef <- pearson_corr_uncentred(x, y, test.na)
                }
        }
        
        if(method == "sq_pearson"){
                
                if(inherits(x, "matrix")){
                        cor.coef <- pairwise.cor(x, squared_pearson_corr, test.na)
                } else if ((is.vector(x)) && (is.vector(y))){
                        cor.coef <- squared_pearson_corr(x, y, test.na)
                }
        }
        
        if(inherits(cor.coef, "matrix")){
                colnames(cor.coef) <- paste0("vec.",1:ncol(cor.coef))
                rownames(cor.coef) <- paste0("vec.",1:ncol(cor.coef))       
        } else if (is.vector(cor.coef)){
                names(cor.coef) <- method
        }
        
        return (cor.coef)
}

# apply a correlation function to all pairs of columns of x
pairwise.cor <- function(x, cor.fun, test.na){
        
        cor.mat <- matrix(NA_real_, ncol(x), ncol(x))
        
        for(i in seq_len(ncol(x))){
                for(j in seq_len(i)){
                        cor.mat[i, j] <- cor.mat[j, i] <- cor.fun(x[ , i], x[ , j], test.na)
                }
        }
        
        return (cor.mat)
}
