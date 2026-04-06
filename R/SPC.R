#********************************************************************
#' @title Fast Spherical Principal Components
#********************************************************************
#' @description Computes the Spherical Principal Components procedure of Locantore et al. (1999) using a fast and iterative algorithm that is based on an alternating least squares (ALS) procedure (see e.g. Gabriel and Zamir, 1979; Cevallos-Valdiviezo and Van Aelst, 2019). The ALS procedure has been coded in C++ to make the algorithm even faster.
#********************************************************************

#' @param x An (n x p) data matrix with observations in the rows and variables in the columns.
#' @param q dimension of the subspace. It must be less than or equal to the dimension of the data p.
#' @param Npc number of iterations in the alternating least squares procedure that updates A, B and mu in each iteration of the algorithm. Extensive experiments have shown that it suffices to use 3 iterations (default) to obtain stable results. See Details.
#' @param tol convergence criterion. The algorithm stops when successive changes of the objective function from one iteration to the next are less than or equal to \code{tol}. Default is 1e-06.

#' @return
#' \item{B}{(p x q) matrix containing the spherical principal components (SPC) estimates for the first q loadings.}
#' \item{mu}{p-dimensional vector containing the SPC-estimate for the location.}

#'@examples 
#' \dontrun{
#'library(rrcov)
#'data(octane)
#'q <- 2 # subspace dimension
#'fit <- SPC(x=myOctane.data, q=q)
#'fit$B # B estimate
#'}

#' @references
#' \itemize{
#' \item{Cevallos-Valdiviezo, H., & Van Aelst, S. (2019). Fast computation of robust subspace estimators. Computational Statistics & Data Analysis, 134, 171-185.}
#' \item{Locantore, N., Marron, J. S., Simpson, D. G., Tripoli, N., Zhang, J. T., Cohen, K. L., ... & Aguilera, A. M. (1999). Robust principal component analysis for functional data. Test, 8(1), 1-73.}
#' }

#' @details This fast algorithm for the Spherical Principal Components procedure uses an alternating least squares (ALS) procedure to compute classical PCA on the data projected onto a unit sphere. The ALS procedure calculates the classical q-dimensional subspace of the projected data without performing singular value decomposition of their classical covariance matrix, and has the advantage that it only requires operations with q-dimensional vectors and matrices in the iterative updating of the estimates. Hence, this algorithm for SPC can be computed faster than the PcaLocantore implementation in the rrcov package, specially for high-dimensional data. In fact, it suffices to iterate the ALS procedure only a few times (e.g. 3 times) to obtain close approximations to the first eigenvectors of the classical covariance matrix.
#' This implementation uses the q-dimensional canonical basis to initialize B.

#' @import Rcpp
#' @import RcppArmadillo
#' @import robustbase
#' @import pcaPP

#' @export
SPC <- function(x, q, Npc=3 ,tol=1e-6 , na.action=match.fun(getOption("na.action"))){
  
  x<-data.matrix(x) # NUEVO!
  
  if(anyNA(x)){
    if(missing(na.action)){
      naa <- getOption("na.action")
      if (is.null(naa)){
        na.action <- na.fail
        x <- na.action(x)
      }
      else if (is.character(naa)){
        na.action <- match.fun(na.action)
        x <- na.action(x)
      } 
    } else if(is.null(na.action)){ 
      na.action <- na.pass
      x <- na.action(x)
      
    } else {
      valid_actions <- list(na.fail, na.omit, na.exclude, na.pass)
      
      if (any(vapply(valid_actions, identical, logical(1), na.action))) {
        x <- na.action(x)
        
      }
      else {
        stop("Invalid na.action specified. Valid values are 'na.fail', 'na.omit', 'na.exclude', or 'na.pass'.")
        
      }
    }
  }
  
  #Npc número de interaciones
  
  q=ifelse(q<=p,q,p-1) # NUEVO!
  if(q>p) warning('The subspace dimension q is greater than p. We have set the value of q to p-1.') # NUEVO!
  
  p <- ncol(x) #número de dimensiones data original
  Z <- scale( x , center= l1median(x), scale=FALSE)#escala las columna para aplicar el pca.
  U <- (1/sqrt( apply(Z^2, 1, sum))) * Z #esfera unitaria.
  
  # Classical PCA on data projected onto the unit sphere
  b <- rbind(diag(q),matrix(0,nrow=p-q,ncol=q))
  mu <- apply(U, 2, mean) #media de dos columnas.
  SPCA.output=findpcs0(x=U, B=b, mu=mu, Npc=Npc, tol=tol)#calcula las iteraciones hasta llegar a la convergencia de b
  b=SPCA.output$Bmat
  
  res<-list(B=b, mu=mu , na.action=na.action)
  class(res) <- "SPC"
  return(res)
}

# b es la matriz de estimación PCA esférico para las primeras q cargas

