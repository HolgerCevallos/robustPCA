#' The 'robustPCA' package.
#'
#' @title Robust methods and algorithms for Principal Component Analysis
#'
#' @description This package implements robust methods and algorithms for Principal Component Analysis. These robust PCA methods were compared empirically in the paper of Cevallos-Valdiviezo and Van Aelst published in 2019 in Computational Statistics and Data Analysis.
#'
#' @docType package
#' @name robustPCA-package
#' @aliases robustPCA
#' @useDynLib robustPCA, .registration = TRUE
#' @import Rcpp
#' @import pcaPP
#' @import RcppArmadillo
#' @import robustbase
#'
#' @references
#' \itemize{
#' \item{Cevallos-Valdiviezo, H., & Van Aelst, S. (2019). Fast computation of robust subspace estimators. Computational Statistics & Data Analysis, 134, 171-185.}
#' \item{Croux, C., & Ruiz-Gazen, A. (1996). A fast algorithm for robust principal components based on projection pursuit. In Compstat (pp. 211-216). Physica-Verlag HD.}
#' \item{Locantore, N., Marron, J. S., Simpson, D. G., Tripoli, N., Zhang, J. T., Cohen, K. L., ... & Aguilera, A. M. (1999). Robust principal component analysis for functional data. Test, 8(1), 1-73.}
#' \item{Maronna, R. (2005). Principal components and orthogonal regression based on robust scales. Technometrics, 47(3), 264-273.}
#'}
#'
NULL