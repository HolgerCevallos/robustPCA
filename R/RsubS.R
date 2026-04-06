#' @title Random algorithm for the robust subspace S-estimator (RsubS)
#' @description Computes the subspace S-estimator of Maronna (2005) using the RsubS algorithm described in Cevallos-Valdiviezo and Van Aelst (2019) which is an adaptation of the original algorithm of Maronna (2005). Unlike the algorithm of Maronna (2005), the RsubS algorithm directly estimates principal directions of the subspace without the need to calculate and decompose a covariance matrix. The RsubS algorithm starts by generating random orthogonal matrices for B which are then improved iteratively by computing an iteratively reweighted least squares (IRLS) procedure in each iteration of the algorithm. Next, the best candidates are retained and iterated further until convergence. Finally, we keep the best solution as the final estimate. The IRLS procedure has been coded in C++ to make the algorithm even faster.

#' @param x An (n x p) data matrix with observations in the rows and variables in the columns.
#' @param q dimension of the subspace. It must be less than or equal to the dimension of the data p. 
#' @param Ncand number of random orthogonal matrices used for initial estimates of the loadings B. Defaults to 50.
#' @param seed seed for the initial random generation of B.
#' @param Nkeep number of best solutions to keep from the Ncand initial random candidates which will then be iterated further until convergence to find the final solution. Defaults to 10.
#' @param N1 number of iterations to improve the location mu and the scores A, while keeping the initial loadings B fixed, for each of the Ncand candidates. Defaults to 3 as recommended by Maronna (2005).
#' @param N2 number of iterations to improve the scores A, the location mu and the initial loadings B for each of the Ncand candidates. Defaults to 2 as recommended by Maronna (2005).
#' @param N2bis number of iterations to further improve the estimates of A, B and mu corresponding to each of the best Nkeep solutions. Defaults to 10 as recommended by Maronna (2005).
#' @param Npc number of iterations in the IRLS procedure that updates A, B and mu in each iteration of the algorithm. Extensive experiments have shown that it suffices to use 3 iterations (default) to obtain stable results. See Details.
#' @param tol convergence criterion. The algorithm stops when successive changes of the objective function from one iteration to the next are less than or equal to \code{tol}. Default is 1e-06.
#' @param tuning.rho tuning constant of the Tukey bisquare rho function. Default value is 3. See Details.
#' @param delta delta constant of the right-hand side of the M-scale equation. Default value is 0.24.
#' @param mu.start optional p-dimensional vector to be used as starting value for the location. See details.
#' @param B.choice optional (p x q) matrix for the first q loadings. If the user provides the loadings b, the algorithm will only improve the corresponding estimates of the scores a and of the location mu. If a non-orthogonal matrix is provided, this function will first orthogonalize the provided loadings matrix before running the algorithm.

#' @return
#' \item{B}{(p x q) matrix containing the orthogonalized S-estimate for the first q loadings.}
#' \item{B.raw}{(p x q) matrix containing the raw S-estimate for the first q loadings.}
#' \item{mu}{p-dimensional vector containing the S-estimate for the location.}
#' \item{best.obj}{objective function value \eqn{\hat{\sigma}_{RsubS}(d(B.RsubS.raw,mu.RsubS))} corresponding to the final solution of the algorithm.}
#' \item{weights}{n-dimensional vector of weights upon which the final subspace S-estimates were obtained.}
#' \item{best.cand}{index for the starting value giving the final solution at the end of the algorithm.}

#'@examples 
#' \dontrun{
#'# An example using the Octane data.
#'library(rrcov)
#'data(octane)
#'q <- 2 # subspace dimension
#'fit <- RsubS(x=myOctane.data, q=q, tuning.rho=1.54764, delta=0.5)
#'fit$B.raw # raw B estimate
#'fit$B # orthogonalized B estimate
#'}

#' @references
#' \itemize{
#' \item{Cevallos-Valdiviezo, H., & Van Aelst, S. (2019). Fast computation of robust subspace estimators. Computational Statistics & Data Analysis, 134, 171-185.}
#' \item{Maronna, R. (2005). Principal components and orthogonal regression based on robust scales. Technometrics, 47(3), 264-273.}
#' }

#' @seealso S-L subspace estimator Cevallos-Valdiviezo and Van Aelst (2019) \code{\link{DsubS}}, Maronna(2005) \code{\link{SM}}.

#' @details The subspace S-estimator, as introduced by Maronna (2005), robustly estimates the best q-dimensional subspace by minimizing the M-scale of the Euclidean distances of the residuals. This function computes the subspace S-estimator using the RsubS algorithm described in Cevallos-Valdiviezo and Van Aelst (2019). Just as the original S-M algorithm of Maronna (2005), RsubS generates random orthogonal matrices as starting values for the loadings B. This is a standard approach for many algorithms for robust estimators that aims to find the global minimum of the objective function. However, it is known that in high-dimensional settings a large number of random starting values may be needed to obtain a stable robust solution. For that reason, the S-M and the RsubS algorithms are not recommended for high-dimensional data. 
#' Unlike the algorithm of Maronna (2005), the RsubS algorithm directly estimates the first q directions of the subspace without the need to calculate, store and decompose a covariance matrix. For that, RsubS uses an iterative reweighted least squares (IRLS) procedure to update solutions of the scores A, the loadings B and the location mu, in each iteration of the algorithm. The IRLS procedure makes use of the estimating equations of the estimator, which involve operations with q-dimensional vectors and matrices. Moreover, it suffices to iterate the IRLS procedure only a few times (e.g. 3 times) to obtain close approximations to the first eigenvectors of the needed (weighted) covariance matrix. Hence, the RsubLTS algorithm can be computed faster than the original algorithm of Maronna. Both algorithms yield however similar performances if the same starting values and settings for the tuning parameters are used, as have been confirmed by extensive experiments.
#' This implementation of RsubS generates the initial random orthogonal matrices B by the method of Stewart (1980), which consists of orthogonalizing a matrix of normal random numbers. Moreover, if the user does not provide a starting value mu.start for the location, this function uses the spatial median as starting value which is orthogonal equivariant. 
#' As in Maronna (2005), the rho function of the M-scale was chosen as the Tukey bisquare function with tuning constant tuning.rho. The parameter delta is the constant of the right-hand side of the M-scale equation. 
#' We therefore recommend to use this implementation to estimate the best q-dimensional subspace in the presence of outlying observations in problems with low dimensions (e.g. p<500). For higher dimensions, we recommend to use the fast and robust deterministic algorithms of Cevallos-Valdiviezo and Van Aelst (2019). Finally, this function outputs the raw final B estimate obtained at the end of the algorithm as well as a orthogonalized version of it. 

#' @import Rcpp
#' @import RcppArmadillo
#' @import pcaPP
#' @import stats

#' @export

RsubS <- function(x, q, tuning.rho=3, delta=0.24, 
                  Nstart=50, Nkeep=10, 
                  scale=TRUE,
                  maxit1=3, maxit2=2, maxit2bis=10, maxitIRLS=3, tol=1e-6, 
                  seed=191, B.choice=NULL, mu.start=NULL, 
                  na.action=match.fun(getOption("na.action"))){
  
  #************************************************************************
  #You need to install the "pcaPP" and "robustbase" package
  #library(pcaPP)
  #library(robustbase)
  #************************************************************************
  # if(is.null(mu.start)){ # NUEVO!
  #   mui <- l1median(x) 
  # }else{
  #   N1 <- 0
  #   mui <- mu.start
  # }
  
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
    }else if(is.null(na.action)){ 
      na.action <- na.pass
      x <- na.action(x)
    }else{
      valid_actions <- list(na.fail, na.omit, na.exclude, na.pass)
      if(any(vapply(valid_actions, identical, logical(1), na.action))){
        x <- na.action(x)
      }else{
        stop("Invalid na.action specified. Valid values are 'na.fail', 'na.omit', 'na.exclude', or 'na.pass'.")
      }
    }
  }
  
  n<-dim(x)[1]
  p<-dim(x)[2]
  
  if(q>p){ # NUEVO!
    q <- p-1 
    warning('The subspace dimension q is greater than p. The value of q has been set to p-1.') 
  }
  
  ##################################################
  # Computing scale for standardization
  ##################################################
  
  # Qnscales=apply(x,2,Qn) # NUEVO!
  
  # Compute scales of the variables if requested
  if (is.logical(scale)){
    if (!scale) scale.x <- rep(1, p) # vector("numeric", d) + 1
    if (scale){
      scale.x <- apply(x,2,Qn) # NUEVO!
    }
  }else if(is.function(scale)){
    scale.x <- apply(X, 2, FUN = scale, na.rm = TRUE)
  }else if(is.null(scale)){
    scale.x <- rep(1, p)
  }else if(is.vector(scale)&&length(scale)==p&&is.numeric(scale)){
    scale.x <- scale
  }else{
    stop("'scale' must be logical, a function, numeric vector of length p, or NULL")
  }   
  
  # if (any(scale.x<1e-10)){
  #   small.scales.vars <- colnames(x)[which(scale.x < 1e-10)] 
  #   warning("The following variables have a scale too close to zero: ", 
  #           paste(small.scales.vars, collapse = ", "))
  # }
  
  if (any(scale.x<0.001)){
    small.scales.vars <- colnames(x)[which(scale.x < 0.001)] 
    warning("The following variables have a scale too close to zero: ", 
            paste(small.scales.vars, collapse = ", "), 
            ". No scaling will be performed.")
    scale.x <- rep(1, p)
  }
  
  # Scale the variables
  x   <- x  / # NUEVO!
    matrix(scale.x,   nrow = nrow(x), ncol = ncol(x), byrow = TRUE)
  # x   <- sweep(x, 2, scale.x, "/")  # Note that scale.x is 1 when scale=F
  
  #####################################################
  
  if(is.null(mu.start)){
    mui <- pcaPP::l1median(x)
  }else{
    if(!is.vector(mu.start) | length(mu.start) != p | 
       !is.numeric(mu.start)){
      stop(paste('mu.start must be a numeric vector of length', p,'.')) # NUEVO!
    }else{
      maxit1 <- 0
      mui <- mu.start
    } 
  }
  
  if(is.null(B.choice)) # NUEVO!
  {
    
    keep_s<-rep(Inf,Nkeep)
    keep_mu<-matrix(0,p,Nkeep)
    keep_b<-matrix(0,p,Nkeep*q)
    
    for(i in 1:Nstart){
      
      # Random initialization of matrix B
        set.seed(seed+17*i)
        M <-matrix(rnorm(p*p),p,p)
        b <- svd(M)$u[,1:q]
      
      # Loop starting from this random B
      update=findmvspcs(x=x, B=b, mu=mui, s=0, cc=tuning.rho, delsca=delta, 
                        N1=maxit1, N2=maxit2, Npc=maxitIRLS, tol=tol, 
                        fixed=FALSE)  
      b=update$Bmat
      mu=update$mu
      s=update$scale
      
      # Storage of the Nkeep b and mu with the lowest values of s
      if(s<max(keep_s)){
        # index<-which(keep_s==max(keep_s))[1] # NUEVO!
        index<-which.max(keep_s) # NUEVO!
        # keep_cand[index] <- i # NUEVO!
        keep_s[index]<- s
        keep_mu[,index]<- mu
        index_inf <- (index-1)*q+1
        index_sup <- index*q
        keep_b[,index_inf:index_sup] <- b
      }
    } # End of loop over all Nstart random starting values
    
    opt_s<-Inf
    
    
    # Improvement of the best Nkeep starting values
    
    for(i in 1:Nkeep){
      mu <- as.vector(keep_mu[,i])
      b <- keep_b[,((i-1)*q+1):(i*q)]
      s <- keep_s[i]

      update=findmvspcs(x=x, B=b, mu=mu, s=s, cc=tuning.rho, delsca=delta, N1=0, N2=maxit2bis, Npc=maxitIRLS, tol=tol, 
                        fixed=FALSE)  
      b=update$Borthomat # NUEVO!
      b.raw=update$Bmat # NUEVO!
      mu=update$mu
      s=update$scale
      # ws<-update$weights # NUEVO!
      # ws<-update$weightst # NUEVO!
      #wst<-update$weightst
      # ws = ws[update$index] <-1
      scores=update$Amat
      
      # Storage of b and mu with the lowest value of s
      if(s<opt_s){
        # opt_cand <- i # NUEVO!
        opt_s <- s
        opt_mu <- mu
        opt_b <- b
        opt_b_raw <- b.raw # NUEVO!
        # opt_weight <- ws
        #opt_weightst <- wst
        opt_scores <- scores
      }
    } # End of loop over the best Nkeep candidates
  }else{
    if(!is.matrix(B.choice) | nrow(B.choice)!= p | 
       ncol(B.choice) != q | !is.numeric(B.choice)){
      stop(paste('B.choice must be a numeric matrix of size', p,'times', q,'.') ) # NUEVO!
    }else{ # NUEVO!
      # Nstart <- 1
      # Nkeep <- 1
      b <- qr.Q(qr(B.choice)) # NUEVO!
      
      update=findmvspcs(x=x, B=b, mu=mui, s=0, cc=tuning.rho, delsca=delta, 
                        N1=maxit1, N2=maxit2, Npc=maxitIRLS, tol=tol, 
                        fixed=TRUE)  
      b=update$Bmat
      mu=update$mu
      s=update$scale
      
      update=findmvspcs(x=x, B=b, mu=mu, s=s, cc=tuning.rho, delsca=delta, N1=0, N2=maxit2bis, Npc=maxitIRLS, tol=tol, 
                        fixed=TRUE)  
      b=update$Borthomat # NUEVO!
      b.raw=update$Bmat # NUEVO!
      mu=update$mu
      s=update$scale
      # ws<-update$weights # NUEVO!
      # ws<-update$weightst # NUEVO!
      #wst<-update$weightst
      # ws = ws[update$index] <-1
      scores=update$Amat
      
      # Storage of b and mu with the lowest value of s
        opt_s <- s
        opt_mu <- mu
        opt_b <- b
        opt_b_raw <- b.raw # NUEVO!
        # opt_weight <- ws
        #opt_weightst <- wst
        opt_scores <- scores
    }
  } # NUEVO! 
  
  # Results
  res<-list(B.raw=opt_b_raw, B=opt_b, mu=as.vector(opt_mu), 
            q=q, crit=opt_s, 
            X=x, n=n, scores=opt_scores, scale.x=scale.x,
            tuning.rho=tuning.rho, delta=delta,
            na.action=na.action) # NUEVO!
            # , #wst=opt_weightst, best.cand=keep_cand[opt_cand])
  class(res) <- "RsubS"
  return(res)
}