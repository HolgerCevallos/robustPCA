#' @title Standard algorithm for the robust subspace LTS-estimator (S-L)
#' @description  Computes the subspace LTS-estimator using the standard S-L algorithm of Maronna (2005).

#' @param X An (n x p) data matrix with observations in the rows and variables in the columns.
#' @param q dimension of the subspace. It must be less than or equal to the dimension of the data p.
#' @param alpha trimming fraction used to compute the subspace LTS-estimator. Default is 0.5.
#' @param seed seed for the initial random generation of B.
#' @param Nstart number of random orthogonal matrices used for initial estimates of the \eqn{((p-q) x p)} matrix B. Defaults to 50.
#' @param Nkeep number of best solutions to keep from the Nstart initial random candidates which will then be iterated further until convergence to find the final solution. Defaults to 10.
#' @param maxit1 number of iterations to improve the (p - q)-dimensional vector a while keeping the initial B fixed for each of the Nstart candidates. Defaults to 3 as recommended by Maronna (2005).
#' @param maxit2 number of iterations to improve the vector a and the initial B for each of the Nstart candidates. Defaults to 2 as recommended by Maronna (2005).
#' @param maxit2bis number of iterations to further improve the estimates of a and B corresponding to each of the Nkeep best solutions. Defaults to 10 as recommended by Maronna (2005).
#' @param tol convergence criterion. The algorithm stops when successive changes of the objective function from one iteration to the next are less than or equal to \code{tol}. Default is 1e-06.
#' @param B.oc.choice optional \eqn{((p-q) x p)} matrix for B. If the user provides B, the algorithm will only improve the corresponding estimate of a. If a non-orthogonal matrix is provided, this function will first orthogonalize the provided matrix before running the algorithm.
#' 

#' @return
#' \item{C}{Weighted covariance matrix whose spectral decomposition gives the final estimate of B (i.e. the eigenvectors corresponding to the p-q smallest eigenvalues of C).}
#' \item{B}{\eqn{((p-q) x p)} matrix containing in the rows LTS-estimates for the last (p-q) principal components. Note that the rows of B are orthogonal.}
#' \item{a}{(p - q)-dimensional vector defining the subspace LTS-estimate via the equation Bx=a.}
#' \item{best.obj}{objective function value \eqn{\hat{\sigma}_{SL}(d(B.SL,a.SL))} corresponding to the final solution of the algorithm.}
#' \item{weights}{n-dimensional vector of (0-1) weights upon which the final subspace LTS-estimates were obtained. Observations with weight 1 are used to obtain the final robust estimates and could thus be identified as regular, while observations with weight 0 are not used and could thus be identified as potential outliers.}
#' \item{best.cand}{index for the starting value giving the final solution at the end of the algorithm.}

#'@examples 
#' \dontrun{
#'library(rrcov)
#'data(octane)
#'q <- 2 # subspace dimension
#'fit <- SL(X=myOctane.data, q=q, alpha=0.5)
#'fit$B # B estimate
#'}

#' @references
#' Maronna, R. (2005). Principal components and orthogonal regression based on robust scales. Technometrics, 47(3), 264-273.

#' @seealso S-L subspace estimator Cevallos-Valdiviezo and Van Aelst (2019) \code{\link{RsubLTS}}, \code{\link{DsubLTS}}.

#' @details The subspace LTS-estimator, as introduced by Maronna (2005), robustly estimates the best q-dimensional subspace by minimizing the LTS-scale of the Euclidean distances of the residuals. This function computes the subspace LTS-estimator using the S-L algorithm of Maronna (2005). Maronna characterizes a low-dimensional linear subspace by an equation Bx=a. His algorithm can be summarized by the following steps. First, Nstart random orthogonal matrices for B are generated to initialize the algorithm. The corresponding estimate of a is then improved for maxit1 iterations, while keeping the initial B fixed. In the next step, both the initial B and a are improved for maxit2 iterations. In each iteration of the algorithm the weights of the observations corresponding to the current solution are updated. Based on the updated weights, a new solution for B is obtained by calculating the smallest p − q eigenvectors of a weighted covariance matrix. The Nkeep best solutions are then selected and these are iterated further until convergence with a maximum of maxit2bis iterations. Finally, the estimates of B and a that reaches the smallest value of the objective function are then the final solutions of the algorithm.
#' This implementation of the S-L algorithm generates the initial random orthogonal matrices B by the method of Stewart (1980), which consists of orthogonalizing a matrix of normal random numbers. Moreover, this function uses the coordinatewise median of the scores Bx as starting value for a. 
#' For high-dimensional data, this algorithm may be slow or it may be even unfeasible to compute the robust subspace solution due to the implied computation and decomposition of a covariance matrix in the algorithm. 

#' @import stats

#' @export

SL<-function(x, q, alpha=0.5,
             Nstart=50, Nkeep=10, 
             scale=TRUE,
             maxit1=3, maxit2=2, maxit2bis=10,
             tol=1e-6, 
             seed=191, B.oc.choice=NULL, a.start=NULL,
             na.action=match.fun(getOption("na.action"))){
  
  x<-data.matrix(x) # NUEVO!
  
  if(anyNA(x)){
    if(missing(na.action)){
      naa <- getOption("na.action")
      if (is.null(naa)){
        na.action <- na.fail
        x <- na.action(x)
      }else if (is.character(naa)){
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
  
  if(alpha<0 | alpha>0.5){ # NUEVO!
    stop('Allowed values for alpha (trimming fraction) are between 0 and 0.5.')
  }
  
  if(q>p){ # NUEVO!
    q <- p-1 
    warning('The subspace dimension q is greater than p. The value of q has been set to p-1.') 
  } 
  
  h<-n-floor(n*alpha)
  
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

  if(is.null(B.oc.choice)){ # NUEVO!
    
    keep_s<-rep(Inf,Nkeep) 
    keep_a<-matrix(0,p-q,Nkeep)
    keep_B<-matrix(0,p-q,Nkeep*p)
    
    if(is.null(a.start)){
      
      for(i in 1:Nstart){
        
        # Random initialization of matrix B
          set.seed(seed+17*i)
          M <-matrix(rnorm(p*p),p,p)
          B<-t(svd(M)$u[,(q+1):p])
        
        # Loop starting from this random B
        it<-1#;s0<-Inf;Delta<-1 # NUEVO!
        
        a <- apply(tcrossprod(B,x),1,median)
        
        while( it<=(maxit1+maxit2) ){   # while((it<=maxit1+maxit2) & (Delta>tol)){
          r<-apply((tcrossprod(B,x)-a)^2,2,sum)
          best <- order(r)[1:h] # NUEVO!
          s<-sqrt( sum(r[best]) / h ) # NUEVO!
          # s<-sqrt(sum(sort(r)[1:h]) / h) # NUEVO!
          # Delta<-1-s/s0;s0<-s # NUEVO!
          # w<-rep(0,n) # NUEVO!
          # w[order(r)[1:h]]<-1 # NUEVO!
          hsub <- x[best,] # NUEVO!
          mu<-colMeans(hsub)
          # mu<-apply(hsub,2,mean) # NUEVO!
            if(it>maxit1){
              C<-cov(hsub) # NUEVO!
              eigen.C<-eigen(C)
              B<-t(eigen.C$vectors[,(q+1):p])
            }
          # a<-as.vector(B%*%mu) # NUEVO!
          a<-drop(tcrossprod(mu,B)) # NUEVO!
          it<-it+1
        }
        
        # Storage of the Nkeep a and B with the lowest values of s
        if(s<max(keep_s)){
          # index<-which(keep_s==max(keep_s))[1] # NUEVO!
          index<-which.max(keep_s) # NUEVO!
          # keep_cand[index] <- i # NUEVO!
          keep_s[index]<-s 
          keep_a[,index]<-a
          index_inf<-(index-1)*p+1
          index_sup<-index*p
          keep_B[,index_inf:index_sup]<-B
        }
      } # End of loop over all Nstart random initializations
      
      opt_s<-Inf
      
      # Improvement of the best Nkeep starting values
      for(i in 1:Nkeep){
        
        it<-1;s0<-Inf;Delta<-1 # NUEVO!
        a<-as.vector(keep_a[,i])
        B<-keep_B[,((i-1)*p+1):(i*p)]
        while( (it<=maxit2bis) & (Delta>tol) ){
          r<-apply((tcrossprod(B,x)-a)^2,2,sum)
          best <- order(r)[1:h] # NUEVO!
          s<-sqrt( sum(r[best]) / h ) # NUEVO!
          # s<-sqrt(sum(sort(r)[1:h]) / h) # NUEVO!
          Delta<-1-s/s0;s0<-s
          # w<-rep(0,n) # NUEVO!
          # w[order(r)[1:h]]<-1 # NUEVO!
          hsub <- x[best,] # NUEVO!
          mu<-colMeans(hsub) # NUEVO!
          # mu<-apply(hsub,2,mean) # NUEVO!
            C<-cov(hsub) # NUEVO!
            eigen.C<-eigen(C)
            B<-t(eigen.C$vectors[,(q+1):p])
          # a<-as.vector(B%*%mu) # NUEVO!
          a<-drop(tcrossprod(mu,B)) # NUEVO!
          it<-it+1
        }
        
        # Storage of the optimal values
        if(s<opt_s){
          # opt_cand <- i # NUEVO!
          opt_s<-s
          opt_a<-a
          opt_mu<-mu
          opt_B<-B
          opt_C<-C
          opt_best <- best # NUEVO!
          # opt_weight<-w
          opt_loadings <- eigen.C$vectors # NUEVO!
          opt_eigenvalues <- eigen.C$values # NUEVO!
          # opt_u<-sum(eigen.C$values[(q+1):p])/sum(eigen.C$values)
        }
      } # End of loop over the best Nkeep candidates
    }else{
      
      if(!is.vector(a.start) | length(a.start) != (p-q) | 
         !is.numeric(a.start)){
        stop(paste('a.start must be a numeric vector of length', p-q,'.')) # NUEVO!
      }else{
        maxit1 <- 0
        
      for(i in 1:Nstart){
        
        # Random initialization of matrix B
          set.seed(seed+17*i)
          M <-matrix(rnorm(p*p),p,p)
          B<-t(svd(M)$u[,(q+1):p])
        
          a <- a.start
          
        # Loop starting from this random B
        it<-1#;s0<-Inf;Delta<-1 # NUEVO!
        
        while( it<=(maxit1+maxit2) ){   # while((it<=maxit1+maxit2) & (Delta>tol)){
          r<-apply((tcrossprod(B,x)-a)^2,2,sum)
          best <- order(r)[1:h] # NUEVO!
          s<-sqrt( sum(r[best]) / h ) # NUEVO!
          # s<-sum(sort(r)[1:h]) / h
          # Delta<-1-s/s0;s0<-s
          # w<-rep(0,n) # NUEVO!
          # w[order(r)[1:h]]<-1 # NUEVO!
          hsub <- x[best,] # NUEVO!
          mu<-colMeans(hsub) # NUEVO!
          # hsub <- X[as.logical(w),] # NUEVO!
          # mu<-apply(hsub,2,mean) # NUEVO!
            # if(it>maxit1){
              C<-cov(hsub) # NUEVO!
              eigen.C<-eigen(C)
              B<-t(eigen.C$vectors[,(q+1):p])
            # }
          # a<-as.vector(B%*%mu) # NUEVO!
          a<-drop(tcrossprod(mu,B)) # NUEVO!
          it<-it+1
        }
        
        # Storage of the Nkeep a and B with the lowest values of s
        if(s<max(keep_s)){
          # index<-which(keep_s==max(keep_s))[1]
          index<-which.max(keep_s) # NUEVO!
          # keep_cand[index] <- i # NUEVO!
          keep_s[index]<-s 
          keep_a[,index]<-a
          index_inf<-(index-1)*p+1
          index_sup<-index*p
          keep_B[,index_inf:index_sup]<-B
        }
      } # End of loop over all Nstart random initializations
      
      opt_s<-Inf
      
      # Improvement of the best Nkeep starting values
      for(i in 1:Nkeep){
        
        it<-1;s0<-Inf;Delta<-1
        a<-as.vector(keep_a[,i])
        B<-keep_B[,((i-1)*p+1):(i*p)]
        while( (it<=maxit2bis) & (Delta>tol) ){
          r<-apply((tcrossprod(B,x)-a)^2,2,sum)
          best <- order(r)[1:h] # NUEVO!
          s<-sqrt( sum(r[best]) / h ) # NUEVO!
          # s<-sum(sort(r)[1:h]) / h
          Delta<-1-s/s0;s0<-s
          # w<-rep(0,n) # NUEVO!
          # w[order(r)[1:h]]<-1 # NUEVO!
          hsub <- x[best,] # NUEVO!
          mu<-colMeans(hsub) # NUEVO!
          # hsub <- X[as.logical(w),] # NUEVO!
          # mu<-apply(hsub,2,mean) # NUEVO!
            C<-cov(hsub) # NUEVO!
            eigen.C<-eigen(C)
            B<-t(eigen.C$vectors[,(q+1):p])
          # a<-as.vector(B%*%mu) # NUEVO!
          a<-drop(tcrossprod(mu,B)) # NUEVO!
          it<-it+1
        }
        
        # Storage of the optimal values
        if(s<opt_s){
          # opt_cand <- i # NUEVO!
          opt_s<-s
          opt_a<-a
          opt_mu<-mu
          opt_B<-B
          opt_C<-C
          opt_best <- best # NUEVO!
          # opt_weight<-w
          opt_loadings <- eigen.C$vectors # NUEVO!
          opt_eigenvalues <- eigen.C$values # NUEVO!
          #opt_u<-sum(eigen.C$values[(q+1):p])/sum(eigen.C$values)
        }
      } # End of loop over the best Nkeep candidates
    }
  }
  }else{
    if(!is.matrix(B.oc.choice) | nrow(B.oc.choice)!= (p-q) | 
       ncol(B.oc.choice) != p | !is.numeric(B.oc.choice)){
      stop(paste('B.oc.choice must be a numeric matrix of size', (p-q),'times', p,'.') ) # NUEVO!
    }else{ # NUEVO!
      B <- t( qr.Q(qr(t(B.oc.choice))) ) # NUEVO!
      # b <- qr.Q(qr(B.oc.choice)) # NUEVO!
      
      warning("An estimate of B has been provided. Therefore, estimates of the covariance matrix, eigenvectors, and eigenvalues will not be computed.")
      
      if(is.null(a.start)){
        a <- apply(tcrossprod(B,x),1,median)
      }else{
        if(!is.vector(a.start) | length(a.start) != (p-q) | 
           !is.numeric(a.start)){
          stop(paste('a.start must be a numeric vector of length', p-q,'.')) # NUEVO!
        }else{
          a <- a.start
          maxit1 <- 0
        }
      }
      
      # Loop starting from this random B
      it<-1#;s0<-Inf;Delta<-1 # NUEVO!
      
      while( it<=(maxit1+maxit2) ){   # while((it<=maxit1+maxit2) & (Delta>tol)){
        r<-apply((tcrossprod(B,x)-a)^2,2,sum)
        best <- order(r)[1:h] # NUEVO!
        s<-sqrt( sum(r[best]) / h ) # NUEVO!
        # s<-sum(sort(r)[1:h]) / h
        # Delta<-1-s/s0;s0<-s
        # w<-rep(0,n) # NUEVO!
        # w[order(r)[1:h]]<-1 # NUEVO!
        hsub <- x[best,] # NUEVO!
        mu<-colMeans(hsub) # NUEVO!
        # hsub <- X[as.logical(w),] # NUEVO!
        # mu<-apply(hsub,2,mean) # NUEVO!
        # if(it>maxit1){
        # C<-cov(hsub) # NUEVO!
        # eigen.C<-eigen(C)
        # B<-t(eigen.C$vectors[,(q+1):p])
        # }
        # a<-as.vector(B%*%mu) # NUEVO!
        a<-drop(tcrossprod(mu,B)) # NUEVO!
        it<-it+1
      }
      
      it<-1;s0<-Inf;Delta<-1
      while( (it<=maxit2bis) & (Delta>tol) ){
        r<-apply((tcrossprod(B,x)-a)^2,2,sum)
        best <- order(r)[1:h] # NUEVO!
        s<-sqrt( sum(r[best]) / h ) # NUEVO!
        # s<-sum(sort(r)[1:h]) / h
        Delta<-1-s/s0;s0<-s
        # w<-rep(0,n) # NUEVO!
        # w[order(r)[1:h]]<-1 # NUEVO!
        hsub <- x[best,] # NUEVO!
        mu<-colMeans(hsub) # NUEVO!
        # hsub <- X[as.logical(w),] # NUEVO!
        # mu<-apply(hsub,2,mean) # NUEVO!
        # C<-cov(hsub) # NUEVO!
        # eigen.C<-eigen(C)
        # B<-t(eigen.C$vectors[,(q+1):p])
        # a<-as.vector(B%*%mu) # NUEVO!
        a<-drop(tcrossprod(mu,B)) # NUEVO!
        it<-it+1
      }
      
      # Storage of the optimal values
        opt_s<-s
        opt_a<-a
        opt_mu<-mu
        opt_B<-B
        opt_C<-NULL # NUEVO!
        opt_best <- best # NUEVO!
        # opt_weight<-w
        opt_loadings <- NULL # NUEVO!
        opt_eigenvalues <- NULL # NUEVO!
        #opt_u<-sum(eigen.C$values[(q+1):p])/sum(eigen.C$values)
    }
}
  opt_scores <- tcrossprod(sweep(x, 2, opt_mu, FUN = "-"),opt_B)
  # Results
  res<-list(B.oc=opt_B, a=opt_a, mu=opt_mu, C=opt_C,
            loadings=opt_loadings, 
            eigenvalues=opt_eigenvalues,
            q=q, crit=opt_s,
            X=x, n=n, scores.oc=opt_scores, scale.x=scale.x,
            alpha=alpha, h=h, best=opt_best,# NUEVO!
            na.action=na.action) # NUEVO!
            # best.cand=keep_cand[opt_cand]) # NUEVO!
  class(res) <- "SL"
  return(res)
}

