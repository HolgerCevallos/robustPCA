#' @title Croux and Ruiz-Gazen (2005) algorithm for a Projection-Pursuit estimator for principal components
#' @description Computes a Projection-Pursuit estimator for principal components using the fast and simple algorithm of Croux and Ruiz-Gazen (2005)

# Functions needed to run robust PCA by projection pursuit:
#l1median
#classical.mean
#norma
#sd
#mad
#Mescala
#dame.max.restringido

# Main function:
#pc.croux.gazen

# Main function for robust PCA by projection pursuit (PP)

#' @param x An (n x p) data matrix with observations in the rows and variables in the columns.
#' @param q dimension of the subspace. It must be less than or equal to the dimension of the data \code{p}.
#' @param scale robust scale estimator that is used in the maximization problem to find the directions with the largest dispersion of the data projected onto it. It can take on the following values: \code{sd} for the classical standard deviation, \code{mad} for the median absolute deviation (with consistency factor), \code{PPME} for the Tukey biweight M-estimator of scale, \code{PPMD} for the modified MAD (see Croux & Ruiz Gazen, 1996) and \code{PPLTS} for the univariate LTS scale (with consistency factor). Default is \code{scale = "PPLTS"}. See Details.
#' @param mu location estimator that is used for centering the data. It can take on two values: \code{l1median} or \code{mean}. Default is \code{mu = "l1median"}.
#' @param tuning.rho tuning constant of the Tukey bisquare rho function for the M-scale. Default value is 3.
#' @param delta delta constant of the right-hand side of the M-scale equation. Default value is 0.24.
#' @param alpha trimming fraction used to compute the univariate LTS scale. Default is 0.5.

#' @return
#' \item{B}{\code{(p x q)} matrix whose columns contain the projection-pursuit estimates for the first \code{q} eigenvectors.}
#' \item{sdev}{projection-pursuit estimates for the \code{q} largest eigenvalues.}

#'@examples 
#' \dontrun{
#'# An example using the Octane data.
#'library(rrcov)
#'data(octane)
#'q <- 2 # subspace dimension
#'fit <- ProjPursuitCR(x=octane, q=q)
#'fit$B # B estimate
#'}

#' @references
#' \itemize{
#' \item{Cevallos-Valdiviezo, H., & Van Aelst, S. (2019). Fast computation of robust subspace estimators. Computational Statistics & Data Analysis, 134, 171-185.}
#' \item{Croux, C., & Ruiz-Gazen, A. (1996). A fast algorithm for robust principal components based on projection pursuit. In Compstat (pp. 211-216). Physica-Verlag HD.}
#' }

#' @details This implementation computes an approximation to a Projection-Pursuit (PP) estimator for principal components using the algorithm of Croux and Ruiz-Gazen (2005). To robustify the PP approach, one could consider the spatial median or the coordinatewise median as estimator of the center \code{mu} of the data and one of the following choices for the \code{scale}: MAD with consistency factor at the standard normal model, the M-estimator of scale with Tukey biweight loss function (called as the \code{PPME} procedure by Maronna, 2005), a modified version of the MAD considered by Croux & Ruiz Gazen (1996) (called as the \code{PPMD} procedure by Maronna, 2005) and the univariate LTS scale with consistency factor at the standard normal model (called as the \code{PPLTS} procedure by Cevallos-Valdiviezo & Van Aelst, 2019). Note that it is possible to compute the classical PCA solution by setting \code{mu} to \code{mean} and \code{scale} to \code{sd}. This implementation first centers the data by \code{mu} and thus computes the scale on the centered projections.
#' In Croux, Filzmoser & Oliveira (2007) it is noticed that this algorithm should not be employed in presence of many variables, since it may result in a severe downward bias of the robust scale estimators (i.e. the algorithm may implode).

#' @import pcaPP
#' @import stats

#' @export
ProjPursuitCR <- function(x, q, method="mad",
                          scale=TRUE, center="l1median", 
                  tuning.rho = 3, delta = 0.24, 
                  # alpha = 0.5, # NUEVO!
                  na.action=match.fun(getOption("na.action")))
{
#************************************************************************
#You need to install the "pcaPP" and "robustbase" package
library(pcaPP)
library(robustbase)
#************************************************************************


########### FUNCIONES AUXILIARES ##########################

### POSICIONES

# Dado una coleccion de datos (matriz por fila), devuelta la mediana L1.
# l1median <- function(data) # NUEVO!
# {
#   return(pcaPP::l1median(data,trace=-1))
# }


# Dado una coleccion de datos (matriz por fila), devuelta la media puntual.
# classical.mean <- function(data) # NUEVO!
# {
#   apply(data,FUN=mean,MARGIN=2)
# }


### AUXILIARES CONJUNTISTICOS


# # Devuelve TRUE si el elemento esta en la lista. # NUEVO!
# pertenece <- function(conjunto, elemento)
# {
#   for (e in conjunto)
#   {
#     if (e == elemento)
#       return(TRUE)
#   }
#   return(FALSE)
# }


# # Devuelve el maximo. # NUEVO!
# dame.max <- function(conjunto)
# {
#   posMax <- 1
#   valorMax <- conjunto[1]
#   for (i in 1:length(conjunto))
#   {
#     if(conjunto[i] > valorMax )
#     {
#       valorMax <- conjunto[i]
#       posMax <- i
#     }
#   }
#   list(valor = valorMax, posicion = posMax)
# }



# # Devuelve el maximo salteando una lista prohibida. # NUEVO!
# dame.max.restringido <- function(conjunto, lista.tabu)
# {
#   posMax <- 1
#   valorMax <- conjunto[1]
#   for (i in 1:length(conjunto))
#   {
#     if (pertenece(lista.tabu, i) == FALSE)
#     {
#       if(pertenece(lista.tabu, posMax) == TRUE || conjunto[i] > valorMax )
#       {
#         valorMax <- conjunto[i]
#         posMax <- i
#       }
#     }
#   }
#   list(valor = valorMax, posicion = posMax)
# }
  
# Devuelve la posición máxima # NUEVO!
cual.es.max <- function (x) # NUEVO!
{
  y <- seq_along(x)[x == max(x)]
  if (length(y) > 1L)
    sample(y, 1L)
  else y
}

# #Auxiliar. # NUEVO!
# dame.min <- function(conjunto)
# {
#   posMin <- 1
#   valorMin <- conjunto[1]
#   for (i in 1:length(conjunto))
#   {
#     if (conjunto[i] < valorMin)
#     {
#       valorMin <- conjunto[i]
#       posMin <- i
#     }
#   }
#   list(valor = valorMin, posicion = posMin)
# }


# # Devuelve la resta de dos conjuntos. # NUEVO!
# resta.conjuntos <- function(A,B)
# {
#   C <- c()
#   for (i in 1:length(A))
#   {
#     x <- A[i]
#     if (pertenece(B,x) == FALSE)
#     {
#       C <- c(C,x)
#     }
#   }
#   return(C)
# }


############## AUXILIARES MATRICIALES ####################

# Auxiliar.
norma <- function(elemento) # NUEVO!
{
  # sqrt(sum(elemento*elemento)) # NUEVO!
  # as.vector(sqrt(crossprod(elemento))) # NUEVO!
  sqrt(sum(elemento^2)) # NUEVO!
}



##########################

#MESTIMADOR DE ESCALA

###########################



# funwchiBT<-function(u,cBT){ # NUEVO!
#   c<- cBT
#   U <- abs(u)
#   Ugtc <- (U > c)
#   w <- (3-3*(u/c)^2+(u/c)^4)/(c*c)
#   w[Ugtc] <- 1/(U[Ugtc]*U[Ugtc])
#   w
# }

# # Tukey's Rho function
# Rho <- function(r, tuning.rho=3) robustbase::tukeyChi(x=r, cc=tuning.rho, deriv=0) # NUEVO!

M<-function(Datos, # centro, 
            itermax=20,b.BT=delta,
            c.BT=tuning.rho, 
            eps=1e-8){ # NUEVO! 
  Mchi <- .Mchi # NUEVO!
  ipsi <- .psi2ipsi("bisquare") # NUEVO!
  # b.BT=1/2,c.BT=1.56 # NUEVO!
  y <-abs(Datos-median(Datos)) # NUEVO!
  # y <-Datos-centro # NUEVO!
  sigma<-median(y)*1.4826 # NUEVO!
  # sigma<-median(abs(y))*1.4826 # NUEVO!
  # sigma0<-mad(y) # NUEVO!
  # sigma0<-median(abs(y))*1.4826 # NUEVO!
  # if (sigma0 == 0) # NUEVO!
  # {
  #   estimacionsigma<-list(sigma.mad=0,sigma.BT=0)
  #   return(estimacionsigma)
  # }
  # b.BFM<-1/2 # NUEVO!
  # tope<-10^(-8) # NUEVO! 
  if(sigma <= 1e-50) return(sigma) # NUEVO!
  # if(sigma <= 1e-50) sigma <- 1e-50 # NUEVO!
  # sigma0<-replace(sigma0,which(sigma0<=10^(-50)),10^(-50)) # NUEVO!
  # sigma<-sigma0 # NUEVO!
  # pesos<-y*y # NUEVO!
  iiter<-1
  while (iiter < itermax){
    sigmaINI<-sigma
    sigma<- (mean(Mchi(y/sigmaINI,ccc=c.BT,
                                    ipsi=ipsi,deriv=0),na.rm=T)/b.BT) *sigmaINI # NUEVO!
    # resid<- y/sigmaINI # NUEVO!
    # sigma<- (mean(robustbase::.Mchi(resid,ccc=c.BT,
    #                                 ipsi=.psi2ipsi("bisquare"),deriv=0),na.rm=T)/b.BT) *sigmaINI # NUEVO!
    # mean(pesos*funwchiBT(resid,c.BT),na.rm=T)/b.BT # NUEVO!
    # sigma<-sqrt(sigma2) # NUEVO!
    criterio<- abs(sigmaINI-sigma)/sigmaINI
    if(criterio<= eps){
      # sigmaBT<-sigma # NUEVO!
      iiter<-itermax 
    }else{
      iiter<-iiter+1
      # if(iiter==itermax){ # NUEVO!
      #   sigmaBT<-sigma # NUEVO!
      #print(paste("criterio=", criterio))
      #print("No convergence")
      # } # NUEVO!
    }
  }
  return(sigma)
  # estimacionsigma<-list(sigma.BT=sigma) # NUEVO!
  # return(estimacionsigma)
}


# Mescala <- function(datos) # NUEVO!
# {
#   centro <- median(datos)
#   return(Mestimadorescala(datos,centro)$sigma.BT)
# }


# sd.sinCentrar <- function(numeros) # NUEVO!
# {
#   return(sqrt( (1/length(numeros))*sum(numeros*numeros) )) # NUEVO!
# }

# mad.sinCentrar <- function(numeros) # NUEVO!
# {
#   return(1.4826*median(abs(numeros)))
# }

# Mescala.sinCentrar <- function(datos) # NUEVO!
# {
#   centro <- 0
#   return(Mestimadorescala(datos,centro)$sigma.BT)
# }


modmad <- function(datos, n, p) # NUEVO!
{
  # centro <- 0 # NUEVO!
  # p <- 1 # dimension # NUEVO!
  # n <- length(datos) # NUEVO!
  # centro <- median(datos) # NUEVO!
  # resid.abs <- abs( datos ) # NUEVO!
  resid.abs <- abs( datos - median(datos) ) # NUEVO!
  # resid.abs <- abs( datos - centro ) # NUEVO!
  h.index <- floor((n+p+1)/2 ) # NUEVO!
  if(h.index>n){
    result <- median(resid.abs)*1.4826 # NUEVO!
    # result <- mad(datos) # NUEVO!
  }else{
    result <- sort(resid.abs)[h.index]
  }
  return( result )
}


# Weight function. To compute the weights for the LTS scale, argument "r" must be the squared residuals!!!
# set.ws <- function(r,alpha) { # NUEVO!
#   n=NROW(r) # NUEVO!
#   wts <- rep(0,n)
#   cut.off <- sort(r)[as.integer(alpha*n)]
#   for(i in 1:n) {
#     if(r[i] <= cut.off){
#       wts[i] <- 1
#     } 
#   }
#   return(wts)
# }

# # Univariate LTS scale (pure scale model). # NUEVO!
# un.lts.scale <- function(r, alpha, n=NROW(r)) {
#   h.set <- (r^2)[which( set.ws(r^2,alpha)==1 ) ]
#   return(sum(h.set)/sum(set.ws(r^2,alpha)))
# }

# # Consistency factor for LTS scales # NUEVO!
# consistency.factor.LTS.scale <- function(alpha){
#   function.for.A <- function(x) x^2 * ((1/sqrt(2*pi)) *
#                                          exp(-(x^2/2) ) )
#   function.for.B <- function(x) x * ((1/sqrt(2*pi)) *
#                                        exp(-(x^2/2) ) )
#   p.alpha <- qnorm((3/4)-alpha)
#   q <- qnorm(3/4)
#   A.alpha <- (1/alpha) *
#     integrate(function.for.A ,
#               lower = p.alpha, upper = q)$value
#   B.alpha <- (1/alpha) *
#     integrate(function.for.B ,
#               lower = p.alpha, upper = q)$value
#   d.alpha <- 1/ sqrt(A.alpha - B.alpha^2)
#   return(d.alpha)
# }

cual.es.min <- function (x) # NUEVO!
{
  y <- seq_along(x)[x == min(x)]
  if (length(y) > 1L)
    sample(y, 1L)
  else y
}

lts <- function(y){ # NUEVO!
  n <- length(y)
  h <- trunc(n/2)+1
  n.subsamples <- n-h+1
  sorted_y <- sort(y)
  y_1 <- sorted_y[1:h]
  ybars <-c(mean(y_1), rep(0,n.subsamples-1) )
  SQs <- c(var(y_1)*(h-1), rep(0,n.subsamples-1))
  for(j in 2:n.subsamples){
    ybars[j] <- (((h*ybars[j-1])-
                    sorted_y[j-1]+
                    sorted_y[j+h-1])/h)
    SQs[j] <- SQs[j-1]-
      ((sorted_y[j-1])^2)+
      ((sorted_y[j+h-1])^2)-
      (h*((ybars[j])^2))+
      (h*((ybars[j-1])^2))
  }
  pos.min <- cual.es.min(SQs)
  LTS.scale.raw <- sqrt(SQs[pos.min]/(h-1))
  LTS.position <- ybars[pos.min]
  #computing LTS scale
  LTS.scale <- 2.6477 * LTS.scale.raw
  return(LTS.scale)
}

# un.lts.scale.consis <- function(y, alpha){ # NUEVO!
#   n <- length(y)
#   h <- floor(n*(1-alpha))+1
#   if(h<n){
#     trim.size <- n-h
#     actual.alpha <- trim.size/n
#     ordered_y <- sort(y)
#     y_jminus1 <- ordered_y[1:h]
#     ybars <-c(mean(y_jminus1), rep(0,trim.size) )
#     SQs <- c(var(y_jminus1)*(h-1), rep(0,trim.size))
#     for(j in 2:(trim.size+1)){
#       ybars[j] <- (((h*ybars[j-1])-
#                       ordered_y[j-1]+
#                       ordered_y[j+h-1])/h)
#       SQs[j] <- SQs[j-1]-
#         ((ordered_y[j-1])^2)+
#         ((ordered_y[j+h-1])^2)-
#         (h*((ybars[j])^2))+
#         (h*((ybars[j-1])^2))
#     }
#     pos.min <- cual.es.min(SQs)
#     LTS.scale.raw <- sqrt(SQs[pos.min]/(h-1))
#     LTS.position <- ybars[pos.min]
#     # Consistency factor for LTS scales
#     d.alpha <- consistency.factor.LTS.scale(alpha=actual.alpha) # NUEVO!
#     #computing LTS scale
#     LTS.scale <- d.alpha * LTS.scale.raw
#   }else{
#     LTS.scale <- sd(y)
#   }
#   return(list(LTS.scale=LTS.scale))
# }
  

# Univariate LTS scale corrected with consistency factor (pure scale model). 
# un.lts.scale.consis <- function(r, alpha=alpha) { # NUEVO!
#   n=nrow(r) # NUEVO!
#   h<-n-floor(n*alpha)
#   # Consistency factor for LTS scales
#   d.alpha <- consistency.factor.LTS.scale(alpha=alpha) # NUEVO!
#   #computing LTS scale
#   d.alpha * sqrt( sum( sort(r^2)[1:h] )/h ) # NUEVO!
# }
  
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
  
  if(q>p){ # NUEVO!
    q <- p-1 
    warning('The subspace dimension q is greater than p. The value of q has been set to p-1.') 
  } 
  
  # if(alpha<0 | alpha>0.5){ # NUEVO!
  #   stop('Allowed values for alpha (trimming fraction) are between 0 and 0.5.')
  # }
  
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
  
  # Inicializamos las estructuras
  pc.direcciones <- matrix(rep(0,p*q), nrow=p, ncol=q) # NUEVO!
  pc.valores <- rep(0,q)
  
  # Calculamos posicion.
  # Centramos los datos.
  
  # datosCentrados <- x  # NUEVO!
  # for (i in 1:nrow(x))
  # {
  #   datosCentrados[i,] <- x[i,] - centro
  # }
 
########################################################
  
  center.valid.names <- c("mean", "l1median", "median")
  center.valid.actions <- mget(center.valid.names, mode = "function", inherits = TRUE)
  
  # Resolve center to a function
  if (is.character(center)){
    if(center %in% center.valid.names){
      centerfun <- get(center, mode = "function")
    }else{
      stop(paste0("Invalid string for center. Valid values are: ",
                  paste0("'", center.valid.names, "'", collapse = ", "),
                  "."))
    }
  }else if(is.function(center)){
    if (any(vapply(center.valid.actions, identical, logical(1), center))){
      centerfun <- center
    }else{
      stop(paste0("Invalid function for center. It must be one of: ",
                  paste0(center.valid.names, collapse = ", "),
                  "."))
    }
  }else{
    stop(paste0("Invalid value for center. It must be the function ",
                paste0(center.valid.names, collapse = " or "),
                ", or the string ",
                paste0("'", center.valid.names, "'", collapse = " or "),
                "."))
  }
  
  # Apply center function
  if (identical(centerfun, center.valid.actions[["l1median"]])){
    centro.datos <- centerfun(x, trace = -1)
  }else{
    centro.datos <- apply(x, 2, centerfun)
  }
  
########################################################
  
  method.valid.names <- c("sd", "Qn", "mad", "M", "modmad", "lts")
  
  if(is.character(method)){
    if(method %in% method.valid.names){
      methodfun <- get(method, mode = "function", inherits = TRUE)
    }else{
      stop(paste0("Invalid string for method. Valid values are: ",
                  paste0("'", method.valid.names, "'", collapse = ", "),
                  "."))
    }
  }else{
    stop(paste0("Argument method should be a string taking one of these values: ",
                paste0("'", method.valid.names, "'", collapse = ", "),
                "."))
  }
  
  
  
  # if(mu =="l1median"){ # NUEVO!
  #   # centro <- pcaPP::l1median(x,trace=-1) # NUEVO!
  #   centro.datos <- pcaPP::l1median(x,trace=-1) # NUEVO!
  #   datosCentrados <- x - 
  #     rep(centro.datos, # NUEVO!
  #         rep.int(n, p)) # NUEVO!
  # }else if(mu=="mean"){ # NUEVO!
  #   centro.datos <- colMeans(x) # NUEVO!
  #   datosCentrados <- x - # NUEVO!
  #     rep(centro.datos, # NUEVO!
  #         rep.int(n, p)) # NUEVO!
  # }else if(mu=="median"){ # NUEVO!
  #   centro.datos <- apply(x,2,median) # NUEVO!
  #   datosCentrados <- x - # NUEVO!
  #     rep(centro.datos, # NUEVO!
  #         rep.int(n, p)) # NUEVO!
  # }else{ # NUEVO!
  #   stop('It is only possible to center the data by "median", or "mean", or "l1median". Please pick one of these choices for mu.') # NUEVO!
  # }
  
    datosCentrados <- x - 
      rep(centro.datos, rep.int(n, p)) # NUEVO!
  
  x.k <- datosCentrados
  proyecciones <- rep(0, nrow(x.k)) # NUEVO!
  # Guardamos una lista de elementos "prohibidos" (direcciones que ya hayan salido)
  # lista.tabu <- c() # NUEVO!
  cjtoA <- x.k # NUEVO!
  escalas <- rep(0, nrow(cjtoA)) # NUEVO!
  
  for (j in 1:q)
  {
    # 
#     # Generamos el conjunto A en donde se evaluar la escala. # NUEVO!
#     for (i in 1:nrow(datos))
#     { 
# 	norma <-norma(cjtoA[i,]) 
#       	if (norma!= 0)
#         cjtoA[i,] <- cjtoA[i,] / norma
#     }
    # escalas <- rep(0, nrow(cjtoA))
    for(i in 1:nrow(cjtoA))
    {
      norma.obs <-norma(x.k[i,]) # NUEVO!
      if (norma.obs!= 0){ # NUEVO!
        cjtoA[i,] <- x.k[i,] / norma.obs # NUEVO!
      for (r in 1:nrow(x.k)) # NUEVO!
      {
        # proyecciones[r] <- sum(x.k[r,] * cjtoA[i,]) # NUEVO! #busca las proyecciones 
        proyecciones[r] <- crossprod(x.k[r,], cjtoA[i,]) # NUEVO!
      }
      if (scale=="Qn"){# NUEVO!
        puntaje.escala <- Qn(proyecciones) # NUEVO!
      }else if (scale=="sd"){# NUEVO!
        puntaje.escala <- sd(proyecciones) # NUEVO!
      }else if (scale=="mad"){# NUEVO!
        puntaje.escala <- mad(proyecciones) # NUEVO!
        # if (scale=="Mescala") # NUEVO!
        #    puntaje.escala <- Mescala(proyecciones)^2
      }else if (scale=="PPME"){# NUEVO!
        puntaje.escala <- Mestimadorescala(proyecciones) # NUEVO!
        # puntaje.escala <- Mestimadorescala(proyecciones,
        #                                    centro=median(proyecciones))$sigma.BT # NUEVO!
      }else if (scale=="PPMD"){# NUEVO!
        puntaje.escala <- modified.MAD(proyecciones,n=n,p=p) # NUEVO!
      }else if (scale=="PPLTS"){# NUEVO!
        # puntaje.escala <- un.lts.scale.consis( proyecciones , alpha=0.5 )^2 # NUEVO!
        # puntaje.escala <- ltsReg(x~1, alpha=1-alpha) # NUEVO!
        puntaje.escala <- un.lts.scale.consis(proyecciones) # NUEVO!
      }else{
        # NUEVO!
        stop('It is only possible to scale the data by "SD", or "MAD", or "PPME", or "PPMD", or "PPLTS". Please pick one of these choices for scale.') # NUEVO!
      }
        
       escalas[i] <- puntaje.escala
      }else{
        escalas[i] <- 0
      }
    }
   
    mejor.pos <- cual.es.max(escalas) # NUEVO!
    pc.direcciones[,j] <- cjtoA[mejor.pos,] # NUEVO!
    pc.valores[j] <- (escalas[mejor.pos])^2
    v.kminus1 <- pc.direcciones[,j] # NUEVO!
    
    # maximo <- dame.max.restringido(escalas, lista.tabu) # NUEVO!
    # mejor.pos <- maximo$posicion
    # mejor.dato <- cjtoA[mejor.pos,]
    # pc.valores[j] <- escalas[mejor.pos]
    # pc.direcciones[j,] <- mejor.dato
    # lista.tabu <- c(lista.tabu, maximo$posicion)
    
    # Proyectamos los candidatos en el ortogonal.

    # v <- matrix(cjtoA[mejor.pos,], ncol=1) # NUEVO!
    # proy <- diag(rep(1,p)) - ( v %*% t(v))
    # for (i in 1:nrow(cjtoA))
    # {
    #   cjtoA[i,] <- proy %*% cjtoA[i,] 
    # }
    x.k <- x.k - crossprod(tcrossprod(v.kminus1, 
                                       x.k), t(v.kminus1)) # NUEVO!

    # Seteamos en cero la direccin que apareci, cosa de que no interfiera en el resto de la ejecucin.

    # cjtoA[mejor.pos,] <- matrix(rep(0,p), nrow=1) # NUEVO!
  }
  # Terminamos, devolvamos todos los resultados.
  # Trasponemos direcciones para que figuren las direcciones principales por columna.
  res<-list(B = pc.direcciones, eigenvalues = pc.valores,
       mu = as.vector(centro.datos),
       na.action=na.action) # NUEVO!
class(res) <- "PPLTS"
return(res)
}

