###############################################################################
##########          density              ################          #

## Densidade/CDF da SN com locação escala #######
dN <- function(y, mu, sigma2 = 1){
  dens <- dnorm(y, mu, sqrt(sigma2))
  return(dens)
}

###########    Density of mi   ##################
d.mixedN <- function(x, pi1, mu, sigma2){
   g <- length(pi1)
  dens <- 0
  for (j in 1:g) dens <- dens + pi1[j]*dN(x, mu[, j], sigma2[j])
  return(dens)
}





################################################################################
##########     Variable selection USIN EM and BIC
################################################################################

mixReg.lasso <- function(y, x, lambda=rep(0.01,g), Abetas = NULL,  sigma2 = NULL, pii = NULL, g = NULL, get.init = TRUE, criteria = TRUE, group = FALSE,
                                error = 0.00001, iter.max = 100, obs.prob= FALSE, kmeans.param = NULL){

  if(ncol(as.matrix(y)) > 1) stop("This function is only for univariate response y!")
  if((length(g) == 0) && ((ncol(Abetas)==0) || (length(sigma2)==0) || (length(pii)==0)))  stop("The model is not specified correctly.\n")
  if(get.init == FALSE){
    g <- length(sigma2)
    if((ncol(Abetas) != length(sigma2)) || (ncol(Abetas) != length(pii))) stop("The size of the initial values are not compatibles.\n")
    if(sum(pii) != 1) stop("probability of pii does not sum to 1.\n")
  }
  if((length(g)!= 0) && (g < 1)) stop("g must be greater than 0.\n")
  
  if (get.init == TRUE){
    if(length(g) == 0) stop("g is not specified correctly.\n")
    p<- ncol(x)
    k.iter.max <- 200
    n.start <- 1
    algorithm <- "Hartigan-Wong"
    if(length(kmeans.param) > 0){
      if(length(kmeans.param$iter.max) > 0 ) k.iter.max <- kmeans.param$iter.max
      if(length(kmeans.param$n.start) > 0 ) n.start <- kmeans.param$n.start
      if(length(kmeans.param$algorithm) > 0 ) algorithm <- kmeans.param$algorithm
    }
    
    
    if(g > 1){
      init <- kmeans(y,g,k.iter.max,n.start,algorithm)
      pii <- init$size/length(y)
      medj <- as.vector(init$centers)
      sigma2 <- c()#init$withinss/init$size
      Abetas<-matrix(0,p,g)
      for (j in 1:g){
        cc <- init$cluster
        la.eq<-glmnet(x[cc==j,], y[cc==j], lambda=lambda[j], family="gaussian", intercept = F, alpha=1, thresh = 1e-10)
        Abetas[,j]<-la.eq$beta[,1] 
        yr<- y[cc==j]-x[cc==j,]%*%Abetas[,j]
        sigma2[j]<-sum(yr^2)/init$size[j]
              }
      
    }
    
    
    else{
      Abetas<-solve(t(x)%*%x)%*%t(x)%*%y
      yr<-y-x%*%Abetas
      medj <- mean(yr)
      sigma2 <- var(yr)
      pii <- 1
      }
  }
 

    n <- length(y)
    p<- ncol(x)
    
     mu<-matrix(0,n,g)
     lambda1<-matrix(0,g,1)
    for (k in 1:g){
      mu[,k]<- x%*%Abetas[,k]
    }
    teta <- c(as.matrix(Abetas), sigma2, pii)
    
    
    Abetas.old <- Abetas
    sigma2.old <- sigma2
    
    criterio <- 1
    count <- 0
    
    lk <- sum(log( d.mixedN(y, pii, mu, sigma2) ))
    
    while((criterio > error) && (count <= iter.max)){
      
      count <- count + 1
      ## print(count)
      
      tal <- matrix(0, n, g)
      
      for (j in 1:g){
        
        d1 <- dN(y, mu[,j], sigma2[j])
        if(length(which(d1 == 0)) > 0) d1[which(d1 == 0)] <- .Machine$double.xmin
      
        d2 <- d.mixedN(y, pii, mu, sigma2)
        if(length(which(d2 == 0)) > 0) d2[which(d2 == 0)] <- .Machine$double.xmin
        
        tal[,j] <- d1*pii[j] / d2
        
        
        pii[j] <- (1/n)*sum(tal[,j])
        sigma2[j]<-sum(tal[,j]*(y-mu[,j])^2)/sum(tal[,j])
        lambda1[j]<- lambda[j]#*sigma2[j]
        la.eq<-  glmnet(x, y, lambda=lambda1[j],family="gaussian", weights = tal[,j],intercept = F, alpha=1, thresh = 1e-10)
        Abetas[,j]<-la.eq$beta[,1] 
        mu[,j]<- x%*%Abetas[,j]
        
      }
      
      
          pii[g] <- 1 - (sum(pii) - pii[g])
      
      zero.pos <- NULL
      zero.pos <- which(pii == 0)
      if(length(zero.pos) != 0){
        pii[zero.pos] <- 1e-10
        pii[which(pii == max(pii))] <- max(pii) - sum(pii[zero.pos])
      }
      
      param <- teta
      teta <- c(as.vector(Abetas), sigma2, pii)
      lk1 <- sum(log( d.mixedN(y, pii, mu, sigma2) ))
      criterio <- abs(lk1/lk-1)
      
      Abetas.old <- Abetas
      sigma2.old <- sigma2
      lk<-lk1
      
    }
    
    if (criteria == TRUE){
      cl <- apply(tal, 1, which.max)
      icl <- 0
      for (j in 1:g) icl<-icl+sum(log(pii[j]*dN(y, mu[,j], sigma2[j])))
      }
    
    nf<-((p*g)+ g*2+ (g-1)-length(which(Abetas == 0)))
    BICp<- (-2*lk + log(n)*nf)/n   ## The lowest the best
    
   
  if (criteria == TRUE){
     d <- (p*g)+ g  + (g-1) #Abeta + sigma + pii
     
    aic <- -2*lk + 2*d
    bic <- -2*lk + log(n)*d
    edc <- -2*lk + 0.2*sqrt(n)*d
    icl <- -2*icl + log(n)*d
    obj.out <- list(Abetas = Abetas, sigma2 = sigma2,  pii = pii,  BICp=BICp, aic = aic, bic = bic, edc = edc, icl= icl, iter = count, n = length(y), group = cl)#, im.sdev=NULL)
  }
  else obj.out <- list(Abetas = Abetas, sigma2 = sigma2,  pii = pii,  iter = count, n = length(y), group = apply(tal, 1, which.max))#, im.sdev=NULL)

  if (group == FALSE) obj.out <- obj.out[-(length(obj.out))]
  if (obs.prob == TRUE){
    nam <- c()
    for (i in 1:ncol(tal)) nam <- c(nam,paste("Group ",i,sep=""))
    if(ncol(tal) == 1) dimnames(tal)[[2]] <- list(nam)
    if(ncol(tal) > 1) dimnames(tal)[[2]] <- nam
    obj.out$obs.prob <- tal
    if((ncol(tal) - 1) > 1) obj.out$obs.prob[,ncol(tal)] <- 1 - rowSums(obj.out$obs.prob[,1:(ncol(tal)-1)])
    else obj.out$obs.prob[,ncol(tal)] <- 1 - obj.out$obs.prob[,1]
    obj.out$obs.prob[which(obj.out$obs.prob[,ncol(tal)] <0),ncol(tal)] <- 0.0000000000
    obj.out$obs.prob <- round(obj.out$obs.prob,10)
  }
  
  obj.out
}


### Funco usada para encontrar o melhor lambda na penaliza?ao,usa BIC. 

minBIC<-function(y,x,amin=0.0001,amax=0.2,nout=20){
  
  aa<-seq(amin,amax,length.out=nout)
  BICc<-matrix(0,length(aa),length(aa))
  
  for (j in 1:length(aa)){
    print(j)
    for (r in 1:length(aa)){
      
      est<-mixReg.lasso(y, x,  lambda=c(aa[j],aa[r]), g=2, get.init = TRUE, criteria = TRUE, group = FALSE,
                        error = 0.000001, iter.max = 1000, obs.prob= FALSE, kmeans.param = NULL)
      
      BICc[j,r]<-est$BICp
    } 
  }
  
  coord=which(BICc==min(BICc),arr.ind=TRUE)
  est<- mixReg.lasso(y, x,  lambda=c(aa[coord[1]],aa[coord[2]]), g=2, get.init = TRUE, criteria = TRUE, group = FALSE,
                             error = 0.000001, iter.max = 1000, obs.prob= FALSE, kmeans.param = NULL)
  if (est$pii[1]<0.5) Lasso  = c(est$Abetas[,1],est$Abetas[,2]) 
  else  Lasso  = c(est$Abetas[,2],est$Abetas[,1]) 
  betas.comp <- data.frame(
    betas1    = Lasso[1:ncol(x)],
    betas2   = Lasso[(ncol(x)+1):(2*ncol(x))]      
  )
  return(list(Est=betas.comp, lambda=c(aa[coord[1]],aa[coord[2]])))
}

################################################################################
##########     Variable selection using EM and automatic selection of lambda
################################################################################

mixReg.lasso.effic <- function(y, x, Abetas = NULL,  sigma2 = NULL, pii = NULL, g = NULL, get.init = TRUE, criteria = TRUE, group = FALSE,
                         error = 0.00001, iter.max = 100, obs.prob= FALSE, kmeans.param = NULL){
  
  if(ncol(as.matrix(y)) > 1) stop("This function is only for univariate response y!")
  if((length(g) == 0) && ((ncol(Abetas)==0) || (length(sigma2)==0) || (length(pii)==0)))  stop("The model is not specified correctly.\n")
  if(get.init == FALSE){
    g <- length(sigma2)
    if((ncol(Abetas) != length(sigma2)) || (ncol(Abetas) != length(pii))) stop("The size of the initial values are not compatibles.\n")
    if(sum(pii) != 1) stop("probability of pii does not sum to 1.\n")
  }
  if((length(g)!= 0) && (g < 1)) stop("g must be greater than 0.\n")
  
  if (get.init == TRUE){
    if(length(g) == 0) stop("g is not specified correctly.\n")
    p<- ncol(x)
    k.iter.max <- 200
    n.start <- 1
    algorithm <- "Hartigan-Wong"
    if(length(kmeans.param) > 0){
      if(length(kmeans.param$iter.max) > 0 ) k.iter.max <- kmeans.param$iter.max
      if(length(kmeans.param$n.start) > 0 ) n.start <- kmeans.param$n.start
      if(length(kmeans.param$algorithm) > 0 ) algorithm <- kmeans.param$algorithm
    }
    
    
    if(g > 1){
      init <- kmeans(y,g,k.iter.max,n.start,algorithm)
      pii <- init$size/length(y)
      medj <- as.vector(init$centers)
      sigma2 <- c()#init$withinss/init$size
      Abetas<-matrix(0,p,g)
      for (j in 1:g){
        cc <- init$cluster
        mod01 <- cv.glmnet(x[cc==j,],y[cc==j],family="gaussian",intercept=F,
                           nfolds=20,
                           alpha=1)
        lambda.atual <- mod01$lambda.1se
        la.eq<-glmnet(x[cc==j,], y[cc==j], lambda=lambda.atual, family="gaussian", intercept = F, alpha=1)
        Abetas[,j]<-la.eq$beta[,1] 
        yr<- y[cc==j]-x[cc==j,]%*%Abetas[,j]
        sigma2[j]<-sum(yr^2)/init$size[j]
      }
      
    }
    
    
    else{
      mod01 <- cv.glmnet(x,y,family="gaussian",intercept=F,
                         nfolds=20,
                         alpha=1)
      lambda.atual <- mod01$lambda.1se
      la.eq<-glmnet(x, y, lambda=lambda.atual, family="gaussian", intercept = F, alpha=1)
      Abetas<-la.eq$beta[,1] 
      yr<-y-x%*%Abetas
      medj <- mean(yr)
      sigma2 <- var(yr)
      pii <- 1
    }
  }
  
  
  n <- length(y)
  p<- ncol(x)
  
  mu<-matrix(0,n,g)
  lambda1<-matrix(0,g,1)
  lambda.atual<-matrix(0,g,1)
  for (k in 1:g){
    mu[,k]<- x%*%Abetas[,k]
  }
  teta <- c(as.matrix(Abetas), sigma2, pii)
  
  
  Abetas.old <- Abetas
  sigma2.old <- sigma2
  
  criterio <- 1
  count <- 0
  
  lk <- sum(log( d.mixedN(y, pii, mu, sigma2) ))
  
  while((criterio > error) && (count <= iter.max)){
    
    count <- count + 1
     print(count)
    
    tal <- matrix(0, n, g)
    
    for (j in 1:g){
      
      d1 <- dN(y, mu[,j], sigma2[j])
      if(length(which(d1 == 0)) > 0) d1[which(d1 == 0)] <- .Machine$double.xmin
      
      d2 <- d.mixedN(y, pii, mu, sigma2)
      if(length(which(d2 == 0)) > 0) d2[which(d2 == 0)] <- .Machine$double.xmin
      
      tal[,j] <- d1*pii[j] / d2
      
      
      pii[j] <- (1/n)*sum(tal[,j])
      sigma2[j]<-sum(tal[,j]*(y-mu[,j])^2)/sum(tal[,j])
      mod01 <- cv.glmnet(x,y,family="gaussian",intercept=F,
                         nfolds=20,
                         alpha=1)
      lambda.atual[j] <- mod01$lambda.1se
      
      lambda1[j]<- lambda.atual[j]#*sigma2[j]
      la.eq<-  glmnet(x, y, lambda=lambda1[j],family="gaussian", weights = tal[,j],intercept = F, alpha=1)
      aux.beta<-la.eq$beta[,1] 
      aux.beta[which(abs(aux.beta) < 0.0001)] <- 0    
      Abetas[,j]<-aux.beta 
      
      mu[,j]<- x%*%Abetas[,j]
      
    }
    
    
    pii[g] <- 1 - (sum(pii) - pii[g])
    
    zero.pos <- NULL
    zero.pos <- which(pii == 0)
    if(length(zero.pos) != 0){
      pii[zero.pos] <- 1e-10
      pii[which(pii == max(pii))] <- max(pii) - sum(pii[zero.pos])
    }
    
    param <- teta
    teta <- c(as.vector(Abetas), sigma2, pii)
    lk1 <- sum(log( d.mixedN(y, pii, mu, sigma2) ))
    criterio <- abs(lk1/lk-1)
    
    Abetas.old <- Abetas
    sigma2.old <- sigma2
    lk<-lk1
    
  }
  
  if (criteria == TRUE){
    cl <- apply(tal, 1, which.max)
    icl <- 0
    for (j in 1:g) icl<-icl+sum(log(pii[j]*dN(y, mu[,j], sigma2[j])))
  }
  
  nf<-((p*g)+ g*2+ (g-1)-length(which(Abetas == 0)))
  BICp<- (-2*lk + log(n)*nf)/n   ## The lowest the best
  
  
  if (criteria == TRUE){
    d <- (p*g)+ g  + (g-1) #Abeta + sigma + pii
    
    aic <- -2*lk + 2*d
    bic <- -2*lk + log(n)*d
    edc <- -2*lk + 0.2*sqrt(n)*d
    icl <- -2*icl + log(n)*d
    obj.out <- list(Abetas = Abetas, sigma2 = sigma2, lambda=lambda.atual, pii = pii,  BICp=BICp, aic = aic, bic = bic, edc = edc, icl= icl, iter = count, n = length(y), group = cl)
  }
  else obj.out <- list(Abetas = Abetas, sigma2 = sigma2, lambda=lambda.atual, pii = pii,  iter = count, n = length(y), group = apply(tal, 1, which.max))
  
  if (group == FALSE) obj.out <- obj.out[-(length(obj.out))]
  if (obs.prob == TRUE){
    nam <- c()
    for (i in 1:ncol(tal)) nam <- c(nam,paste("Group ",i,sep=""))
    if(ncol(tal) == 1) dimnames(tal)[[2]] <- list(nam)
    if(ncol(tal) > 1) dimnames(tal)[[2]] <- nam
    obj.out$obs.prob <- tal
    if((ncol(tal) - 1) > 1) obj.out$obs.prob[,ncol(tal)] <- 1 - rowSums(obj.out$obs.prob[,1:(ncol(tal)-1)])
    else obj.out$obs.prob[,ncol(tal)] <- 1 - obj.out$obs.prob[,1]
    obj.out$obs.prob[which(obj.out$obs.prob[,ncol(tal)] <0),ncol(tal)] <- 0.0000000000
    obj.out$obs.prob <- round(obj.out$obs.prob,10)
  }
  
  obj.out
}

####------------------------------------------------------------------------------
#### Lasso for high-dim
####------------------------------------------------------------------------------
mixReg.lasso.effic1 <- function(y, x, Abetas = NULL,  sigma2 = NULL, pii = NULL, g = NULL, get.init = TRUE, criteria = TRUE, group = FALSE,
                               error = 0.00001, iter.max = 100, obs.prob= FALSE, kmeans.param = NULL){
  
  if(ncol(as.matrix(y)) > 1) stop("This function is only for univariate response y!")
  if((length(g) == 0) && ((ncol(Abetas)==0) || (length(sigma2)==0) || (length(pii)==0)))  stop("The model is not specified correctly.\n")
  if(get.init == FALSE){
    g <- length(sigma2)
    if((ncol(Abetas) != length(sigma2)) || (ncol(Abetas) != length(pii))) stop("The size of the initial values are not compatibles.\n")
    if(sum(pii) != 1) stop("probability of pii does not sum to 1.\n")
  }
  if((length(g)!= 0) && (g < 1)) stop("g must be greater than 0.\n")
  
  if (get.init == TRUE){
    if(length(g) == 0) stop("g is not specified correctly.\n")
    p<- ncol(x)
    k.iter.max <- 200
    n.start <- 1
    algorithm <- "Hartigan-Wong"
    if(length(kmeans.param) > 0){
      if(length(kmeans.param$iter.max) > 0 ) k.iter.max <- kmeans.param$iter.max
      if(length(kmeans.param$n.start) > 0 ) n.start <- kmeans.param$n.start
      if(length(kmeans.param$algorithm) > 0 ) algorithm <- kmeans.param$algorithm
    }
    
    
    if(g > 1){
      init <- kmeans(y,g,k.iter.max,n.start,algorithm)
      pii <- init$size/length(y)
      medj <- as.vector(init$centers)
      sigma2 <- c()#init$withinss/init$size
      Abetas<-matrix(0,p,g)
      for (j in 1:g){
        cc <- init$cluster
        mod01 <- cv.glmnet(x[cc==j,],y[cc==j],family="gaussian",intercept=F,
                           nfolds=5,
                           alpha=1)
        lambda.atual <- mod01$lambda.1se
        la.eq<-glmnet(x[cc==j,], y[cc==j], lambda=lambda.atual, family="gaussian", intercept = F, alpha=1)
        Abetas[,j]<-la.eq$beta[,1] 
        yr<- y[cc==j]-x[cc==j,]%*%Abetas[,j]
        sigma2[j]<-sum(yr^2)/init$size[j]
      }
      
    }
    
    
    else{
      mod01 <- cv.glmnet(x,y,family="gaussian",intercept=F,
                         nfolds=20,
                         alpha=1)
      lambda.atual <- mod01$lambda.1se
      la.eq<-glmnet(x, y, lambda=lambda.atual, family="gaussian", intercept = F, alpha=1)
      Abetas<-la.eq$beta[,1] 
      yr<-y-x%*%Abetas
      medj <- mean(yr)
      sigma2 <- var(yr)
      pii <- 1
    }
  }
  
  
  n <- length(y)
  p<- ncol(x)
  
  mu<-matrix(0,n,g)
  lambda1<-matrix(0,g,1)
  lambda.atual<-matrix(0,g,1)
  for (k in 1:g){
    mu[,k]<- x%*%Abetas[,k]
  }
  teta <- c(as.matrix(Abetas), sigma2, pii)
  
  
  Abetas.old <- Abetas
  sigma2.old <- sigma2
  
  criterio <- 1
  count <- 0
  
  lk <- sum(log( d.mixedN(y, pii, mu, sigma2) ))
  
  while((criterio > error) && (count <= iter.max)){
    
    count <- count + 1
    print(count)
    
    tal <- matrix(0, n, g)
    
    for (j in 1:g){
      
      d1 <- dN(y, mu[,j], sigma2[j])
      if(length(which(d1 == 0)) > 0) d1[which(d1 == 0)] <- .Machine$double.xmin
      
      d2 <- d.mixedN(y, pii, mu, sigma2)
      if(length(which(d2 == 0)) > 0) d2[which(d2 == 0)] <- .Machine$double.xmin
      
      tal[,j] <- d1*pii[j] / d2
      
      
      pii[j] <- (1/n)*sum(tal[,j])
      sigma2[j]<-sum(tal[,j]*(y-mu[,j])^2)/sum(tal[,j])
      mod01 <- cv.glmnet(x,y,family="gaussian",intercept=F,
                         nfolds=20,
                         alpha=1)
      lambda.atual[j] <- mod01$lambda.1se
      
      lambda1[j]<- lambda.atual[j]#*sigma2[j]
      la.eq<-  glmnet(x, y, lambda=lambda1[j],family="gaussian", weights = tal[,j],intercept = F, alpha=1)
      aux.beta<-la.eq$beta[,1] 
      aux.beta[which(abs(aux.beta) < 0.0001)] <- 0    
      Abetas[,j]<-aux.beta 
      
      mu[,j]<- x%*%Abetas[,j]
      
    }
    
    
    pii[g] <- 1 - (sum(pii) - pii[g])
    
    zero.pos <- NULL
    zero.pos <- which(pii == 0)
    if(length(zero.pos) != 0){
      pii[zero.pos] <- 1e-10
      pii[which(pii == max(pii))] <- max(pii) - sum(pii[zero.pos])
    }
    
    param <- teta
    teta <- c(as.vector(Abetas), sigma2, pii)
    lk1 <- sum(log( d.mixedN(y, pii, mu, sigma2) ))
    criterio <- abs(lk1/lk-1)
    
    Abetas.old <- Abetas
    sigma2.old <- sigma2
    lk<-lk1
    
  }
  
  if (criteria == TRUE){
    cl <- apply(tal, 1, which.max)
    icl <- 0
    for (j in 1:g) icl<-icl+sum(log(pii[j]*dN(y, mu[,j], sigma2[j])))
  }
  
  nf<-((p*g)+ g*2+ (g-1)-length(which(Abetas == 0)))
  BICp<- (-2*lk + log(n)*nf)/n   ## The lowest the best
  
  
  if (criteria == TRUE){
    d <- (p*g)+ g  + (g-1) #Abeta + sigma + pii
    
    aic <- -2*lk + 2*d
    bic <- -2*lk + log(n)*d
    edc <- -2*lk + 0.2*sqrt(n)*d
    icl <- -2*icl + log(n)*d
    obj.out <- list(Abetas = Abetas, sigma2 = sigma2, lambda=lambda.atual, pii = pii,  BICp=BICp, aic = aic, bic = bic, edc = edc, icl= icl, iter = count, n = length(y), group = cl)
  }
  else obj.out <- list(Abetas = Abetas, sigma2 = sigma2, lambda=lambda.atual, pii = pii,  iter = count, n = length(y), group = apply(tal, 1, which.max))
  
  if (group == FALSE) obj.out <- obj.out[-(length(obj.out))]
  if (obs.prob == TRUE){
    nam <- c()
    for (i in 1:ncol(tal)) nam <- c(nam,paste("Group ",i,sep=""))
    if(ncol(tal) == 1) dimnames(tal)[[2]] <- list(nam)
    if(ncol(tal) > 1) dimnames(tal)[[2]] <- nam
    obj.out$obs.prob <- tal
    if((ncol(tal) - 1) > 1) obj.out$obs.prob[,ncol(tal)] <- 1 - rowSums(obj.out$obs.prob[,1:(ncol(tal)-1)])
    else obj.out$obs.prob[,ncol(tal)] <- 1 - obj.out$obs.prob[,1]
    obj.out$obs.prob[which(obj.out$obs.prob[,ncol(tal)] <0),ncol(tal)] <- 0.0000000000
    obj.out$obs.prob <- round(obj.out$obs.prob,10)
  }
  
  obj.out
}



