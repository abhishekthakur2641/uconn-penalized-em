rm(list=ls(all=TRUE))
#source("genSample.r")
#source("newcodeNormal.Lasso.R")
library(glmnet)
library(mixsmsn)


################################################################################
################################## Simulated data  #############################
################################################################################

pii<-c(0.3,0.7)

n = 200 # number of observations
p = 20  # number of variables
#p=10
 #
# X variable
#   
#x = matrix(rnorm(n*p,4,1), ncol=p)
x = matrix(runif(n*p,-1,1), ncol=p)


#betas1<- c(1, 1, 1.3, 1.25,  rep(0, p/2), 1.1)
betas1<- c(2, 5, 1.3, 8,  rep(0, p-4))
Sigma1 <- 2
shape1 <-0
mu1<- x%*%betas1

#betas2<- c(-1.8, -0.7, -1.6, rep(0, 3), -1.5, -1, -1.2, -1.8)
betas2<- c(8, -2, -5, rep(0, p-3))
Sigma2 <- 1
shape2 <- 0
mu2 <- x%*%betas2

#betas3<- c(8, 2, 5,  10,  rep(0, 6))
#Sigma3 <- 3
#shape3 <- 0
#mu3 <- x%*%betas3

y <-matrix(0,n,1)
for (i in 1:n){
arg1 = list(mu=mu1[i], sigma2=Sigma1, shape=shape1, nu=NULL)
arg2 = list(mu=mu2[i], sigma2=Sigma2, shape=shape2, nu=NULL)
#arg3 = list(mu=mu3[i], sigma2=Sigma3, shape=shape3, nu=NULL)
y[i] <- rmix(1, pii, "Normal", list(arg1,arg2))
}

hist(y, breaks=50)
#x<-scale(x)


#aa<-minBIC(y,x,amin=0.001,amax=0.3,nout=50)

est.eff<-mixReg.lasso.effic(y, x, g=2, get.init = TRUE, criteria = TRUE, group = FALSE,
                            error = 0.00001, iter.max = 100, obs.prob= FALSE, kmeans.param = NULL)

mixReg.lasso(y, x, g=2, get.init = TRUE, criteria = TRUE, group = FALSE,
                   error = 0.00001, iter.max = 100, obs.prob= FALSE, kmeans.param = NULL)





Compar  <- data.frame(
  betas.est    = est.eff$Abetas,
  beta.1    = betas1,
  beta.2 =   betas2
)
Compar


################################################################################
#######################Genetic Dataset  ##############################
################################################################################
 
                                                                                                     
library(RobMixReg)
data(CCLE_data)
x<-CCLE_data$X
dim(x)
rr<-paste('row_',rownames(x),sep='')
cc<-paste('col_',colnames(x),sep='')
rownames(x)=rr
colnames(x)=cc
y<-CCLE_data$Y
y[is.na(y)]<-0
names(y)=rownames(x)
sink("nu1")
CCLE_res<-MLM(ml.method="hrmr",x=x,y=y,nit=1,nc=2,max_iter=10)
sink()
CCLE_cofs1=CCLE_res$coff

y<-as.matrix(y)
names(x)<-NULL


#est<-minBIC(y,x,amin=0.09,amax=0.3,nout=20)

est.eff<-mixReg.lasso.effic(y, x, g=2, get.init = TRUE, criteria = TRUE, group = FALSE,
                           error = 0.00000001, iter.max = 1000, obs.prob= FALSE, kmeans.param = NULL)



