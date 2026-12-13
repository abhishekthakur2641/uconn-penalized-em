###Scenario 1
#set.seed(1)
pii <- c(0.3, 0.7)

n <- 200
p <- 10

x <- matrix(runif(n * p, -1, 1), ncol = p)

betas1 <- c(1.5, 2.0, 1.0, 2.5, rep(0, p-4))
betas2 <- c(2.5, -1.5, -2.0, rep(0, p-3))

Sigma1 <- 1
Sigma2 <- 1
shape1 <- 0
shape2 <- 0

mu1 <- x %*% betas1
mu2 <- x %*% betas2

y <- matrix(0, n, 1)
for (i in 1:n) {
  arg1 <- list(mu = mu1[i], sigma2 = Sigma1, shape = shape1, nu = NULL)
  arg2 <- list(mu = mu2[i], sigma2 = Sigma2, shape = shape2, nu = NULL)
  y[i] <- rmix(1, pii, "Normal", list(arg1, arg2))
}

hist(y, breaks = 50)

est.eff <- mixReg.lasso.effic(
  y, x, g = 2, get.init = TRUE, criteria = TRUE, group = FALSE,
  error = 0.00001, iter.max = 100, obs.prob = FALSE, kmeans.param = NULL
)

Compar <- data.frame(
  betas.est = est.eff$Abetas,
  beta.1 = betas1,
  beta.2 = betas2
)
Compar

## Scene 2
library(MASS)

pii <- c(0.3, 0.7)

n <- 200
p <- 10
rho <- 0.6

SigmaX <- outer(1:p, 1:p, function(i, j) rho^abs(i - j))
x <- mvrnorm(n = n, mu = rep(0, p), Sigma = SigmaX)

betas1 <- c(1.5, 2.0, 1.0, 2.5, rep(0, p-4))
betas2 <- c(2.5, -1.5, -2.0, rep(0, p-3))

Sigma1 <- 1
Sigma2 <- 1
shape1 <- 0
shape2 <- 0

mu1 <- x %*% betas1
mu2 <- x %*% betas2

y <- matrix(0, n, 1)
for (i in 1:n) {
  arg1 <- list(mu = mu1[i], sigma2 = Sigma1, shape = shape1, nu = NULL)
  arg2 <- list(mu = mu2[i], sigma2 = Sigma2, shape = shape2, nu = NULL)
  y[i] <- rmix(1, pii, "Normal", list(arg1, arg2))
}

hist(y, breaks = 50)

est.eff2 <- mixReg.lasso.effic(
  y, x, g = 2, get.init = TRUE, criteria = TRUE, group = FALSE,
  error = 0.00001, iter.max = 100, obs.prob = FALSE, kmeans.param = NULL
)

Compar2 <- data.frame(
  betas.est = est.eff2$Abetas,
  beta.1 = betas1,
  beta.2 = betas2
)
Compar2

### Scene 3
library(MASS)

pii <- c(0.3, 0.7)

n <- 200
p <- 20
rho <- 0.6

SigmaX <- outer(1:p, 1:p, function(i, j) rho^abs(i - j))
x <- mvrnorm(n = n, mu = rep(0, p), Sigma = SigmaX)

betas1 <- c(1.5, 1.2, 1.0, 0.8, 0, 0.7, 0, rep(0, p - 7))
betas2 <- c(1.5, 0, 0, 1.0, 1.2, 0, 0.9, rep(0, p - 7))

Sigma1 <- 1
Sigma2 <- 1
shape1 <- 0
shape2 <- 0

mu1 <- x %*% betas1
mu2 <- x %*% betas2

y <- matrix(0, n, 1)
for (i in 1:n) {
  arg1 <- list(mu = mu1[i], sigma2 = Sigma1, shape = shape1, nu = NULL)
  arg2 <- list(mu = mu2[i], sigma2 = Sigma2, shape = shape2, nu = NULL)
  y[i] <- rmix(1, pii, "Normal", list(arg1, arg2))
}

hist(y, breaks = 50)

est.eff3 <- mixReg.lasso.effic(
  y, x, g = 2, get.init = TRUE, criteria = TRUE, group = FALSE,
  error = 0.00001, iter.max = 100, obs.prob = FALSE, kmeans.param = NULL
)

Compar3 <- data.frame(
  betas.est = est.eff3$Abetas,
  beta.1 = betas1,
  beta.2 = betas2
)
Compar3

##Scene 4
pii <- c(0.5, 0.5)

n <- 100
p <- 200

x <- matrix(runif(n * p, -1, 1), ncol = p)

betas1 <- rep(0, p)
betas2 <- rep(0, p)

betas1[1:5] <- c(1.5, 1.2, 1.0, 0.8, 0.7)
betas2[c(1, 4, 5, 6, 7)] <- c(1.5, 1.0, 1.2, 0.9, 0.8)

Sigma1 <- 1
Sigma2 <- 1
shape1 <- 0
shape2 <- 0

mu1 <- x %*% betas1
mu2 <- x %*% betas2

y <- matrix(0, n, 1)
for (i in 1:n) {
  arg1 <- list(mu = mu1[i], sigma2 = Sigma1, shape = shape1, nu = NULL)
  arg2 <- list(mu = mu2[i], sigma2 = Sigma2, shape = shape2, nu = NULL)
  y[i] <- rmix(1, pii, "Normal", list(arg1, arg2))
}

hist(y, breaks = 50)

est.eff4 <- mixReg.lasso.effic(
  y, x, g = 2, get.init = TRUE, criteria = TRUE, group = FALSE,
  error = 0.00001, iter.max = 100, obs.prob = FALSE, kmeans.param = NULL
)

Compar4 <- data.frame(
  betas.est = est.eff4$Abetas,
  beta.1 = betas1,
  beta.2 = betas2
)
head(Compar4, 20)

##scene 4A
pii <- c(0.3, 0.7)

n <- 200
p <- 100

x <- matrix(runif(n * p, -1, 1), ncol = p)
x <- scale(x)

betas1 <- rep(0, p)
betas2 <- rep(0, p)

betas1[1:5] <- c(1.5, 1.2, 1.0, 0.8, 0.7)
betas2[c(1, 4, 5, 6, 7)] <- c(1.5, 1.0, 1.2, 0.9, 0.8)

Sigma1 <- 1
Sigma2 <- 1
shape1 <- 0
shape2 <- 0

mu1 <- x %*% betas1
mu2 <- x %*% betas2

y <- matrix(0, n, 1)
for (i in 1:n) {
  comp <- sample(1:2, 1, prob = pii)
  if (comp == 1) {
    y[i] <- rnorm(1, mean = mu1[i], sd = sqrt(Sigma1))
  } else {
    y[i] <- rnorm(1, mean = mu2[i], sd = sqrt(Sigma2))
  }
}

hist(y, breaks = 50)

est.eff4a <- mixReg.lasso.effic1(
  y, x, g = 2, get.init = TRUE, criteria = TRUE, group = FALSE,
  error = 0.00001, iter.max = 100, obs.prob = FALSE, kmeans.param = NULL
)

Compar4a <- data.frame(
  betas.est = est.eff4a$Abetas,
  beta.1 = betas1,
  beta.2 = betas2
)

head(Compar4a, 20)

##scene 4B
pii <- c(0.3, 0.7)

n <- 100
p <- 200

x <- matrix(runif(n * p, -1, 1), ncol = p)
x <- scale(x)

betas1 <- rep(0, p)
betas2 <- rep(0, p)

betas1[1:8] <- c(1.5, 1.3, 1.1, 1.0, 0.9, 0.8, 0.7, 0.6)
betas2[c(1, 4, 5, 9, 10, 11, 12, 13)] <- c(1.4, 1.1, 1.0, 0.9, 0.8, 0.8, 0.7, 0.6)

Sigma1 <- 1
Sigma2 <- 1
shape1 <- 0
shape2 <- 0

mu1 <- x %*% betas1
mu2 <- x %*% betas2

y <- matrix(0, n, 1)
for (i in 1:n) {
  comp <- sample(1:2, 1, prob = pii)
  if (comp == 1) {
    y[i] <- rnorm(1, mean = mu1[i], sd = sqrt(Sigma1))
  } else {
    y[i] <- rnorm(1, mean = mu2[i], sd = sqrt(Sigma2))
  }
}

hist(y, breaks = 50)

est.eff4b <- mixReg.lasso.effic1(
  y, x, g = 2, get.init = TRUE, criteria = TRUE, group = FALSE,
  error = 0.00001, iter.max = 100, obs.prob = FALSE, kmeans.param = NULL
)

Compar4b <- data.frame(
  betas.est = est.eff4b$Abetas,
  beta.1 = betas1,
  beta.2 = betas2
)

head(Compar4b, 20)
