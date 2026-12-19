# Worked Examples

``` r

library(RTMBdist)
```

## Example 1: Random regression with non-Gaussian data

Our first example is the chicken weight data set, already used in the
`RTMB` Introduction vignette.

We fit the same random regression model, where each chick has its own
intercept and slope parameters that are assumed to be normally
distributed. However, instead of assuming normal errors, we assume that
the observations given the time and chick follow a Box-Cox Cole-Green
(BCCG) distribution, which allows for skewness in the data.

``` r

data(ChickWeight)
```

``` r

parameters <- list(
  mua=0,          # Mean slope
  log_sda=1,      # log-Std of slopes
  mub=0,          # Mean intercept
  log_sdb=1,      # log-Std of intercepts
  log_sigma=0,    # log-Scale of BCCG distribution
  nu = 0.1,       # Skewness of BCCG distribution
  a=rep(0, 50),   # Random slope by chick
  b=rep(5, 50)    # Random intercept by chick
)
```

The joint negative log-likelihood function has the same structure as in
the `RTMB` vignette, but with the normal likelihood replaced by the BCCG
likelihood, and hence also some necessary parameter transformations.

``` r

nll_chick <- function(parms) {
  getAll(ChickWeight, parms, warn=FALSE)
  # Optional (enables extra RTMB features)
  weight <- OBS(weight)
  # Initialise joint negative log likelihood
  nll <- 0
  # Random slopes
  sda <- exp(log_sda); ADREPORT(sda)
  nll <- nll - sum(dnorm(a, mean=mua, sd=sda, log=TRUE))
  # Random intercepts
  sdb <- exp(log_sdb); ADREPORT(sdb)
  nll <- nll - sum(dnorm(b, mean=mub, sd=sdb, log=TRUE))
  # Data
  predWeight <- exp(a[Chick] * Time + b[Chick])
  sigma <- exp(log_sigma); ADREPORT(sigma)
  nll <- nll - sum(dbccg(weight, mu=predWeight, sigma=sigma, nu=nu, log=TRUE))
  # Get predicted weight uncertainties
  ADREPORT(predWeight)
  # Return
  nll
}
```

The model can then again be fitted by constructing the
Laplace-approximated marginal log-likelihood function and optimising
this using any standard numerical optimiser.

``` r

obj_chick <- MakeADFun(nll_chick, parameters, random=c("a", "b"), silent = TRUE)
opt_chick <- nlminb(obj_chick$par, obj_chick$fn, obj_chick$gr)
```

We can use `RTMB`’s automatic simulation capabilities to simulate from
the fitted model and run a check whether the Laplace approximation is
adequate. All of this is done by a simple call to
[`checkConsistency()`](https://rdrr.io/pkg/RTMB/man/TMB-interface.html).

``` r

set.seed(1)
checkConsistency(obj_chick)
#> Parameters used for simulation:
#>         mua     log_sda         mub     log_sdb   log_sigma          nu 
#>  0.07799513 -3.86869405  3.80355961 -2.65747574 -2.32420504  3.44873713 
#> 
#> Test correct simulation (p.value):
#> [1] 0.7383633
#> Simulation appears to be correct
#> 
#> Estimated parameter bias:
#>           mua       log_sda           mub       log_sdb     log_sigma 
#> -0.0001346800  0.0064958230 -0.0001147128 -0.0147141495  0.0042912804 
#>            nu 
#> -0.0836398603
```

Lastly, we can also automatically calculate quantile residuals via
probability integral transform using
[`oneStepPredict()`](https://rdrr.io/pkg/RTMB/man/OSA-residuals.html).

``` r

osa_chick <- oneStepPredict(obj_chick, discrete=FALSE, trace=FALSE)
qqnorm(osa_chick$res); abline(0,1)
```

![](Examples_files/figure-html/residuals-1.png)

We see that this model is still not a great fit but a bit better than
the Gaussian model.

## Example 2: Non-standard random GLM for count data

Our second example is the `InsectSprays` data set. We will fit a GLMM
where the counts are assumed to follow a *generalised* Poisson
distribution, allowing for overdispersion (compared to the standard
Poisson distribution). In the model, we simple include a random effect
for each spray type, to account for the fact that some sprays are more
effective than others.

``` r

data(InsectSprays)
```

``` r

# Creating the model matrix
X <- model.matrix(~ spray - 1, data = InsectSprays)

par <- list(
  beta0 = log(mean(InsectSprays$count)),
  beta = rep(0, length(levels(InsectSprays$spray))),
  log_phi = log(1),
  log_sigma = log(1)
)
dat <- list(
  count = InsectSprays$count,
  spray = InsectSprays$spray,
  X = X
)
```

``` r

nll_insect <- function(par) {
  getAll(par, dat, warn=FALSE)
  count <- OBS(count)
  # Random effect likelihood
  sigma <- exp(log_sigma); ADREPORT(sigma)
  nll <- - sum(dnorm(beta, 0, sigma, log = TRUE))
  # Data likelihood
  lambda <- exp(beta0 + as.numeric(X %*% beta)); ADREPORT(lambda)
  phi <- exp(log_phi); ADREPORT(phi)
  nll <- nll -sum(dgenpois(count, lambda, phi, log = TRUE))
  nll
}
```

``` r

obj_insect <- MakeADFun(nll_insect, par, random = "beta", silent = TRUE)
opt_insect <- nlminb(obj_insect$par, obj_insect$fn, obj_insect$gr)

# Checking if the Laplace approximation is adequate
checkConsistency(obj_insect)
#> Parameters used for simulation:
#>      beta0    log_phi  log_sigma 
#>  1.9751913 -3.8913794 -0.2221668 
#> 
#> Test correct simulation (p.value):
#> [1] 0.605786
#> Simulation appears to be correct
#> 
#> Estimated parameter bias:
#>       beta0     log_phi   log_sigma 
#> -0.01672544  0.03395053 -0.00437216
# Check okay

# Calculating quantile residuals
osa_insect <- oneStepPredict(obj_insect, method = "oneStepGeneric", 
                             discrete=TRUE, trace=FALSE)
qqnorm(osa_insect$res); abline(0,1)
```

![](Examples_files/figure-html/model%20fit3-1.png)

## Example 3: Distributional regression with penalised splines

Our third example covers the dutch boys BMI data set, part of the
`gamlss.data` package. We will fit a distributional regression model
where the location, scale, and skewness parameters of the Box-Cox power
exponential (BCPE) distribution are modelled as smooth functions of age
using penalised splines. The kurtosis parameter will be kept constant.

We start by loading packages that are needed.

``` r

library(gamlss.data)   # Data
library(Matrix)        # Sparse matrices
```

``` r

data(dbbmi)
# Subset for speed
set.seed(1)
ind <- sample(1:nrow(dbbmi), 500)
dbbmi <- dbbmi[ind, ]
```

We use the function `make_matrices()` from package `LaMa` (which uses
`mgcv` internally, and which we call with `LaMa::` rather than attaching
`LaMa`, as it also exports some distributions of the same names as
`RTMBdist`) to conveniently create design and penalty matrices for the
smooth functions. The penalty matrix is converted to a sparse matrix
using the `Matrix` package, to work with `RTMB`’s
[`dgmrf()`](https://rdrr.io/pkg/RTMB/man/MVgauss.html) function. For
convenience, we also create a prediction design matrix for a sequence of
age values, which we will use to get predictions and confidence
intervals for the smooth functions. We bind the two matrices together to
compute the prediction alongside the fitted values inside the
likelihood. Note that this does not introduce overhead because `RTMB`
ignores computations that do not contribute to the final function value.

``` r

k <- 10 # Basis dimension

modmat <- LaMa::make_matrices(~ s(age, bs="cs"), data = dbbmi)
X <- modmat$Z                              # Design matrix
S <- Matrix(modmat$S[[1]], sparse = TRUE)  # Sparse penalty matrix

# Prediction design matrix
x_p <- seq(min(dbbmi$age), max(dbbmi$age), length = 100)
X_p <- predict(modmat, newdata = data.frame(age = x_p))

idx <- 1:nrow(X)
X <- rbind(X, X_p) 
```

The joint negative log-likelihood function computes covariate dependent
location, scale, and skewness parameters using the design matrix and
regression coefficients. The regression coefficients are treated as
random effects with a multivariate normal distribution with zero mean
and a precision matrix that is a scaled version of the penalty matrix,
which is achieved by calling
[`dgmrf()`](https://rdrr.io/pkg/RTMB/man/MVgauss.html) for each of them.
The smoothing parameters are estimated by *restricted maximum
likelihood* (REML), which is achieved by treating them as fixed effects
and integrating out the regression coefficients and other fixed effects
using the Laplace approximation.

``` r

nll_dbbmi <- function(par) {
  getAll(par, dat, warn=FALSE)
  bmi <- OBS(bmi)
  # Calculating response parameters
  mu <- exp(X %*% c(beta0_mu, beta_age_mu))
  mu_p <- mu[-idx,]; mu <- mu[idx,]; ADREPORT(mu_p) # Location
  sigma <- exp(X %*% c(beta0_sigma, beta_age_sigma))
  sigma_p <- sigma[-idx,]; sigma <- sigma[idx,]; ADREPORT(sigma_p) # Scale
  nu <- X %*% c(beta0_nu, beta_age_nu)
  nu_p <- nu[-idx]; nu <- nu[idx,]; ADREPORT(nu_p) # Skewness
  tau <- exp(log_tau); ADREPORT(tau) # Kurtosis
  # Data likelihood: Box-Cox power exponential distribution
  nll <- - sum(dbcpe(bmi, mu, sigma, nu, tau, log=TRUE))
  # Penalised splines as random effects: log likelihood / penalty
  lambda <- exp(log_lambda); REPORT(lambda)
  nll <- nll - dgmrf(beta_age_mu, 0, lambda[1] * S, log=TRUE)
  nll <- nll - dgmrf(beta_age_sigma, 0, lambda[2] * S, log=TRUE)
  nll <- nll - dgmrf(beta_age_nu, 0, lambda[3] * S, log=TRUE)
  nll
}
```

``` r

par <- list(
  beta0_mu = log(18), beta0_sigma = log(0.15),
  beta0_nu = -1, beta_age_mu = rep(0, k-1),
  beta_age_sigma = rep(0, k-1), beta_age_nu = rep(0, k-1),
  log_tau = log(2),
  log_lambda = c(7, 9, 2) # choosing good starting values for a fast fit
)
dat <- list(
  bmi = dbbmi$bmi,
  age = dbbmi$age,
  X = X,
  S = S,
  idx = idx
)
```

As we are using REML, we are integrating out *all* parameters that are
not smoothing parameters `log_lambda`. The model is then fitted by
constructing the Laplace-approximated restricted log-likelihood function
and optimising this.

``` r

# Restricted maximum likelihood (REML) - also integrating out fixed effects
random <- names(par)[names(par) != "log_lambda"]
obj_dbbmi <- MakeADFun(nll_dbbmi, par, random = random, silent = TRUE)
opt_dbbmi <- nlminb(obj_dbbmi$par, obj_dbbmi$fn, obj_dbbmi$gr)
```

We can have access to all
[`ADREPORT()`](https://rdrr.io/pkg/RTMB/man/TMB-interface.html)ed
quantities and their standard deviation using `sdreport()`.

``` r

sdr <- sdreport(obj_dbbmi, ignore.parm.uncertainty = TRUE)
par <- as.list(sdr, "Est", report = TRUE)
par_sd <- as.list(sdr, "Std", report = TRUE)
```

This way, we can easily plot the estimated smooth functions with
confidence intervals and the conditional distribution of BMI given age.

``` r

# Plotting estimated effects
oldpar <- par(mfrow = c(1,3))
plot(x_p, par$mu_p, type = "l", lwd = 2, bty = "n", xlab = "Age", ylab = "Mu")
polygon(c(x_p, rev(x_p)), c(par$mu_p + 2*par_sd$mu_p, rev(par$mu_p - 2*par_sd$mu_p)),
        col = "#00000020", border = "NA")
plot(x_p, par$sigma_p, type = "l", lwd = 2, bty = "n", xlab = "Age", ylab = "Sigma")
polygon(c(x_p, rev(x_p)), c(par$sigma_p + 2*par_sd$sigma_p, rev(par$sigma_p - 2*par_sd$sigma_p)),
        col = "#00000020", border = "NA")
plot(x_p, par$nu_p, type = "l", lwd = 2, bty = "n", xlab = "Age", ylab = "Nu")
polygon(c(x_p, rev(x_p)), c(par$nu_p + 2*par_sd$nu_p, rev(par$nu_p - 2*par_sd$nu_p)),
        col = "#00000020", border = "NA")
```

![](Examples_files/figure-html/effects_plot-1.png)

``` r

par(oldpar)
```

``` r

# Plotting conditional distribution
plot(dbbmi$age, dbbmi$bmi, pch = 16, col = "#00000020",
     xlab = "Age", ylab = "BMI", bty = "n")
lines(x_p, par$mu_p, lwd = 3, col = "deepskyblue")

# Compute quantiles (point estimates)
par <- lapply(par, as.numeric)
ps <- seq(0, 1, length = 8)
ps[1] <- 0.005 # avoid 0 and 1
ps[length(ps)] <- 0.995 # avoid 0 and 1
for(p in ps) {
  q <- qbcpe(p, par$mu_p, par$sigma_p, par$nu_p, par$tau) # quantiles
  lines(x_p, q, col = "deepskyblue")
}
legend("topleft", lwd = c(3, 1), col = "deepskyblue", legend = c("Mean", "Quantiles"), bty = "n")
```

![](Examples_files/figure-html/cond_dist-1.png)

## Example 4: Zero inflation

In this example, we look at the `aep` data set, containing data on the
number of inappropriate days spent in the hospital and the length of a
stay for patients admitted to a hospital in Barcelona. These data have
been analysed by Gange et al. (1996). They fitted a binomial logistic
regression model as well as a beta-binomial regression model, concluding
that the beta-binomial model produced a better fit. Due to the large
number of zeros in the data, we will here also fit a zero-inflated
binomial model and compare the results.

``` r

library(gamlss.data)
head(aep)
#>   los noinap     loglos sex ward year age y.noinap y.failures
#> 1  15      0  0.4054651   2    2   88   0        0         15
#> 2  42     20  1.4350845   2    1   88  18       20         22
#> 3   8      6 -0.2231436   1    1   88  19        6          2
#> 4   9      6 -0.1053605   1    2   88  23        6          3
#> 5   7      0 -0.3566749   1    2   88   2        0          7
#> 6  10      2  0.0000000   2    2   88  -8        2          8
```

We start by fitting the 2 binomial models. We only define one likelihood
function and fix the zero probability to 0 for the binomial model.

``` r

# Defininig the model matrix for the model reported in Gange et al. (1996)
X <- model.matrix(~ age + ward + loglos * year, data = aep)

# (zero-inflated) binomial likelihood
nll_aep <- function(par) {
  getAll(par, dat)
  y <- OBS(y); size <- OBS(size)
  prob <- plogis(X %*% beta); ADREPORT(prob) # linear predictor and link
  zeroprob <- plogis(logit_zeroprob); ADREPORT(zeroprob)
  - sum(dzibinom(y, size, prob, zeroprob, log = TRUE))
}

# Initial parameters
beta_init <- c(-1, rep(0, ncol(X)-1))
names(beta_init) <- colnames(X)
par <- list(beta = beta_init)

dat <- list(
  y = aep$y[,1],
  size = aep$los,
  X = X
)

# Fitting the binomial model (zeroprob fixed at 0)
map <- list(logit_zeroprob = factor(NA)) # fixing at initial value
par$logit_zeroprob <- qlogis(0) # set to zero
obj_aep1 <- MakeADFun(nll_aep, par, silent = TRUE, map = map)
opt_aep1 <- nlminb(obj_aep1$par, obj_aep1$fn, obj_aep1$gr)

# Fitting the zero-inflated binomial model, no parameter restrictions
par$logit_zeroprob <- qlogis(1e-2) # more sensible initial value
obj_aep2 <- MakeADFun(nll_aep, par, silent = TRUE)
opt_aep2 <- nlminb(obj_aep2$par, obj_aep2$fn, obj_aep2$gr)
#> Warning in nlminb(obj_aep2$par, obj_aep2$fn, obj_aep2$gr): NA/NaN function
#> evaluation

# Reporting
sdr_aep1 <- sdreport(obj_aep1)
sdr_aep2 <- sdreport(obj_aep2)

beta1 <- as.list(sdr_aep1, "Est")$beta
beta2 <- as.list(sdr_aep2, "Est")$beta
(zeroprob2 <- as.list(sdr_aep2, "Est", report = TRUE)$zeroprob)
#> [1] 0.4294577

round(rbind(beta1, beta2), 3)
#>       (Intercept)   age  ward2  ward3 loglos year90 loglos:year90
#> beta1      -1.006 0.006 -0.468 -0.615  0.518  0.168        -0.204
#> beta2       0.058 0.009 -0.622 -0.873  0.235 -0.294        -0.087
```

We find that accounting for the zero-inflation somewhat changes the
estimated coefficients. Now we also fit the beta-binomial model. In this
model, the shape parameters are modelled as p_i / \theta_i and (1-p_i) /
\theta_i, where p_i is the covariate-dependent probability for
observation i and \theta_i is a parameter controlling the
overdispersion. The parameter \theta_i is modelled as a function of year
only, exactly as in Gange et al. (1996).

``` r

# Beta-binomial likelihood
nll_aep2 <- function(par) {
  getAll(par, dat)
  y <- OBS(y); size <- OBS(size)
  theta <- plogis(X_theta %*% beta_theta); ADREPORT(theta) # overdispersion parameter
  prob <- plogis(X %*% beta); ADREPORT(prob) # linear predictor and link
  - sum(dbetabinom(y, size, prob / theta, (1-prob) / theta, log = TRUE))
}

# Design matrices
X <- model.matrix(~ ward + loglos + year, data = aep)
X_theta <- model.matrix(~ year, data = aep)

# Initial parameters
beta <- c(-1, rep(0, ncol(X)-1)); names(beta) <- colnames(X)
beta_theta <- c(1, 0); names(beta_theta) <- colnames(X_theta)

par <- list(beta = beta, beta_theta = beta_theta)
dat <- list(
  y = aep$y[,1],
  size = aep$los,
  X = X, 
  X_theta = X_theta
)

obj_aep3 <- MakeADFun(nll_aep2, par, silent = TRUE)
opt_aep3 <- nlminb(obj_aep3$par, obj_aep3$fn, obj_aep3$gr)

sdr_aep3 <- sdreport(obj_aep3)

beta3 <- as.list(sdr_aep3, "Est")$beta

round(beta3, 3)
#> (Intercept)       ward2       ward3      loglos      year90 
#>      -1.126      -0.320      -0.606       0.537       0.295
```

## Example 5: Copulas

For this example, we are modelling the `faithful` data set. It contains
measurements of the waiting time between eruptions and the duration of
the eruption for the Old Faithful geyser in Yellowstone National Park,
Wyoming, USA. We will fit a mixture of two bivariate distributions,
where each component has normal marginal distributions and a Clayton
copula to model the dependence between the two variables.

``` r

data(faithful)
```

Specifying the mixture likelihood using
[`dcopula()`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)
and
[`cclayton()`](https://janolefi.github.io/RTMBdist/reference/cclayton.md)
for the components is straightforward. Each margin is given by
[`marg()`](https://janolefi.github.io/RTMBdist/reference/marg.md), with
the name of its distribution and its parameters; it’s just important to
not confuse mixture components and dimensions.

``` r

nll_copula <- function(par) {
  getAll(par, faithful)
  REPORT(mu1); REPORT(mu2)
  sigma1 <- exp(log_sigma1); REPORT(sigma1) # marginal sds component 1
  sigma2 <- exp(log_sigma2); REPORT(sigma2) # marginal sds component 2
  theta <- exp(log_theta); REPORT(theta) # dependence parameters
  alpha <- exp(log_alpha); REPORT(alpha) # mixture weights
  # Each component: normal margins for waiting and eruptions, joined by a Clayton copula
  ll1 <- dcopula(waiting, eruptions, # f1(x,y)
                 marg("norm", mean = mu1[1], sd = sigma1[1]), marg("norm", mean = mu1[2], sd = sigma1[2]),
                 cclayton(theta[1]), log = TRUE)
  ll2 <- dcopula(waiting, eruptions, # f2(x,y)
                 marg("norm", mean = mu2[1], sd = sigma2[1]), marg("norm", mean = mu2[2], sd = sigma2[2]),
                 cclayton(theta[2]), log = TRUE)
  # alpha * f1(x,y) + (1-alpha) * f2(x,y) on log scale for each obervation
  ll <- logspace_add(log_alpha + ll1, log1p(-alpha) + ll2) 
  - sum(ll) # returning negative sum
}
```

We fit the model as usual, now using reporting to easily extract the
estimated parameters on their natural scale:

``` r

# Initial parameters
par <- list(
  mu1 = c(55, 2), mu2 = c(80, 4),
  log_sigma1 = log(c(10, 1)), log_sigma2 = log(c(10, 1)),
  log_theta = log(c(0.5, 0.5)),
  log_alpha = log(0.5)
)

obj_copula <- MakeADFun(nll_copula, par, silent = TRUE)
opt_copula <- nlminb(obj_copula$par, obj_copula$fn, obj_copula$gr)

mod_copula <- obj_copula$report()

# Extract transformed parameters
mu1    <- mod_copula$mu1
mu2    <- mod_copula$mu2
sigma1 <- mod_copula$sigma1
sigma2 <- mod_copula$sigma2
theta  <- mod_copula$theta
alpha  <- mod_copula$alpha
```

We can plot the result:

``` r

# Scatterplot
plot(faithful$waiting, faithful$eruptions, pch = 20, bty = "n",
     xlab = "Waiting time", ylab = "Eruption time", col = "#00000070")

# Grid for evaluation
xseq <- seq(min(faithful$waiting), max(faithful$waiting), length.out = 80)
yseq <- seq(min(faithful$eruptions), max(faithful$eruptions), length.out = 80)

# Evaluate component densities on grid
f1 <- outer(xseq, yseq, function(x, y) {
  dcopula(x, y, marg("norm", mean = mu1[1], sd = sigma1[1]), marg("norm", mean = mu1[2], sd = sigma1[2]),
          cclayton(theta[1]))
})
f2 <- outer(xseq, yseq, function(x, y) {
  dcopula(x, y, marg("norm", mean = mu2[1], sd = sigma2[1]), marg("norm", mean = mu2[2], sd = sigma2[2]),
          cclayton(theta[2]))
})

# Add contours
contour(xseq, yseq, alpha * f1, add = TRUE, nlevels = 8,
        drawlabels = FALSE, col = "orange", lwd = 2)
contour(xseq, yseq, (1-alpha) * f2, add = TRUE, nlevels = 8,
        drawlabels = FALSE, col = "deepskyblue", lwd = 2)
```

![](Examples_files/figure-html/copula%20results-1.png) Copula models can
also be simulated with RTMB’s
[`simulate()`](https://rdrr.io/r/stats/simulate.html), if the
observations are marked with
[`OBS()`](https://rdrr.io/pkg/RTMB/man/TMB-interface.html). This is
useful for checking a model: simulated data should look like the real
data. Here we fit a single component, i.e. no mixture, and compare
simulated with observed data.

``` r

nll_one <- function(par) {
  getAll(par, faithful)
  waiting <- OBS(waiting); eruptions <- OBS(eruptions) # can be simulated
  -sum(dcopula(waiting, eruptions,
               marg("norm", mean = mu[1], sd = exp(log_sigma[1])),
               marg("norm", mean = mu[2], sd = exp(log_sigma[2])),
               cclayton(exp(log_theta)), log = TRUE))
}
par_one <- list(mu = c(70, 3.5), log_sigma = log(c(13, 1)), log_theta = 0)
obj_one <- MakeADFun(nll_one, par_one, silent = TRUE)
opt_one <- nlminb(obj_one$par, obj_one$fn, obj_one$gr)

set.seed(1)
sim <- obj_one$simulate(opt_one$par) # waiting and eruptions, drawn jointly
plot(faithful$waiting, faithful$eruptions, pch = 20, bty = "n", col = "#00000070",
     xlab = "Waiting time", ylab = "Eruption time")
points(sim$waiting, sim$eruptions, pch = 20, col = "#FF8C0070")
legend("topleft", c("observed", "simulated"), pch = 20, col = c("#00000070", "#FF8C0070"), bty = "n")
```

![](Examples_files/figure-html/copula%20simulation-1.png) The simulated
data form a single cloud, while the observed data have two clusters: one
component is not enough, which is why we used the mixture above.

## Example 6: Animal movement with a circular-linear copula

Hidden Markov models (HMMs) for animal movement usually assume that step
lengths and turning angles are independent given the behavioural state.
Copulas let us drop this assumption. We use GPS tracks of four elk
(Morales et al., 2004) from the `moveHMM` package and the forward
algorithm from `LaMa` for the HMM likelihood.

``` r

elk <- moveHMM::prepData(moveHMM::elk_data, type = "UTM",
                         coordNames = c("Easting", "Northing"))
elk$step <- elk$step / 1000 # step lengths in km
```

In each state, step lengths follow a gamma and turning angles a von
Mises distribution. Many of the elk’s turning angles are close to \pm
\pi, so we fix the mean turning angle at \pi in state 1 (turning back,
as when foraging in a patch) and at 0 in state 2 (travelling).

As the turning angle is circular, standard copulas are not applicable.
Angles of -\pi and \pi are the same, but would be opposite extremes for
the copula.
[`cfold()`](https://janolefi.github.io/RTMBdist/reference/cfold.md)
solves this by measuring each angle by 1 - \|2u - 1\|, where u is the
angle’s distribution function value. Since
[`pvm()`](https://janolefi.github.io/RTMBdist/reference/vm.md) cuts the
circle open opposite to the mean direction, this is 1 for angles at the
mean direction and 0 for angles opposite to it, and it is uniformly
distributed. It is then joined with the step length by a standard
copula, here a Frank copula with state-dependent dependence parameter
\theta_j, while left and right turns are treated alike. Unlike a
Gaussian copula, the Frank copula’s density stays bounded everywhere on
the unit square, which avoids artificial spikes in the conditional
densities below.
[`dcopula()`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)
expects the angle as the first margin.

``` r

nll_elk <- function(par) {
  getAll(par, dat)
  Gamma <- LaMa::tpm(eta); REPORT(Gamma)
  delta <- LaMa::stationary(Gamma)
  mu <- exp(log_mu); REPORT(mu)          # mean step lengths
  sigma <- exp(log_sigma); REPORT(sigma) # step length sds
  kappa <- exp(log_kappa); REPORT(kappa) # angle concentrations around angle_mean
  REPORT(theta) # copula dependence parameters
  allprobs <- matrix(1, length(step), N)
  ind <- which(!is.na(step) & !is.na(angle))
  for(j in 1:N) {
    allprobs[ind, j] <- dcopula(
      angle[ind], step[ind],
      marg("vm", mu = angle_mean[j], kappa = kappa[j]), marg("gamma2", mean = mu[j], sd = sigma[j]),
      copula = cfold(cfrank(theta[j]))
    )
  }
  -LaMa::forward(delta, Gamma, allprobs, trackID = ID)
}
```

Fixing \theta_j = 0 via `map` gives the usual model with conditional
independence, which we fit for comparison. The Frank copula density has
a removable singularity exactly at \theta = 0, so we fix it at a value
close to, but not exactly, zero.

``` r

N <- 2
par <- list(eta = rep(-2, 2), log_mu = log(c(0.35, 3.5)), log_sigma = log(c(0.4, 4.5)),
            angle_mean = c(pi, 0), log_kappa = log(c(0.6, 0.2)), theta = c(1e-6, 1e-6))
dat <- list(step = elk$step, angle = elk$angle, ID = elk$ID, N = N)
map <- list(angle_mean = factor(c(NA,NA)))

obj_ind <- MakeADFun(nll_elk, par, silent = TRUE,
                     map = c(map, list(theta = factor(c(NA, NA)))))
opt_ind <- nlminb(obj_ind$par, obj_ind$fn, obj_ind$gr)
obj_elk <- MakeADFun(nll_elk, par, map = map, silent = TRUE)
opt_elk <- nlminb(obj_elk$par, obj_elk$fn, obj_elk$gr)

mod_ind <- LaMa::report(obj_ind)
#> Warning in LaMa::report(obj_ind): 'LaMa::report' is deprecated.
#> Use 'lama' instead.
#> See help("Deprecated")
mod_elk <- LaMa::report(obj_elk)
#> Warning in LaMa::report(obj_elk): 'LaMa::report' is deprecated.
#> Use 'lama' instead.
#> See help("Deprecated")
c(AIC(mod_ind), AIC(mod_elk)) # independence vs. copula
#> [1] 3769.963 3762.090
round(mod_elk$theta, 2)
#> [1] 0.89 0.51
```

The copula model has a clearly lower AIC. As fixing \theta_1 = \theta_2
= 0 gives the independence model, the models are nested and we can also
use a likelihood ratio test:

``` r

pchisq(2 * (mod_elk$ll - mod_ind$ll), df = 2, lower.tail = FALSE)
#> [1] 0.002641691
```

Both favour the copula model.

To check the fit, we decode the states with the Viterbi algorithm and
plot state-dependent histograms. To see the dependence, we split the
observations of each state into two halves: the turning angles for steps
shorter and longer than the state’s median step length, and the step
lengths for turning angles closer to and farther from the state’s mean
direction than its median. The lines are the corresponding densities
implied by the model, which average the copula density over the half
conditioned on.

``` r

states <- LaMa::viterbi(mod = mod_elk)
ok <- !is.na(elk$step) & !is.na(elk$angle)
cols <- c("orange", "deepskyblue")
v_grid <- seq(0.005, 0.995, by = 0.01)          # grid on (0, 1) to average the copula over
halves <- list(v_grid[v_grid < 0.5], v_grid[v_grid > 0.5])
angle_grid <- seq(-pi, pi, length.out = 200)

oldpar <- par(mfrow = c(2, 2), mar = c(4, 4, 2, 1))
for(j in 1:N) { # turning angles in state j, for steps below and above the state's median
  cop <- cfold(cfrank(mod_elk$theta[j]))
  u <- pvm(angle_grid, par$angle_mean[j], mod_elk$kappa[j])
  sel <- ok & states == j
  long <- pgamma2(elk$step[sel], mod_elk$mu[j], mod_elk$sigma[j]) > 0.5
  hist(elk$angle[sel][!long], breaks = seq(-pi, pi, length.out = 13), prob = TRUE, border = "white",
       col = adjustcolor(cols[1], 0.4), ylim = c(0, 0.5), xlab = "turning angle", main = paste("state", j))
  hist(elk$angle[sel][long], breaks = seq(-pi, pi, length.out = 13), prob = TRUE, border = "white",
       col = adjustcolor(cols[2], 0.4), add = TRUE)
  for(g in 1:2) { # density of the angle given the step is short / long
    c_avg <- rowMeans(sapply(halves[[g]], function(v) exp(cop$logc(u, rep(v, length(u))))))
    lines(angle_grid, c_avg * dvm(angle_grid, par$angle_mean[j], mod_elk$kappa[j]), col = cols[g], lwd = 2)
  }
  legend("top", c("short steps", "long steps"), col = cols, lwd = 2, bty = "n")
}
for(j in 1:N) { # step lengths in state j, for angles far from / close to the state's mean direction
  cop <- cfrank(mod_elk$theta[j]) # after folding, the angle enters as w = 1 - |2u - 1|
  step_grid <- seq(0, qgamma2(0.95, mod_elk$mu[j], mod_elk$sigma[j]), length.out = 201)[-1]
  v <- pgamma2(step_grid, mod_elk$mu[j], mod_elk$sigma[j])
  sel <- ok & states == j
  w <- 1 - abs(2 * pvm(elk$angle[sel], par$angle_mean[j], mod_elk$kappa[j]) - 1)
  close <- w > 0.5
  br <- seq(0, max(elk$step[sel]), length.out = 30)
  hist(elk$step[sel][!close], breaks = br, prob = TRUE, border = "white", col = adjustcolor(cols[1], 0.4),
       xlim = range(step_grid), xlab = "step length (km)", main = paste("state", j))
  hist(elk$step[sel][close], breaks = br, prob = TRUE, border = "white", col = adjustcolor(cols[2], 0.4), add = TRUE)
  for(g in 1:2) {
    c_avg <- rowMeans(sapply(halves[[g]], function(w) exp(cop$logc(rep(w, length(v)), v))))
    lines(step_grid, c_avg * dgamma2(step_grid, mod_elk$mu[j], mod_elk$sigma[j]), col = cols[g], lwd = 2)
  }
  legend("topright", c("far from mean angle", "close to mean angle"), col = cols, lwd = 2, bty = "n")
}
```

![](Examples_files/figure-html/elk%20histograms-1.png)

``` r

par(oldpar)
```

Both dependence parameters are positive: the longer the step, the more
the turning angle concentrates around the state’s mean direction.
Travelling elk go straighter on long steps, and elk in state 1 turn back
more clearly on long steps, i.e. move back and forth.

## Example 7: Multivariate stochastic volatility

This example reproduces one of the `TMB` examples. It fits a
multivariate stochastic volatility model to financial returns data. In
the example given
[here](https://github.com/kaskr/RTMB/blob/master/tmb_examples/sdv_multi.R),
the response distribution is a multivariate Gaussian, with the marginal
variance for each of the three time series being time-varying and
modelled based on a latent volatility process. We generalise the example
to a multivariate t distribution, which typically results in a better
fit to financial returns data, due to the heavier tails.

The data are the first 500 of the 945 observations of the original
example’s
[data](https://github.com/kaskr/RTMB/blob/master/tmb_examples/sdv_multi_data.R),
shipped with the package for speed.

``` r

y <- readRDS(system.file("extdata", "sv_returns.rds", package = "RTMBdist"))
n <- nrow(y); p <- ncol(y)
```

The code below is basically the same as in the original example, but
uses a multivariate t distribution
([`dmvt()`](https://janolefi.github.io/RTMBdist/reference/mvt.md)) in
the data likelihood. Note that the `Cov` matrix is now not actually the
covariance matrix anymore, but only proportional to it.

``` r

# Multivatiate SV model from Table 5 of Skaug and Yu "A flexible and automated likelihood based 
# framework for inference in stochastic volatility models." Computational Statistics & Data Analysis 76 (2014): 642-654.

## Parameter initial guess
par <- list(
  logit_phi  = qlogis(rep(0.97,p)),       # See eqn (12) in Skaug and Yu (2014)
  log_sigma  = log(rep(0.2,p)),           #       ---------||---------
  mu_y       = rep(-0.5,p),               #       ---------||---------
  off_diag_x = rep(0,p),                  #       ---------||---------
  h          = matrix(0,nrow=n,ncol=p),   #       ---------||---------
  log_df     = log(10)                    # this allows for heavier tails
)

# Negative joint likelihood (nll) of data and parameters
nll_svt <- function(par) {
  getAll(par)
  # Optionally mark the observation object
  y <- OBS(y)
  
  # Parameters on natural scale
  sigma <- exp(log_sigma); ADREPORT(sigma)
  phi <- plogis(logit_phi); ADREPORT(phi)
  sigma_init <- sigma / sqrt(1-phi^2)
  df <- exp(log_df); ADREPORT(df)
  ADREPORT(mu_y)
  
  nll <- 0  # Start collecting contributions
  
  # Prior on state variable (h)
  nll <- nll - sum(dnorm(h[1,], 0, sigma_init, log=TRUE))   # Start in stationary distribution
  for(j in 1:p) {
    nll <- nll - sum(dnorm(h[-1,j], phi[j]*h[-n,j], sigma[j], log=TRUE))  # AR(1) process for each dimension
  }
  
  # Parameterizes correlation matrix of X in terms of Cholesky factor
  L <- diag(p)
  L[lower.tri(L)] <- off_diag_x   
  row_norms <- apply(L, 1, function(row) sqrt(sum(row^2)))
  L <- L / row_norms
  R <- L %*% t(L)  # Correlation matrix of X (guarantied positive definite)
  
  # Likelihood of data y given h
  for(i in 1:n){
    sigma_y <- exp(0.5 * (mu_y + h[i,])) # variance depending on state
    Cov <- diag(sigma_y) %*% R %*% diag(sigma_y)
    nll <- nll - sum(dmvt(y[i,], 0, Cov, df, log = TRUE))
  }
  nll
}

obj_svt <- MakeADFun(nll_svt, par, random="h", silent = TRUE)
system.time(
  opt_svt <- nlminb(obj_svt$par, obj_svt$fn, obj_svt$gr)
)
#>    user  system elapsed 
#>  16.126   0.006   5.495
sdr_svt <- sdreport(obj_svt)
summary(sdr_svt, "report")
#>          Estimate Std. Error
#> sigma  0.24472144 0.06401184
#> sigma  0.15456408 0.03552650
#> sigma  0.07634764 0.02432421
#> phi    0.90602178 0.04387371
#> phi    0.95399179 0.02399496
#> phi    0.98631924 0.01066498
#> df    12.00420497 3.86998332
#> mu_y  -1.22180378 0.14038820
#> mu_y  -1.12388150 0.16646042
#> mu_y  -1.05032399 0.24353182
```

## Example 8: Venice sea levels with a latent trend

Annual maxima use only one observation per year. Smith (1986) instead
used the r largest sea levels in each year at Venice, a data set that is
also discussed in Coles (2001, Section 3.5). If the annual maximum
follows a generalised extreme value (GEV) distribution with distribution
function G and density g, the joint density of the r largest values z_1
\geq \dots \geq z_r in a year is f(z_1, \dots, z_r) = G(z_r)
\prod\_{k=1}^r \frac{g(z_k)}{G(z_k)}. This is easy to write with
[`dgev()`](https://janolefi.github.io/RTMBdist/reference/gev.md) and
[`pgev()`](https://janolefi.github.io/RTMBdist/reference/gev.md). Coles
(2001) lets the location parameter increase linearly over time. We
instead let the location \mu_t in year t follow a random walk, \mu_t
\sim N(\mu\_{t-1}, \tau^2), and integrate it out with the Laplace
approximation.

``` r

data(venice, package = "evd")
r <- 5
z <- as.matrix(venice[, 1:r]) # 5 largest sea levels (cm) in each year, 1931-1981
year <- as.numeric(rownames(venice))
```

``` r

nll_venice <- function(par) {
  getAll(par)
  sigma <- exp(log_sigma); ADREPORT(sigma)
  # random walk for the location
  nll <- -sum(dnorm(mu[-1], mu[-length(mu)], exp(log_tau), log = TRUE))
  # joint density of the r largest values in each year
  M <- mu[row(z)]
  nll <- nll - sum(dgev(z, M, sigma, xi, log = TRUE) - pgev(z, M, sigma, xi, log.p = TRUE))
  nll - sum(pgev(z[, r], mu, sigma, xi, log.p = TRUE))
}
```

``` r

par <- list(mu = rep(mean(z[, r]), nrow(z)), log_sigma = log(10), xi = 0, log_tau = log(2))
obj_venice <- MakeADFun(nll_venice, par, random = "mu", silent = TRUE)
opt_venice <- nlminb(obj_venice$par, obj_venice$fn, obj_venice$gr)
sdr_venice <- sdreport(obj_venice)
summary(sdr_venice, "fixed")
#>             Estimate Std. Error
#> log_sigma 2.41669891 0.08017962
#> xi        0.02164634 0.05943698
#> log_tau   1.55895637 0.31535526
```

The shape parameter \xi is close to zero, i.e. the Gumbel case. As the r
values in a year are not independent GEV draws,
[`checkConsistency()`](https://rdrr.io/pkg/RTMB/man/TMB-interface.html)
cannot be used here, but
[`laplace_check()`](https://janolefi.github.io/RTMBdist/reference/laplace_check.md)
can:

``` r

set.seed(1)
laplace_check(obj_venice)
#> Laplace approximation check (importance sampling)
#> =================================================
#> Monte Carlo samples:         1000
#> 
#> Log marginal likelihood
#>   Laplace:                   -700.78
#>   Importance sampling:       -700.67   (unbiased; should match Laplace)
#>   Bias (IS - Laplace):       0.1159   (log scale; 0 = exact)
#>     likelihood ratio:        1.123   (exp(bias); 1 = no error)
#>     relative to log-lik:     1.7e-04   (0 = exact)
#> 
#> Diagnostics
#>   SD of log-weights:         0.9359   (0 = exact; grows with non-Gaussianity and dimension)
#>   Effective sample size:     43.7%   (100% = ideal; low may reflect high dimension)
#> 
#> Plausible, but the check is only moderately reliable; interpret with caution.
```

The importance sampling estimate of the marginal log-likelihood differs
from the Laplace approximation by only about 0.1.

``` r

mu_hat <- summary(sdr_venice, "random")
matplot(year, z, pch = 16, col = adjustcolor("grey40", 0.4), xlab = "year", ylab = "sea level (cm)")
polygon(c(year, rev(year)), c(mu_hat[, 1] - 2 * mu_hat[, 2], rev(mu_hat[, 1] + 2 * mu_hat[, 2])),
        col = adjustcolor("orange", 0.3), border = NA)
lines(year, mu_hat[, 1], col = "orange", lwd = 2)
```

![](Examples_files/figure-html/venice%20plot-1.png)

The estimated location rises by about 25 cm over the 50 years, but not
linearly: mainly around 1960 and again at the end of the 1970s.

## Example 9: Earthquake aftershocks with the ETAS model

Earthquakes trigger aftershocks, which trigger further aftershocks. The
epidemic-type aftershock sequence (ETAS) model of Ogata (1988) describes
this as a self-exciting point process with conditional intensity
\lambda(t) = \mu + \sum\_{t_i \< t} K e^{\alpha (m_i - m_0)} g(t - t_i),
where \mu is the background rate, each earlier event with magnitude m_i
above the threshold m_0 triggers on average K e^{\alpha (m_i - m_0)}
direct aftershocks, and g is the Omori-Utsu law g(t) = (p - 1) c^{p - 1}
(t + c)^{-p} for the decay of aftershock rates. This g is the density of
a Lomax distribution with scale c and shape p - 1. The log-likelihood of
a point process observed on \[0, T\] is \sum_j \log \lambda(t_j) -
\int_0^T \lambda(t) \\ dt, and the integral is \mu T + \sum_i K
e^{\alpha (m_i - m_0)} G(T - t_i), where G is the Lomax distribution
function. Hence
[`dlomax()`](https://janolefi.github.io/RTMBdist/reference/genbeta2.md)
and
[`plomax()`](https://janolefi.github.io/RTMBdist/reference/genbeta2.md)
give the whole likelihood. For the magnitudes above m_0, the
Gutenberg-Richter law is an exponential distribution, which we
generalise to a generalised Pareto distribution
([`dgpd()`](https://janolefi.github.io/RTMBdist/reference/gpd.md)).

We use the Italian earthquake catalogue from the `ETAS` package, which
covers 2005 to 2013 and contains the L’Aquila (2009) and Emilia (2012)
sequences. We keep shallow events with magnitude at least 3.5. The sum
over earlier events is computed for all pairs of events at once and
summed up with a sparse matrix.

``` r

data(italy.quakes, package = "ETAS")
```

``` r

library(Matrix)
m0 <- 3.5
eq <- subset(italy.quakes, mag >= m0 & depth < 40)
time <- as.POSIXct(paste(eq$date, eq$time), tz = "UTC")
t <- as.numeric(difftime(time, min(time), units = "days"))
n <- length(t)

pairs <- which(outer(t, t, "<"), arr.ind = TRUE) # row: earlier event, col: later event
dat <- list(t = t, m = eq$mag - m0, Tend = max(t) + 1, parent = pairs[, 1],
            dt = t[pairs[, 2]] - t[pairs[, 1]],
            S = sparseMatrix(pairs[, 2], seq_len(nrow(pairs)), x = 1, dims = c(n, nrow(pairs))))
```

``` r

nll_etas <- function(par) {
  getAll(par, dat)
  mu <- exp(log_mu); c <- exp(log_c); p <- 1 + exp(log_pm1)
  ADREPORT(p); ADREPORT(c)
  prod <- exp(log_K + alpha * m) # expected number of direct aftershocks of each event
  branching <- mean(prod); ADREPORT(branching)
  # intensity at each event: background + aftershocks of all earlier events
  lambda <- mu + drop(S %*% (prod[parent] * dlomax(dt, c, p - 1))); REPORT(lambda)
  # integral of the intensity over [0, Tend]
  Lambda <- mu * Tend + sum(prod * plomax(Tend - t, c, p - 1))
  -sum(log(lambda)) + Lambda - sum(dgpd(m, 0, exp(log_sigma), xi, log = TRUE))
}
```

``` r

par <- list(log_mu = log(0.1), log_K = log(0.2), alpha = 1, log_c = log(0.01),
            log_pm1 = log(0.1), log_sigma = log(0.4), xi = 0)
obj_etas <- MakeADFun(nll_etas, par, silent = TRUE)
opt_etas <- nlminb(obj_etas$par, obj_etas$fn, obj_etas$gr)
summary(sdreport(obj_etas), "report")
#>              Estimate  Std. Error
#> p         1.072850297 0.044592819
#> c         0.007284232 0.003298058
#> branching 0.828331568 0.351130574
```

Aftershock rates decay with p \approx 1.07, and the branching ratio, the
average number of direct aftershocks per event, is about 0.8. Fixing K
to (practically) zero gives a homogeneous Poisson process, which fits
much worse:

``` r

obj_pois <- MakeADFun(nll_etas, modifyList(par, list(log_K = -30)), silent = TRUE,
                      map = list(log_K = factor(NA), alpha = factor(NA), log_c = factor(NA), log_pm1 = factor(NA)))
opt_pois <- nlminb(obj_pois$par, obj_pois$fn, obj_pois$gr)
c(Poisson = 2 * opt_pois$objective + 2 * 3, ETAS = 2 * opt_etas$objective + 2 * 7) # AIC
#>  Poisson     ETAS 
#> 3167.540 2084.784
```

``` r

oldpar <- par(mfrow = c(2, 1), mar = c(2, 4, 1, 1))
plot(time, eq$mag, type = "h", col = "grey40", xlab = "", ylab = "magnitude")
plot(time, obj_etas$report()$lambda, type = "l", log = "y", xlab = "", ylab = "events per day")
```

![](Examples_files/figure-html/etas%20plot-1.png)

``` r

par(oldpar)
```

## Example 10: Pooling the polls

Opinion polls are noisy, and polling houses differ systematically (house
effects). Jackman (2005) pooled the polls between the 2004 and 2007
Australian federal elections with a latent daily voting intention
following a random walk. We do the same for Labor’s (ALP) share of the
vote for the two major parties, \pi_t: \text{logit}(\pi_t) follows a
random walk that starts at the 2004 election result, and the number of
ALP voters among the major-party voters in a poll by house h on day t is
beta-binomial with mean \text{logit}^{-1}(\text{logit}(\pi_t) +
\delta_h). The beta-binomial
([`dbetabinom()`](https://janolefi.github.io/RTMBdist/reference/betabinom.md))
allows for more variation than sampling error alone. Because the walk
starts at an actual election result, the house effects \delta_h measure
the bias of each house, and the 2007 result is left as an out-of-sample
check.

``` r

data(AustralianElectionPolling, package = "pscl")
data(AustralianElections, package = "pscl")
```

``` r

polls <- AustralianElectionPolling
res <- subset(AustralianElections, date %in% as.Date(c("2004-10-09", "2007-11-24")))
alp_share <- with(res, ALP / (ALP + LP + NP)) # ALP share of the major-party vote
day0 <- as.Date("2004-10-09")
ndays <- as.numeric(as.Date("2007-11-24") - day0) + 1
dat <- with(polls, list(
  alp = round(ALP / 100 * sampleSize), major = round((ALP + Lib + Nat) / 100 * sampleSize),
  day = as.numeric(startDate + (endDate - startDate) / 2 - day0) + 1,
  house = as.integer(org), start = qlogis(alp_share[1])
))
```

``` r

nll_polls <- function(par) {
  getAll(par, dat)
  alp <- OBS(alp)
  # random walk of the logit ALP share, starting at the 2004 result
  nll <- -sum(dnorm(eta, c(start, eta[-ndays]), exp(log_tau), log = TRUE))
  p <- plogis(eta[day] + delta[house])
  phi <- exp(log_phi)
  alp_2007 <- plogis(eta[ndays]); ADREPORT(alp_2007)
  nll - sum(dbetabinom(alp, major, phi * p, phi * (1 - p), log = TRUE))
}
```

``` r

par <- list(eta = rep(dat$start, ndays), log_tau = log(0.01), delta = rep(0, 5), log_phi = log(500))
obj_polls <- MakeADFun(nll_polls, par, random = "eta", silent = TRUE)
opt_polls <- nlminb(obj_polls$par, obj_polls$fn, obj_polls$gr)
sdr_polls <- sdreport(obj_polls)
summary(sdr_polls, "report")
#>           Estimate Std. Error
#> alp_2007 0.5273302 0.02124246
alp_share[2] # actual 2007 result
#> [1] 0.5075465
```

The model predicts 52.7% for the 2007 election with a standard error of
about two percentage points. The actual result was 50.8%. In percentage
points around 50%, the house effects are

``` r

setNames(round(100 * (plogis(opt_polls$par[names(opt_polls$par) == "delta"]) - 0.5), 1), levels(polls$org))
#>        Galaxy   Morgan, F2F      Newspoll       Nielsen Morgan, Phone 
#>          -2.5           1.6          -0.3          -0.2           0.1
```

so Galaxy leaned towards the Coalition and Morgan’s face-to-face polls
towards Labor.

``` r

eta_hat <- summary(sdr_polls, "random")
dates <- day0 + seq_len(ndays) - 1
plot(day0 + dat$day - 1, 100 * dat$alp / dat$major, pch = 16, cex = 0.7, col = adjustcolor(dat$house, 0.6),
     ylim = c(35, 65), xlab = "", ylab = "ALP share of major-party vote (%)")
polygon(c(dates, rev(dates)), 100 * plogis(c(eta_hat[, 1] - 2 * eta_hat[, 2], rev(eta_hat[, 1] + 2 * eta_hat[, 2]))),
        col = adjustcolor("orange", 0.3), border = NA)
lines(dates, 100 * plogis(eta_hat[, 1]), col = "orange", lwd = 2)
points(as.Date(c("2004-10-09", "2007-11-24")), 100 * alp_share, pch = 4, cex = 2, lwd = 3)
legend("bottomright", levels(polls$org), col = 1:5, pch = 16, bty = "n")
```

![](Examples_files/figure-html/polls%20plot-1.png)

The jump at the end of 2006 coincides with Kevin Rudd becoming leader of
the Labor party.
