# List of distributions

Note that some famous non-standard distributions (Tweedie, SHASHo,
COM-Pois, Cauchy) are already implemented in `RTMB`; check the
distributions listed
[here](https://kaskr.r-universe.dev/RTMB/doc/manual.html#Distributions).

## Continuous distributions

- [`bccg(mu, sigma, nu)`](https://janolefi.github.io/RTMBdist/reference/bccg.md):
  Box-Cox Cole and Green distribution parameterised by location `mu`,
  scale `sigma`, and skewness `nu`

- [`bcpe(mu, sigma, nu, tau)`](https://janolefi.github.io/RTMBdist/reference/bcpe.md):
  Box-Cox power exponential distribution parameterised by location `mu`,
  scale `sigma`, `nu`, and `tau`

- [`bct(mu, sigma, nu, tau)`](https://janolefi.github.io/RTMBdist/reference/bct.md):
  Box-Cox t-distribution parameterised by location `mu`, scale `sigma`,
  skewness `nu`, and degrees of freedom `tau`

- [`betaprime(shape1, shape2)`](https://janolefi.github.io/RTMBdist/reference/betaprime.md):
  Beta prime distribution parameterised in terms of `shape1` and
  `shape2` of the corresponding Beta distribution

- [`beta2(mu, phi)`](https://janolefi.github.io/RTMBdist/reference/beta2.md):
  Beta distribution reparameterised by mean `mu` and precision `phi`

- [`bhatt(mu, sigma, a)`](https://janolefi.github.io/RTMBdist/reference/bhatt.md):
  Bhattacharjee distribution, the sum of a uniform distribution on
  `mu - a` to `mu + a` and a normal distribution with standard deviation
  `sigma`

- [`bisa(scale, shape)`](https://janolefi.github.io/RTMBdist/reference/bisa.md):
  Birnbaum-Saunders (fatigue life) distribution parameterised by scale
  `scale` (equal to the median) and shape `shape`

- [`card(mu, rho)`](https://janolefi.github.io/RTMBdist/reference/card.md):
  Cardioid distribution parameterised by mean direction `mu` and
  concentration `rho`

- [`exgauss(mu, sigma, lambda)`](https://janolefi.github.io/RTMBdist/reference/exgauss.md):
  Exponentially modified Gaussian distribution parameterised by location
  `mu`, scale `sigma`, and rate `lambda`

- [`foldnorm(mu, sigma)`](https://janolefi.github.io/RTMBdist/reference/foldnorm.md):
  Folded normal distribution parameterised by location `mu` and scale
  `sigma`

- [`frechet(mu, sigma, alpha)`](https://janolefi.github.io/RTMBdist/reference/frechet.md):
  Frechet distribution parameterised by location `mu`, scale `sigma`,
  and shape `alpha`

- [`gamma2(mean, sd)`](https://janolefi.github.io/RTMBdist/reference/gamma2.md):
  Gamma distribution reparameterised by mean and standard deviation

- [`genbeta(mu, sigma, nu, tau)`](https://janolefi.github.io/RTMBdist/reference/genbeta.md):
  Generalised beta distribution of the first kind (GB1) on the unit
  interval, parameterised by location `mu`, scale `sigma`, and shapes
  `nu` and `tau`

- [`genbeta2(scale, shape1, shape2, shape3)`](https://janolefi.github.io/RTMBdist/reference/genbeta2.md):
  Generalised beta distribution of the second kind (GB2) parameterised
  by scale `scale` and shapes `shape1`, `shape2` and `shape3`

- [`dagum(scale, shape1, shape2)`](https://janolefi.github.io/RTMBdist/reference/genbeta2.md):
  Dagum distribution, the GB2 with `shape3 = 1`

- [`sinmad(scale, shape1, shape3)`](https://janolefi.github.io/RTMBdist/reference/genbeta2.md):
  Singh-Maddala (Burr XII) distribution, the GB2 with `shape2 = 1`

- [`lomax(scale, shape3)`](https://janolefi.github.io/RTMBdist/reference/genbeta2.md):
  Lomax (Pareto II) distribution, the GB2 with `shape1 = shape2 = 1`

- [`gengamma(mu, sigma, nu)`](https://janolefi.github.io/RTMBdist/reference/gengamma.md):
  Generalised gamma distribution parameterised by location `mu`, scale
  `sigma`, and skewness `nu`

- [`gev(mu, sigma, xi)`](https://janolefi.github.io/RTMBdist/reference/gev.md):
  Generalised extreme value distribution parameterised by location `mu`,
  scale `sigma`, and shape `xi`

- [`gpd(mu, sigma, xi)`](https://janolefi.github.io/RTMBdist/reference/gpd.md):
  Generalised Pareto distribution parameterised by threshold `mu`, scale
  `sigma`, and shape `xi`

- [`gompertz(eta, b)`](https://janolefi.github.io/RTMBdist/reference/gompertz.md):
  Gompertz distribution parameterised by shape `eta` and rate `b`

- [`gumbel(location, scale)`](https://janolefi.github.io/RTMBdist/reference/gumbel.md):
  Gumbel distribution parameterised by `location` and `scale`

- [`halfcauchy(sigma)`](https://janolefi.github.io/RTMBdist/reference/halfcauchy.md):
  Half-Cauchy distribution parameterised by scale `sigma`, a standard
  weakly informative prior for hierarchical standard deviations

- [`halft(df, sigma)`](https://janolefi.github.io/RTMBdist/reference/halft.md):
  Half-t distribution parameterised by degrees of freedom `df` and scale
  `sigma`

- [`invchisq(df, scale)`](https://janolefi.github.io/RTMBdist/reference/invchisq.md):
  Inverse Chi-squared distribution parameterised by degrees of freedom
  `df` and optional `scale`

- [`invgamma(shape, rate, scale)`](https://janolefi.github.io/RTMBdist/reference/invgamma.md):
  Inverse gamma distribution parameterised by `shape` and either `rate`
  or `scale` of the corresponding gamma distribution

- [`invgauss(mean, shape)`](https://janolefi.github.io/RTMBdist/reference/invgauss.md):
  Inverse Gaussian distribution parameterised by mean and shape

- [`jsu(mu, sigma, nu, tau)`](https://janolefi.github.io/RTMBdist/reference/jsu.md):
  Johnson SU distribution parameterised by location `mu`, scale `sigma`,
  skewness `nu`, and kurtosis `tau`

- [`jsu2(mu, sigma, nu, tau)`](https://janolefi.github.io/RTMBdist/reference/jsu.md):
  Johnson SU distribution reparameterised by mean `mu`, standard
  deviation `sigma`, skewness `nu`, and kurtosis `tau`

- [`kumar(a, b)`](https://janolefi.github.io/RTMBdist/reference/kumar.md):
  Kumaraswamy distribution parameterised by shape parameters `a` and `b`

- [`laplace(mu, b)`](https://janolefi.github.io/RTMBdist/reference/laplace.md):
  Laplace distribution parameterised by location `mu` and scale `b`

- [`llogis(alpha, beta)`](https://janolefi.github.io/RTMBdist/reference/llogis.md):
  Log-logistic distribution parameterised by scale `alpha` (equal to the
  median) and shape `beta`

- [`oibeta(shape1, shape2, oneprob)`](https://janolefi.github.io/RTMBdist/reference/oibeta.md):
  One-inflated beta distribution parameterised by shape parameters
  `shape1`, `shape2` and one-probability `oneprob`

- [`oibeta2(mu, phi, oneprob)`](https://janolefi.github.io/RTMBdist/reference/oibeta2.md):
  One-inflated beta distribution reparameterised by mean `mu`, precision
  `phi`, and one-probability `oneprob`

- [`ordbeta(mu, phi, cut0, cut1)`](https://janolefi.github.io/RTMBdist/reference/ordbeta.md):
  Ordered beta distribution for proportions with exact zeros and ones,
  parameterised by mean `mu` and precision `phi` of the beta part, and
  cutpoints `cut0` and `cut1` on the logit scale

- [`pareto(mu)`](https://janolefi.github.io/RTMBdist/reference/pareto.md):
  Pareto distribution parameterised by `mu`

- [`powerexp(mu, sigma, nu)`](https://janolefi.github.io/RTMBdist/reference/powerexp.md):
  Power exponential distribution parameterised by mean `mu`, standard
  deviation `sigma` and shape `nu`

- [`powerexp2(mu, sigma, nu)`](https://janolefi.github.io/RTMBdist/reference/powerexp.md):
  Power exponential distribution reparameterised by location `mu`, scale
  `sigma` and shape `nu`

- [`pgweibull(scale, shape, powershape)`](https://janolefi.github.io/RTMBdist/reference/pgweibull.md):
  Power generalised Weibull distribution parameterised by `scale`,
  `shape` and `powershape`

- [`skewnorm(xi, omega, alpha)`](https://janolefi.github.io/RTMBdist/reference/skewnorm.md):
  Skew normal distribution parameterised by location `xi`, scale `omega`
  and skewness `alpha`

- [`skewnorm2(mean, sd, alpha)`](https://janolefi.github.io/RTMBdist/reference/skewnorm2.md):
  Skew normal distribution reparameterised by mean, standard deviation
  and skewness `alpha`

- [`skewt(mu, sigma, skew, df)`](https://janolefi.github.io/RTMBdist/reference/skewt.md):
  Skew t-distribution parameterised by location `mu`, scale `sigma`,
  skewness `skew` and degrees of freedom `df`

- [`skewt2(mean, sd, skew, df)`](https://janolefi.github.io/RTMBdist/reference/skewt2.md):
  Skew t-distribution reparameterised by mean, standard deviation,
  skewness `skew` and degrees of freedom `df`

- [`truncnorm(mean, sd, min, max)`](https://janolefi.github.io/RTMBdist/reference/truncnorm.md):
  Truncated normal distribution parameterised by mean, standard
  deviation, lower bound `min` and upper bound `max`

- [`trunct(df, min, max)`](https://janolefi.github.io/RTMBdist/reference/trunct.md):
  Truncated t-distribution parameterised by degrees of freedom `df`,
  lower bound `min` and upper bound `max`

- [`trunct2(df, mu, sigma, min, max)`](https://janolefi.github.io/RTMBdist/reference/trunct.md):
  Truncated t-distribution parameterised location `mu`, scale `sigma`,
  degrees of freedom `df`, lower bound `min` and upper bound `max`

- [`t2(mu, sigma, df)`](https://janolefi.github.io/RTMBdist/reference/t2.md):
  Non-central and scaled t-distribution parameterised by location `mu`,
  scale `sigma` and degrees of freedom `df`

- [`vm(mu, kappa)`](https://janolefi.github.io/RTMBdist/reference/vm.md):
  Von Mises distribution parameterised by mean direction `mu` and
  concentration `kappa`

- [`wrpcauchy(mu, rho)`](https://janolefi.github.io/RTMBdist/reference/wrpcauchy.md):
  Wrapped Cauchy distribution parameterised by mean direction `mu` and
  concentration `rho`

- [`wrpnorm(mu, sigma)`](https://janolefi.github.io/RTMBdist/reference/wrpnorm.md):
  Wrapped normal distribution parameterised by mean direction `mu` and
  standard deviation `sigma` of the unwrapped normal

- [`zibeta(shape1, shape2, zeroprob)`](https://janolefi.github.io/RTMBdist/reference/zibeta.md):
  Zero-inflated beta distribution parameterised by shape parameters
  `shape1`, `shape2` and zero-probability `zeroprob`

- [`zibeta2(mu, phi, zeroprob)`](https://janolefi.github.io/RTMBdist/reference/zibeta2.md):
  Zero-inflated beta distribution reparameterised by mean `mu`,
  precision `phi`, and zero-probability `zeroprob`

- [`zigamma(shape, scale, zeroprob)`](https://janolefi.github.io/RTMBdist/reference/zigamma.md):
  Zero-inflated gamma distribution parameterised by shape, scale, and
  zero-probability `zeroprob`

- [`zigamma2(mean, sd, zeroprob)`](https://janolefi.github.io/RTMBdist/reference/zigamma2.md):
  Zero-inflated gamma distribution reparameterised by mean, standard
  deviation, and zero-probability `zeroprob`

- [`ziinvgauss(mean, shape, zeroprob)`](https://janolefi.github.io/RTMBdist/reference/ziinvgauss.md):
  Zero-inflated inverse Gaussian distribution parameterised by mean,
  shape, and zero-probability `zeroprob`

- [`zilnorm(meanlog, sdlog, zeroprob)`](https://janolefi.github.io/RTMBdist/reference/zilnorm.md):
  Zero-inflated log normal distribution parameterised by meanlog, sdlog,
  and zero-probability `zeroprob`

- [`ziweibull(shape, scale, zeroprob)`](https://janolefi.github.io/RTMBdist/reference/ziweibull.md):
  Zero-inflated Weibull distribution parameterised by shape, scale, and
  zero-probability `zeroprob`

- [`zoibeta(shape1, shape2, zeroprob, oneprob)`](https://janolefi.github.io/RTMBdist/reference/zoibeta.md):
  Zero- and one-inflated beta distribution parameterised by shape
  parameters `shape1`, `shape2`, zero-probability `zeroprob` and
  one-probability `oneprob`

- [`zoibeta2(mu, phi, zeroprob, oneprob)`](https://janolefi.github.io/RTMBdist/reference/zoibeta2.md):
  Zero- and one-inflated beta distribution reparameterised by mean `mu`,
  precision `phi`, zero-probability `zeroprob` and one-probability
  `oneprob`

## Discrete distributions

- [`bell(theta)`](https://janolefi.github.io/RTMBdist/reference/bell.md):
  Bell distribution for overdispersed counts, parameterised by `theta`

- [`bell2(mu)`](https://janolefi.github.io/RTMBdist/reference/bell2.md):
  Bell distribution reparameterised by mean `mu`

- [`betabinom(size, shape1, shape2)`](https://janolefi.github.io/RTMBdist/reference/betabinom.md):
  Beta-binomial distribution parameterised by size `size`, shape
  parameters `shape1` and `shape2`

- [`bnbinom(size, shape1, shape2)`](https://janolefi.github.io/RTMBdist/reference/bnbinom.md):
  Beta-negative binomial distribution parameterised by `size` and the
  shape parameters `shape1` and `shape2` of the beta prior

- [`bnbinom2(mu, sigma, nu)`](https://janolefi.github.io/RTMBdist/reference/bnbinom2.md):
  Beta-negative binomial distribution reparameterised by mean `mu` and
  dispersion parameters `sigma` and `nu`

- [`waring(mu, sigma)`](https://janolefi.github.io/RTMBdist/reference/waring.md):
  Waring (beta-geometric) distribution parameterised by mean `mu` and
  dispersion `sigma`

- [`yules(shape)`](https://janolefi.github.io/RTMBdist/reference/yules.md):
  Yule-Simon distribution parameterised by `shape`, supported on the
  positive integers

- [`combinom(size, prob, nu)`](https://janolefi.github.io/RTMBdist/reference/combinom.md):
  Conway-Maxwell-binomial distribution parameterised by size `size`,
  success probability `prob` and dispersion `nu`

- [`genpois(lambda, phi)`](https://janolefi.github.io/RTMBdist/reference/genpois.md):
  Generalised Poisson distribution parameterised by mean `lambda` and
  dispersion `phi`

- [`nbinom2(mu, size)`](https://janolefi.github.io/RTMBdist/reference/nbinom2.md):
  Negative binomial distribution reparameterised by mean `mu` and size
  `size`

- [`pig(mu, sigma)`](https://janolefi.github.io/RTMBdist/reference/pig.md):
  Poisson-inverse Gaussian distribution parameterised by mean `mu` and
  dispersion `sigma`

- [`sichel(mu, sigma, nu)`](https://janolefi.github.io/RTMBdist/reference/sichel.md):
  Sichel distribution parameterised by mean `mu`, dispersion `sigma` and
  shape `nu`

- [`skellam(mu1, mu2)`](https://janolefi.github.io/RTMBdist/reference/skellam.md):
  Skellam distribution parameterised by Poisson means `mu1` and `mu2`

- [`zibinom(size, prob, zeroprob)`](https://janolefi.github.io/RTMBdist/reference/zibinom.md):
  Zero-inflated binomial distribution parameterised by size `size`,
  success probability `prob` and zero-probability `zeroprob`

- [`zinbinom(size, prob, zeroprob)`](https://janolefi.github.io/RTMBdist/reference/zinbinom.md):
  Zero-inflated negative binomial distribution parameterised by size
  `size`, success probability `prob` and zero-probability `zeroprob`

- [`zinbinom2(mu, size, zeroprob)`](https://janolefi.github.io/RTMBdist/reference/zinbinom2.md):
  Zero-inflated negative binomial distribution reparameterised by mean
  `mu`, size `size` and zero-probability `zeroprob`

- [`hbetabinom(size, shape1, shape2, zeroprob)`](https://janolefi.github.io/RTMBdist/reference/hbetabinom.md):
  Hurdle (zero-altered) beta-binomial distribution

- [`hbinom(size, prob, zeroprob)`](https://janolefi.github.io/RTMBdist/reference/hbinom.md):
  Hurdle (zero-altered) binomial distribution parameterised by `size`,
  `prob` and the probability of a zero `zeroprob`

- [`hnbinom(size, prob, zeroprob)`](https://janolefi.github.io/RTMBdist/reference/hnbinom.md):
  Hurdle (zero-altered) negative binomial distribution parameterised by
  `size`, `prob` and the probability of a zero `zeroprob`

- [`hnbinom2(mu, size, zeroprob)`](https://janolefi.github.io/RTMBdist/reference/hnbinom2.md):
  Hurdle (zero-altered) negative binomial distribution reparameterised
  by the untruncated mean `mu`, `size` and the probability of a zero
  `zeroprob`

- [`hgeom(prob, zeroprob)`](https://janolefi.github.io/RTMBdist/reference/hgeom.md):
  Hurdle (zero-altered) geometric distribution

- [`hpois(lambda, zeroprob)`](https://janolefi.github.io/RTMBdist/reference/hpois.md):
  Hurdle (zero-altered) Poisson distribution parameterised by the
  Poisson mean `lambda` and the probability of a zero `zeroprob`

- [`zibetabinom(size, shape1, shape2, zeroprob)`](https://janolefi.github.io/RTMBdist/reference/zibetabinom.md):
  Zero-inflated beta-binomial distribution

- [`geom.ad(prob)`](https://janolefi.github.io/RTMBdist/reference/geom.ad.md):
  AD-compatible geometric density and distribution function
  ([`dgeom.ad()`](https://janolefi.github.io/RTMBdist/reference/geom.ad.md),
  [`pgeom.ad()`](https://janolefi.github.io/RTMBdist/reference/geom.ad.md));
  `stats`’ own
  [`dgeom()`](https://rdrr.io/r/stats/Geometric.html)/[`pgeom()`](https://rdrr.io/r/stats/Geometric.html)
  are left untouched

- [`zigeom(prob, zeroprob)`](https://janolefi.github.io/RTMBdist/reference/zigeom.md):
  Zero-inflated geometric distribution

- [`zipois(lambda, zeroprob)`](https://janolefi.github.io/RTMBdist/reference/zipois.md):
  Zero-inflated Poisson distribution parameterised by rate `lambda` and
  zero-probability `zeroprob`

- [`ztbetabinom(size, shape1, shape2)`](https://janolefi.github.io/RTMBdist/reference/ztbetabinom.md):
  Zero-truncated beta-binomial distribution

- [`ztgeom(prob)`](https://janolefi.github.io/RTMBdist/reference/ztgeom.md):
  Zero-truncated geometric distribution

- [`ztbinom(size, prob)`](https://janolefi.github.io/RTMBdist/reference/ztbinom.md):
  Zero-truncated binomial distribution parameterised by size `size` and
  success probability `prob`

- [`ztnbinom(size, prob)`](https://janolefi.github.io/RTMBdist/reference/ztnbinom.md):
  Zero-truncated negative binomial distribution parameterised by size
  `size` and success probability `prob`

- [`ztnbinom2(mu, size)`](https://janolefi.github.io/RTMBdist/reference/ztnbinom2.md):
  Zero-truncated negative binomial distribution reparameterised by mean
  `mu` and size `size`

- [`ztpois(lambda)`](https://janolefi.github.io/RTMBdist/reference/ztpois.md):
  Zero-truncated Poisson distribution parameterised by rate `lambda`

## Multivariate distributions

- [`pbvnorm(x, y, rho)`](https://janolefi.github.io/RTMBdist/reference/pbvnorm.md):
  Bivariate normal distribution function with correlation `rho`
  (standard margins)

- [`pbvt(x, y, rho, df)`](https://janolefi.github.io/RTMBdist/reference/pbvt.md):
  Bivariate t distribution function with correlation `rho` and `df`
  degrees of freedom (standard margins)

- [`dirichlet(alpha)`](https://janolefi.github.io/RTMBdist/reference/dirichlet.md):
  Dirichlet distribution parameterised by concentration parameter vector
  `alpha`

- [`dirmult(size, alpha)`](https://janolefi.github.io/RTMBdist/reference/dirmult.md):
  Dirichlet-multinomial distribution parameterised by `size` and
  concentration parameters `alpha`

- [`mvt(mu, Sigma, df)`](https://janolefi.github.io/RTMBdist/reference/mvt.md):
  Multivariate t-distribution parameterised by location `mu`, scale
  matrix `Sigma` and degrees of freedom `df`

- [`vmf(mu, kappa)`](https://janolefi.github.io/RTMBdist/reference/vmf.md):
  Multivariate von Mises-Fisher distribution parameterised by unit mean
  vector `mu` and concentration `kappa`

- [`vmf2(theta)`](https://janolefi.github.io/RTMBdist/reference/vmf2.md):
  Multivariate von Mises-Fisher distribution parameterised by parameter
  `theta` equal to unit mean vector `mu` times concentration scalar
  `kappa`

- [`wishart(nu, Sigma)`](https://janolefi.github.io/RTMBdist/reference/wishart.md):
  Wishart distribution parameterised by degrees of freedom `nu` and
  scale matrix `Sigma`

## Copulas

Bivariate copulas can be implemented in a modular way using the
[`dcopula`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)
function together with one of the copula constructors below. Each margin
can be continuous or discrete, set with the argument `discrete`, so the
same copula can join two step lengths, a step length and a count, or two
counts. Every constructor has an argument `rotation` (0, 90, 180 or 270
degrees), e.g. for negative dependence with the Clayton or Gumbel
copula. Available copula constructors are:

- [`cgaussian(rho)`](https://janolefi.github.io/RTMBdist/reference/cgaussian.md)
  (Gaussian copula)
- [`cstudent(rho, df)`](https://janolefi.github.io/RTMBdist/reference/cstudent.md)
  (t copula; slow with two discrete margins)
- [`cclayton(theta)`](https://janolefi.github.io/RTMBdist/reference/cclayton.md)
  (Clayton copula)
- [`cgumbel(theta)`](https://janolefi.github.io/RTMBdist/reference/cgumbel.md)
  (Gumbel copula)
- [`cfrank(theta)`](https://janolefi.github.io/RTMBdist/reference/cfrank.md)
  (Frank copula)
- [`cjoe(theta)`](https://janolefi.github.io/RTMBdist/reference/cjoe.md)
  (Joe copula)
- [`cbb1(theta, delta)`](https://janolefi.github.io/RTMBdist/reference/cbb1.md),
  [`cbb6(theta, delta)`](https://janolefi.github.io/RTMBdist/reference/cbb6.md),
  [`cbb7(theta, delta)`](https://janolefi.github.io/RTMBdist/reference/cbb7.md),
  [`cbb8(theta, delta)`](https://janolefi.github.io/RTMBdist/reference/cbb8.md)
  (two-parameter BB copulas)
- [`ctawn(theta, psi1, psi2)`](https://janolefi.github.io/RTMBdist/reference/ctawn.md)
  (asymmetric Tawn copula)
- [`cindep()`](https://janolefi.github.io/RTMBdist/reference/cindep.md)
  (independence copula; no rotation)

For a circular and a linear margin, such as turning angles and step
lengths, there are two circular-linear copula constructors. The circular
margin has to be the first one in `dcopula`.

- [`cjw(g, ...)`](https://janolefi.github.io/RTMBdist/reference/cjw.md)
  (Johnson-Wehrly copula with circular binding density `g`,
  e.g. [`dvm`](https://janolefi.github.io/RTMBdist/reference/vm.md),
  [`dwrpcauchy`](https://janolefi.github.io/RTMBdist/reference/wrpcauchy.md)
  or
  [`dwrpnorm`](https://janolefi.github.io/RTMBdist/reference/wrpnorm.md);
  continuous margins only)
- [`cfold(copula)`](https://janolefi.github.io/RTMBdist/reference/cfold.md)
  (folds one of the copulas above into a circular-linear copula that is
  symmetric in the sign of the angle; the linear margin can be discrete)

Multivariate copulas are also possible using the
[`dmvcopula`](https://janolefi.github.io/RTMBdist/reference/dmvcopula.md)
function together with one of the multivariate copula constructors
below. Currently, only the multivariate Gaussian copula is implemented
in two ways:

- [`cmvgauss(R)`](https://janolefi.github.io/RTMBdist/reference/cmvgauss.md)
  (multivariate Gaussian copula parameterised by a correlation matrix)
- [`cgmrf(Q)`](https://janolefi.github.io/RTMBdist/reference/cgmrf.md)
  (multivariate Gaussian copula parameterised by an inverse correlation
  matrix)
