# Changelog

## RTMBdist (development version)

- [`dcopula()`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)
  now takes the observations and margin objects made by the new function
  [`marg()`](https://janolefi.github.io/RTMBdist/reference/marg.md),
  e.g. `dcopula(y1, y2, marg("pois", lambda = lam), marg("norm", mean = mu), cclayton(theta), log = TRUE)`.
  Each margin is given once, by the name of its distribution and its
  parameters, which can be any family of RTMB, RTMBdist or `stats`, or
  one of your own. Misspelt parameter names are caught when the margin
  is made.

- Copula models can now be simulated with RTMB’s
  [`simulate()`](https://rdrr.io/r/stats/simulate.html): observations
  marked with [`OBS()`](https://rdrr.io/pkg/RTMB/man/TMB-interface.html)
  are drawn jointly, or one given the other, so the simulated data have
  the copula’s dependence, e.g. for a parametric bootstrap or to check a
  model. This works for every copula with h-functions, rotated or not,
  and for margins with a quantile function (`q<family>()`) as well as
  any discrete margin, in any combination. The Examples vignette shows
  it for the `faithful` data.

- Breaking change: the earlier form of
  [`dcopula()`](https://janolefi.github.io/RTMBdist/reference/dcopula.md),
  with densities and distribution functions at the observations, is now
  called
  [`dcopula_custom()`](https://janolefi.github.io/RTMBdist/reference/dcopula_custom.md).
  It remains the tool for margins that
  [`marg()`](https://janolefi.github.io/RTMBdist/reference/marg.md)
  cannot describe, such as mixtures, but cannot simulate. Calling
  [`dcopula()`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)
  in the earlier form still works: it passes the call on to
  [`dcopula_custom()`](https://janolefi.github.io/RTMBdist/reference/dcopula_custom.md)
  and warns once per session that this form is deprecated.

- Copulas now join any combination of continuous and discrete margins,
  e.g. a step length and a count, or two counts (GitHub issue 8). With
  [`dcopula()`](https://janolefi.github.io/RTMBdist/reference/dcopula.md),
  whether a margin is discrete is part of its margin object; with
  [`dcopula_custom()`](https://janolefi.github.io/RTMBdist/reference/dcopula_custom.md),
  it is set with the new argument `discrete`,
  e.g. `discrete = c(FALSE, TRUE)`, or `discrete = TRUE` for both. In
  every case the joint density is the product of the marginal densities
  or probability mass functions and the copula density averaged over the
  cell of the observation, which for a discrete margin is a difference
  of h-functions or of distribution functions. This average is bounded
  below rather than the probability itself, so the gradient does not
  vanish far in the tails and fits started far from the optimum no
  longer stall. The help page of
  [`dcopula_custom()`](https://janolefi.github.io/RTMBdist/reference/dcopula_custom.md)
  describes all four cases and their formulas.

- To make this possible, the copula constructors
  [`cgaussian()`](https://janolefi.github.io/RTMBdist/reference/cgaussian.md),
  [`cclayton()`](https://janolefi.github.io/RTMBdist/reference/cclayton.md),
  [`cgumbel()`](https://janolefi.github.io/RTMBdist/reference/cgumbel.md)
  and
  [`cfrank()`](https://janolefi.github.io/RTMBdist/reference/cfrank.md)
  now return copula objects, which carry the log density, the
  distribution function and both h-functions of the copula and print
  their parameters. All of them have a new argument `rotation` (0, 90,
  180 or 270 degrees), so the Clayton and Gumbel copulas can also model
  negative dependence.
  [`cfold()`](https://janolefi.github.io/RTMBdist/reference/cfold.md)
  takes and returns copula objects, so a folded copula can join an angle
  with a count, and
  [`cjw()`](https://janolefi.github.io/RTMBdist/reference/cjw.md),
  [`cmvgauss()`](https://janolefi.github.io/RTMBdist/reference/cmvgauss.md)
  and
  [`cgmrf()`](https://janolefi.github.io/RTMBdist/reference/cgmrf.md)
  return copula objects too. The Clayton and Gumbel copulas are now
  evaluated on the log scale and stay finite for strong dependence; the
  Clayton copula is also exact near independence.

- Breaking change: the result of a copula constructor is no longer a
  function. Code that called it directly, e.g. `cclayton(2)(u, v)`, now
  needs `cclayton(2)$logc(u, v)`. Passing your own function of `(u, v)`
  that returns a log copula density to
  [`dcopula()`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)
  or [`cfold()`](https://janolefi.github.io/RTMBdist/reference/cfold.md)
  still works, for continuous margins.

- New copula families for
  [`dcopula()`](https://janolefi.github.io/RTMBdist/reference/dcopula.md):
  the Joe copula
  ([`cjoe()`](https://janolefi.github.io/RTMBdist/reference/cjoe.md)),
  the two-parameter BB1, BB6, BB7 and BB8 copulas
  ([`cbb1()`](https://janolefi.github.io/RTMBdist/reference/cbb1.md),
  [`cbb6()`](https://janolefi.github.io/RTMBdist/reference/cbb6.md),
  [`cbb7()`](https://janolefi.github.io/RTMBdist/reference/cbb7.md),
  [`cbb8()`](https://janolefi.github.io/RTMBdist/reference/cbb8.md)),
  the asymmetric Tawn copula
  ([`ctawn()`](https://janolefi.github.io/RTMBdist/reference/ctawn.md))
  and the independence copula
  ([`cindep()`](https://janolefi.github.io/RTMBdist/reference/cindep.md)),
  in the parameterisations of `VineCopula`. Like the other families,
  they join any combination of continuous and discrete margins and can
  be rotated. They are evaluated on the log scale and stay finite for
  strong dependence.

- [`pt.ad()`](https://janolefi.github.io/RTMBdist/reference/t2.md) and
  [`pt2()`](https://janolefi.github.io/RTMBdist/reference/t2.md) with
  `lower.tail = FALSE` compute the upper tail directly, as the lower
  tail at `-q`, so it stays accurate far out instead of rounding to 0 as
  `1 - p` did; this also applies to
  [`pt()`](https://rdrr.io/r/stats/TDist.html) inside RTMBdist when an
  argument is an AD variable.
  [`pt.ad()`](https://janolefi.github.io/RTMBdist/reference/t2.md) has
  the new arguments `lower.tail` and `log.p`. With `log.p = TRUE`, the
  log probability below `1e-100` is computed directly, by a continued
  fraction of the incomplete beta function, so it stays finite and
  accurate (to about 1e-13) where the probability itself underflows.

- New [`qt.ad()`](https://janolefi.github.io/RTMBdist/reference/t2.md),
  an AD-compatible quantile function of the t distribution, with exact
  first and second derivatives in `p` and `df`. It finds each quantile
  with RTMB’s differentiable
  [`uniroot()`](https://rdrr.io/r/stats/uniroot.html), vectorised by
  RTMB’s [`Vectorize()`](https://rdrr.io/r/base/Vectorize.html), so
  100,000 quantiles take under a second to tape and about 0.1 s per
  gradient.
  [`qt2()`](https://janolefi.github.io/RTMBdist/reference/t2.md) now
  uses it, so it works under AD too. Like
  [`pt()`](https://rdrr.io/r/stats/TDist.html),
  [`qt()`](https://rdrr.io/r/stats/TDist.html) inside RTMBdist
  dispatches to
  [`qt.ad()`](https://janolefi.github.io/RTMBdist/reference/t2.md) when
  an argument is an AD variable and to
  [`stats::qt()`](https://rdrr.io/r/stats/TDist.html) otherwise, with
  the upper tail computed from the lower one by symmetry, as
  [`stats::qt()`](https://rdrr.io/r/stats/TDist.html) is inaccurate
  there for `df < 1` (`qt(1 - 2.2e-16, 0.5)` gives 1.27e30 instead of
  2.09e30); [`stats::qt()`](https://rdrr.io/r/stats/TDist.html) itself
  is untouched.

- New
  [`qfoldnorm()`](https://janolefi.github.io/RTMBdist/reference/foldnorm.md),
  and
  [`qexgauss()`](https://janolefi.github.io/RTMBdist/reference/exgauss.md)
  and
  [`qbhatt()`](https://janolefi.github.io/RTMBdist/reference/bhatt.md)
  now work under AD, with exact first and second derivatives in `p` and
  all parameters. All three invert the distribution function with RTMB’s
  differentiable [`uniroot()`](https://rdrr.io/r/stats/uniroot.html),
  through a new internal helper `root_quantile()` that later
  distributions without a closed-form quantile can use too. For many
  numbers the vectorised solver is taped and evaluated once, which is
  about 20 times faster than the previous loops over
  [`stats::uniroot()`](https://rdrr.io/r/stats/uniroot.html) (10,000
  quantiles in 0.05 s). The upper tail is found from the upper tail
  probability, so quantiles near `p = 1` are accurate, and `p` outside
  \[0, 1\] gives `NaN` instead of an error.

- Every count family now has a quantile function:
  [`qbetabinom()`](https://janolefi.github.io/RTMBdist/reference/betabinom.md),
  [`qbnbinom()`](https://janolefi.github.io/RTMBdist/reference/bnbinom.md),
  [`qbnbinom2()`](https://janolefi.github.io/RTMBdist/reference/bnbinom2.md),
  [`qpig()`](https://janolefi.github.io/RTMBdist/reference/pig.md),
  [`qsichel()`](https://janolefi.github.io/RTMBdist/reference/sichel.md),
  [`qskellam()`](https://janolefi.github.io/RTMBdist/reference/skellam.md),
  [`qwaring()`](https://janolefi.github.io/RTMBdist/reference/waring.md),
  [`qyules()`](https://janolefi.github.io/RTMBdist/reference/yules.md),
  the zero-truncated
  [`qztpois()`](https://janolefi.github.io/RTMBdist/reference/ztpois.md),
  [`qztbinom()`](https://janolefi.github.io/RTMBdist/reference/ztbinom.md),
  [`qztgeom()`](https://janolefi.github.io/RTMBdist/reference/ztgeom.md),
  [`qztnbinom()`](https://janolefi.github.io/RTMBdist/reference/ztnbinom.md),
  [`qztnbinom2()`](https://janolefi.github.io/RTMBdist/reference/ztnbinom2.md),
  [`qztbetabinom()`](https://janolefi.github.io/RTMBdist/reference/ztbetabinom.md),
  the zero-inflated
  [`qzipois()`](https://janolefi.github.io/RTMBdist/reference/zipois.md),
  [`qzibinom()`](https://janolefi.github.io/RTMBdist/reference/zibinom.md),
  [`qzigeom()`](https://janolefi.github.io/RTMBdist/reference/zigeom.md),
  [`qzinbinom()`](https://janolefi.github.io/RTMBdist/reference/zinbinom.md),
  [`qzinbinom2()`](https://janolefi.github.io/RTMBdist/reference/zinbinom2.md),
  [`qzibetabinom()`](https://janolefi.github.io/RTMBdist/reference/zibetabinom.md)
  and the hurdle
  [`qhpois()`](https://janolefi.github.io/RTMBdist/reference/hpois.md),
  [`qhbinom()`](https://janolefi.github.io/RTMBdist/reference/hbinom.md),
  [`qhgeom()`](https://janolefi.github.io/RTMBdist/reference/hgeom.md),
  [`qhnbinom()`](https://janolefi.github.io/RTMBdist/reference/hnbinom.md),
  [`qhnbinom2()`](https://janolefi.github.io/RTMBdist/reference/hnbinom2.md),
  [`qhbetabinom()`](https://janolefi.github.io/RTMBdist/reference/hbetabinom.md).
  The zero-truncated, zero-inflated and hurdle quantiles are exact
  closed forms built on the quantile function of the base distribution.
  For the families whose distribution function is a sum or an integral
  (beta-binomial, beta negative binomial, PIG, Sichel, Skellam), the
  probability mass function is summed upwards once, so 10,000 quantiles
  take about 0.2 s, also with parameters per element; Waring and Yule
  search their closed-form distribution function. They take numbers
  only, as a count’s quantile is a step function without a useful
  derivative. The closed forms work from whichever tail is smaller, so
  far upper tails (`lower.tail = FALSE`) and base distributions with
  almost all mass at zero stay accurate; the searches give an error for
  upper-tail probabilities below 1e-15 rather than a wrong `Inf`. As in
  stats, missing parameters give `NA` and zero-length input gives
  zero-length output.
  [`dcopula()`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)
  uses them when simulating.

- [`pskewnorm()`](https://janolefi.github.io/RTMBdist/reference/skewnorm.md)
  is now computed through Owen’s T function by Gauss-Legendre quadrature
  with 20 nodes, rather than with
  [`sn::psn()`](https://rdrr.io/pkg/sn/man/dsn.html) (or, under AD, by
  integrating the density numerically). It agrees with
  [`sn::psn()`](https://rdrr.io/pkg/sn/man/dsn.html) to about 1e-15, is
  about 20 times faster than
  [`sn::psn()`](https://rdrr.io/pkg/sn/man/dsn.html), and keeps its
  relative accuracy far out in both tails, which
  [`sn::psn()`](https://rdrr.io/pkg/sn/man/dsn.html) did not in the
  light tail. `lower.tail = FALSE` computes the upper tail directly.
  [`qskewnorm()`](https://janolefi.github.io/RTMBdist/reference/skewnorm.md)
  now inverts
  [`pskewnorm()`](https://janolefi.github.io/RTMBdist/reference/skewnorm.md)
  with `root_quantile()`, so it works under AD too, with exact first and
  second derivatives. It is accurate down to `p = 1e-300` in both tails,
  where [`sn::qsn()`](https://rdrr.io/pkg/sn/man/dsn.html) was far off
  (-1.99e13 instead of -1.73 at `p = 1e-20`, `alpha = 5`) or did not
  converge (e.g. `alpha = 50`), and it is about 3 times faster for 1000
  values.

- [`pskewt()`](https://janolefi.github.io/RTMBdist/reference/skewt.md)
  is now computed the same way, with the bivariate t in place of the
  bivariate normal, by Gauss-Legendre quadrature with 28 nodes, rather
  than with [`sn::pst()`](https://rdrr.io/pkg/sn/man/dst.html) (or,
  under AD, by integrating the density numerically). It agrees with
  [`sn::pst()`](https://rdrr.io/pkg/sn/man/dst.html) where that is exact
  (integer `df`) and with numerical integration of the density to about
  1e-12 relative error, also far out in both tails (to about 1e-10 near
  the median for `df` in the hundreds and beyond, where the accuracy of
  [`pt.ad()`](https://janolefi.github.io/RTMBdist/reference/t2.md)
  limits it), and it is about 12 times faster than the `sn` version.
  [`qskewt()`](https://janolefi.github.io/RTMBdist/reference/skewt.md)
  now inverts
  [`pskewt()`](https://janolefi.github.io/RTMBdist/reference/skewt.md)
  with `root_quantile()`, so it works under AD too, with exact
  derivatives with respect to `p`, `skew` and `df`. It is accurate down
  to `p = 1e-300` in both tails, where
  [`sn::qst()`](https://rdrr.io/pkg/sn/man/dst.html) was off (e.g. the
  `1e-8` quantile at `skew = 3`, `df = 4.5` had probability `3.5e-9`),
  but at about 0.1 s for 1000 values it is slower than
  [`sn::qst()`](https://rdrr.io/pkg/sn/man/dst.html). The same holds for
  [`pskewt2()`](https://janolefi.github.io/RTMBdist/reference/skewt2.md)
  and
  [`qskewt2()`](https://janolefi.github.io/RTMBdist/reference/skewt2.md).
  The `method` and `tol` arguments are now ignored, and `sn` is no
  longer imported. `root_quantile()` now searches up to `|z| = 5e303`,
  so that heavy tails reach `p = 1e-300`. `pskewt(log.p = TRUE)` stays
  accurate in both tails also where the probability is below `1e-308`.

- [`pexgauss()`](https://janolefi.github.io/RTMBdist/reference/exgauss.md)
  no longer returns `NaN` far in the lower tail, where an exponential
  term overflowed (`Inf * 0`), and
  [`pexgauss()`](https://janolefi.github.io/RTMBdist/reference/exgauss.md)
  and
  [`pfoldnorm()`](https://janolefi.github.io/RTMBdist/reference/foldnorm.md)
  with `lower.tail = FALSE` compute the upper tail directly, so it stays
  accurate far out instead of rounding to 0 as `1 - p` did.

- New `pbvnorm(x, y, rho)`, the distribution function of the standard
  bivariate normal distribution, following Genz (2004), accurate to
  about 1e-15 and differentiable in all three arguments, also when `rho`
  is estimated. It gives the Gaussian copula
  [`cgaussian()`](https://janolefi.github.io/RTMBdist/reference/cgaussian.md)
  its distribution function, so the Gaussian copula can now also join
  two discrete margins, e.g. two counts.

- New [`plot()`](https://rdrr.io/r/graphics/plot.default.html) method
  for copula objects such as `cclayton(2)`: contours of the copula
  density with standard normal margins (the usual choice,
  `margins = "norm"`) or on the unit square (`margins = "unif"`),
  optionally with data as points.

- New t copula `cstudent(rho, df)` for
  [`dcopula()`](https://janolefi.github.io/RTMBdist/reference/dcopula.md),
  with symmetric tail dependence. Both the correlation and the degrees
  of freedom can be estimated, as its quantiles are computed by the new
  [`qt.ad()`](https://janolefi.github.io/RTMBdist/reference/t2.md). It
  can join any combination of continuous and discrete margins; with two
  discrete margins its distribution function is needed, which is much
  slower (about 6 ms per observation for a gradient) and, because of a
  limitation of RTMB, cannot be combined with random effects. Its
  likelihood is computed accurately up to about `df = 1e7`.

- New `pbvt(x, y, rho, df)`, the distribution function of the standard
  bivariate t distribution, also for non-integer degrees of freedom and
  differentiable in all four arguments. It integrates
  [`pbvnorm()`](https://janolefi.github.io/RTMBdist/reference/pbvnorm.md)
  over the chi-distributed scale with RTMB’s differentiable
  [`integrate()`](https://rdrr.io/r/stats/integrate.html), vectorised by
  RTMB’s [`Vectorize()`](https://rdrr.io/r/base/Vectorize.html), on a
  log scale that works from `df = 0.01` to `1e9`, and agrees with the
  exact algorithm for integer degrees of freedom to about 1e-11. Its
  second derivatives are only correct for a single value (an RTMB
  limitation), so it cannot be used with random effects.

- [`ddcopula()`](https://janolefi.github.io/RTMBdist/reference/ddcopula.md)
  and the copula distribution functions
  [`Cclayton()`](https://janolefi.github.io/RTMBdist/reference/cclayton.md),
  [`Cgumbel()`](https://janolefi.github.io/RTMBdist/reference/cgumbel.md)
  and
  [`Cfrank()`](https://janolefi.github.io/RTMBdist/reference/cfrank.md)
  are deprecated and give a warning; use
  [`dcopula()`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)
  with margin objects, or `dcopula_custom(..., discrete = TRUE)`, with
  the copula objects instead. Unlike
  [`ddcopula()`](https://janolefi.github.io/RTMBdist/reference/ddcopula.md),
  [`dcopula_custom()`](https://janolefi.github.io/RTMBdist/reference/dcopula_custom.md)
  takes log probability mass functions when `log = TRUE`, as it does for
  densities. The documentation of
  [`ddcopula()`](https://janolefi.github.io/RTMBdist/reference/ddcopula.md)
  said so too, but its code needed raw probability mass functions; the
  deprecated function keeps that behaviour.

- The generalised beta distribution of the second kind is now called
  [`dgenbeta2()`](https://janolefi.github.io/RTMBdist/reference/genbeta2.md)
  instead of
  [`dgb2()`](https://janolefi.github.io/RTMBdist/reference/genbeta2.md),
  in line with
  [`dgengamma()`](https://janolefi.github.io/RTMBdist/reference/gengamma.md)
  and
  [`dgenpois()`](https://janolefi.github.io/RTMBdist/reference/genpois.md),
  and likewise for the `p`, `q` and `r` functions. The old names still
  work but are deprecated and give a warning.

- Added the generalised beta distribution of the first kind
  ([`dgenbeta()`](https://janolefi.github.io/RTMBdist/reference/genbeta.md)),
  with matching `p`, `q` and `r` functions, in the parameterisation of
  the `GB1` family of `gamlss.dist`. It is a distribution for
  proportions with two more shape parameters than the beta distribution,
  which is the special case `nu = tau = 1`. All functions are
  differentiable, both tails of the distribution function are accurate,
  and one-step-ahead residuals via `method = "cdf"` are supported. It is
  not to be confused with
  [`dgenbeta2()`](https://janolefi.github.io/RTMBdist/reference/genbeta2.md),
  the distribution of the second kind, which lives on the positive real
  line.

- Added the ordered beta distribution
  ([`dordbeta()`](https://janolefi.github.io/RTMBdist/reference/ordbeta.md))
  of Kubinec (2023), with matching `p` and `r` functions, for
  proportions that include exact zeros and ones. It is a zero- and
  one-inflated beta distribution whose zero and one probabilities follow
  from `mu` and two cutpoints on the logit scale, so a covariate on `mu`
  acts on the zeros, the ones and the proportions in between at once.
  The parameterisation is that of the `ordbeta` family of `glmmTMB`.

- Added the Bhattacharjee distribution
  ([`dbhatt()`](https://janolefi.github.io/RTMBdist/reference/bhatt.md)),
  the sum of a uniform and a normal random variable, with matching `p`,
  `q` and `r` functions. It is symmetric with a flat top and light
  tails, for example for values known only up to an interval and
  measured with normal error. Density and distribution function are in
  closed form, differentiable and accurate in both tails, and
  one-step-ahead residuals via `method = "cdf"` are supported.

- Hessians are now sparse for models with random effects in
  [`dbell2()`](https://janolefi.github.io/RTMBdist/reference/bell2.md)
  or in the shape parameter `nu` of
  [`dbccg()`](https://janolefi.github.io/RTMBdist/reference/bccg.md),
  [`dbct()`](https://janolefi.github.io/RTMBdist/reference/bct.md) and
  [`dbcpe()`](https://janolefi.github.io/RTMBdist/reference/bcpe.md),
  where every random effect was previously linked to every other one.
  With many random effects, this makes the Laplace approximation much
  cheaper. Elementwise minima and maxima, which many distributions and
  copulas use internally, are also taped much faster for long vectors.

- One-step-ahead residuals via `oneStepPredict(..., method = "cdf")` are
  about three times faster for distributions whose distribution function
  is based on the incomplete gamma function, such as
  [`dgamma2()`](https://janolefi.github.io/RTMBdist/reference/gamma2.md),
  [`dgengamma()`](https://janolefi.github.io/RTMBdist/reference/gengamma.md),
  [`dpowerexp()`](https://janolefi.github.io/RTMBdist/reference/powerexp.md)
  and
  [`dbcpe()`](https://janolefi.github.io/RTMBdist/reference/bcpe.md).
  Model fits that use these distribution functions, for example as
  copula margins, are faster too. Results are unchanged.

- [`ddirmult()`](https://janolefi.github.io/RTMBdist/reference/dirmult.md)
  now supports one-step-ahead residuals via
  [`RTMB::oneStepPredict()`](https://rdrr.io/pkg/RTMB/man/OSA-residuals.html)
  with `method = "cdf"` and `discrete = TRUE` (#6). There is one
  residual per category, from the beta-binomial distribution of each
  count given the counts of the previous categories. The last count is
  determined by the others, so its residual is only noise and should be
  discarded.

- Fixed
  [`dbetabinom()`](https://janolefi.github.io/RTMBdist/reference/betabinom.md)
  returning `NaN` instead of zero for some counts outside of the support
  when a shape parameter is an integer.

## RTMBdist 1.2.1

CRAN release: 2026-11-06

- [`mcreport()`](https://janolefi.github.io/RTMBdist/reference/mcreport.md)
  gains a `par` argument for the mean of the samples, which defaults to
  `obj$env$last.par.best` as before. A supplied precision matrix `Q`,
  dense or sparse, is now used for models without random effects too
  instead of being ignored with a warning. `Q` may also be the joint
  precision of the model parameters and trailing hyperparameters, such
  as log smoothing parameters, with `par` given for all coordinates; the
  hyperparameters are then sampled and dropped, so the parameter samples
  account for their uncertainty.

## RTMBdist 1.2.0

CRAN release: 2026-10-31

- Added the Poisson-inverse Gaussian
  ([`dpig()`](https://janolefi.github.io/RTMBdist/reference/pig.md)) and
  Sichel
  ([`dsichel()`](https://janolefi.github.io/RTMBdist/reference/sichel.md))
  distributions, each with matching `p` and `r` functions. The
  Poisson-inverse Gaussian is the standard alternative to the negative
  binomial for overdispersed counts: a Poisson whose mean follows an
  inverse Gaussian, parameterised as the `PIG` family of `gamlss.dist`,
  so that `mu` is the mean and the variance is `mu + sigma * mu^2`, the
  same as for
  [`dnbinom2()`](https://janolefi.github.io/RTMBdist/reference/nbinom2.md)
  with `size = 1 / sigma`. Compared with the negative binomial it has a
  heavier right tail and more zeros. The Sichel distribution, the
  `SICHEL` family of `gamlss.dist`, mixes the Poisson over a generalised
  inverse Gaussian instead and adds a shape parameter `nu`; the
  Poisson-inverse Gaussian is its special case `nu = -1/2`. Both mass
  functions involve Bessel functions whose order grows with the count,
  which [`besselK()`](https://rdrr.io/r/base/Bessel.html) cannot
  evaluate for large counts and strong overdispersion because it
  overflows; for orders above 50, the uniform asymptotic expansion of
  the Bessel function is used instead, so the mass functions and their
  derivatives stay finite and accurate for any count. `nu` can be
  estimated, as the derivative with respect to the order is available.
  The distribution functions are summed from the mass functions, so
  one-step-ahead residuals via `method = "cdf"` are supported.

- Added the wrapped normal
  ([`dwrpnorm()`](https://janolefi.github.io/RTMBdist/reference/wrpnorm.md))
  and cardioid
  ([`dcard()`](https://janolefi.github.io/RTMBdist/reference/card.md))
  distributions, each with matching `p` and `r` functions, joining the
  von Mises and wrapped Cauchy as turning-angle distributions for
  movement models and as binding densities for
  [`cjw()`](https://janolefi.github.io/RTMBdist/reference/cjw.md). The
  wrapped normal density is a sum over the windings of the normal
  density for `sigma < 2` and its Fourier series otherwise, each
  truncated where the remaining terms are below `1e-20`. The
  distribution functions are in closed form and cut the circle open
  where
  [`pwrpcauchy()`](https://janolefi.github.io/RTMBdist/reference/wrpcauchy.md)
  does, at `mu - pi` or at `from`, and one-step-ahead residuals via
  `method = "cdf"` cut it at `-pi`, as for the other circular
  distributions.

- Added the generalised beta distribution of the second kind
  ([`dgb2()`](https://janolefi.github.io/RTMBdist/reference/genbeta2.md))
  and its special cases, the Dagum
  ([`ddagum()`](https://janolefi.github.io/RTMBdist/reference/genbeta2.md)),
  Singh-Maddala or Burr XII
  ([`dsinmad()`](https://janolefi.github.io/RTMBdist/reference/genbeta2.md))
  and Lomax or Pareto II
  ([`dlomax()`](https://janolefi.github.io/RTMBdist/reference/genbeta2.md))
  distributions, each with matching `p`, `q` and `r` functions. These
  are the standard models for income, wealth and claim sizes. The
  distribution functions are incomplete beta functions, computed with
  the upper tail directly rather than as `1 - p`, and all of them are
  differentiable, so one-step-ahead residuals via `method = "cdf"` are
  supported. The log-logistic distribution
  [`dllogis()`](https://janolefi.github.io/RTMBdist/reference/llogis.md)
  is the GB2 with `shape2 = shape3 = 1`.

- Added the Birnbaum-Saunders or fatigue life distribution
  ([`dbisa()`](https://janolefi.github.io/RTMBdist/reference/bisa.md)),
  with matching `p`, `q` and `r` functions, the standard model for time
  to failure under cumulative damage. Density, distribution and quantile
  function are in closed form and differentiable, and both tails of the
  distribution function are accurate; the quantile function is written
  as `scale * exp(2 * asinh(shape * z / 2))`, which avoids the
  cancellation of the textbook formula for small probabilities.

- One-step-ahead (OSA) residuals via `method = "cdf"` are now available
  for many more distributions. During taping,
  [`pskewnorm()`](https://janolefi.github.io/RTMBdist/reference/skewnorm.md),
  [`pskewnorm2()`](https://janolefi.github.io/RTMBdist/reference/skewnorm2.md),
  [`pskewt()`](https://janolefi.github.io/RTMBdist/reference/skewt.md),
  [`pskewt2()`](https://janolefi.github.io/RTMBdist/reference/skewt2.md)
  and [`pvm()`](https://janolefi.github.io/RTMBdist/reference/vm.md)
  integrate the density numerically with the AD-compatible
  [`integrate()`](https://rdrr.io/r/stats/integrate.html) of `RTMB`,
  which is therefore now required in version 2.0 or later. Added
  distribution functions for the beta-binomial
  ([`pbetabinom()`](https://janolefi.github.io/RTMBdist/reference/betabinom.md),
  [`pztbetabinom()`](https://janolefi.github.io/RTMBdist/reference/ztbetabinom.md),
  [`pzibetabinom()`](https://janolefi.github.io/RTMBdist/reference/zibetabinom.md),
  [`phbetabinom()`](https://janolefi.github.io/RTMBdist/reference/hbetabinom.md))
  and the beta-negative binomial
  ([`pbnbinom()`](https://janolefi.github.io/RTMBdist/reference/bnbinom.md),
  [`pbnbinom2()`](https://janolefi.github.io/RTMBdist/reference/bnbinom2.md)),
  which sum the probability mass function, and for the Skellam
  distribution
  ([`pskellam()`](https://janolefi.github.io/RTMBdist/reference/skellam.md)),
  which integrates it over the first mean. OSA residuals are supported
  for all of these and for the wrapped Cauchy. For the two circular
  distributions, the circle is cut at the fixed origin `-pi`, which
  keeps the residuals valid for hidden Markov and random effects models.
  Also fixed OSA residuals and simulation for
  [`dztbinom()`](https://janolefi.github.io/RTMBdist/reference/ztbinom.md),
  [`dztnbinom()`](https://janolefi.github.io/RTMBdist/reference/ztnbinom.md)
  and
  [`dztnbinom2()`](https://janolefi.github.io/RTMBdist/reference/ztnbinom2.md),
  and `NaN` OSA residuals for
  [`dcombinom()`](https://janolefi.github.io/RTMBdist/reference/combinom.md)
  when an observation equals `size`.

- Fixed wrong gradients and Hessians of the distribution functions built
  on the incomplete beta function:
  [`pbeta2()`](https://janolefi.github.io/RTMBdist/reference/beta2.md),
  [`qbeta2()`](https://janolefi.github.io/RTMBdist/reference/beta2.md),
  [`pbetaprime()`](https://janolefi.github.io/RTMBdist/reference/betaprime.md),
  [`qbetaprime()`](https://janolefi.github.io/RTMBdist/reference/betaprime.md),
  [`pzibeta()`](https://janolefi.github.io/RTMBdist/reference/zibeta.md),
  [`pzoibeta()`](https://janolefi.github.io/RTMBdist/reference/zoibeta.md),
  [`poibeta()`](https://janolefi.github.io/RTMBdist/reference/oibeta.md),
  [`pnbinom2()`](https://janolefi.github.io/RTMBdist/reference/nbinom2.md),
  [`pztnbinom()`](https://janolefi.github.io/RTMBdist/reference/ztnbinom.md),
  the new GB2 family and the families built on these. `RTMB`’s
  [`pbeta()`](https://rdrr.io/r/stats/Beta.html) and
  [`qbeta()`](https://rdrr.io/r/stats/Beta.html) (version 2.0) have
  wrong, often zero, derivatives in the shape parameters when a shape is
  an integer or half-integer, as for integer counts in
  [`pnbinom2()`](https://janolefi.github.io/RTMBdist/reference/nbinom2.md)
  or integer starting values, and inaccurate second derivatives close to
  such values. This is fixed in the development version of `TMB`; until
  it reaches CRAN, the shapes are moved slightly off these values and
  the results extrapolated back, which keeps values accurate to about
  `1e-11`.

- Fixed two distribution functions that gave wrong values, and with them
  wrong OSA residuals:
  [`pzigamma()`](https://janolefi.github.io/RTMBdist/reference/zigamma.md)
  and
  [`pzigamma2()`](https://janolefi.github.io/RTMBdist/reference/zigamma2.md)
  used the scale as a rate, so they were wrong whenever `scale` was not
  1, and
  [`pzibinom()`](https://janolefi.github.io/RTMBdist/reference/zibinom.md)
  left out the binomial zeros at `q = 0`.

- Fixed derivatives of several distribution functions, which matter for
  gradients, `sdreport()` and the Laplace approximation.
  [`pt.ad()`](https://janolefi.github.io/RTMBdist/reference/t2.md) had a
  zero derivative at 0, which gave wrong gradients in
  [`pt2()`](https://janolefi.github.io/RTMBdist/reference/t2.md),
  [`pbct()`](https://janolefi.github.io/RTMBdist/reference/bct.md),
  [`ptrunct()`](https://janolefi.github.io/RTMBdist/reference/trunct.md)
  and
  [`ptrunct2()`](https://janolefi.github.io/RTMBdist/reference/trunct2.md)
  at `q = mu`, and made the derivative of
  [`dskewt()`](https://janolefi.github.io/RTMBdist/reference/skewt.md)
  and
  [`pskewt()`](https://janolefi.github.io/RTMBdist/reference/skewt.md)
  with respect to `skew` zero at `skew = 0`; the caution against
  starting `skew` at zero is therefore gone.
  [`ppowerexp()`](https://janolefi.github.io/RTMBdist/reference/powerexp.md),
  [`ppowerexp2()`](https://janolefi.github.io/RTMBdist/reference/powerexp.md)
  and [`pbcpe()`](https://janolefi.github.io/RTMBdist/reference/bcpe.md)
  had `NaN` gradients at `q = mu`,
  [`pfoldnorm()`](https://janolefi.github.io/RTMBdist/reference/foldnorm.md)
  could not be differentiated with respect to `q`, and
  [`pgenpois()`](https://janolefi.github.io/RTMBdist/reference/genpois.md)
  not with respect to its parameters, so its OSA residuals failed with
  estimated parameters. The gamma-based distribution functions
  ([`pgamma2()`](https://janolefi.github.io/RTMBdist/reference/gamma2.md),
  [`pzigamma()`](https://janolefi.github.io/RTMBdist/reference/zigamma.md),
  [`pzigamma2()`](https://janolefi.github.io/RTMBdist/reference/zigamma2.md),
  [`pgengamma()`](https://janolefi.github.io/RTMBdist/reference/gengamma.md),
  [`pinvgamma()`](https://janolefi.github.io/RTMBdist/reference/invgamma.md),
  [`pinvchisq()`](https://janolefi.github.io/RTMBdist/reference/invchisq.md))
  had non-finite second or third derivatives for small arguments,
  inherited from `RTMB`’s
  [`pgamma()`](https://rdrr.io/r/stats/GammaDist.html), which is now
  worked around.

- [`dskewnorm()`](https://janolefi.github.io/RTMBdist/reference/skewnorm.md),
  [`dskewnorm2()`](https://janolefi.github.io/RTMBdist/reference/skewnorm2.md)
  and
  [`dexgauss()`](https://janolefi.github.io/RTMBdist/reference/exgauss.md)
  are now accurate far in the tails. They used
  `log(1e-300 + pnorm(...))`, which cut the log density off there and
  made its gradient zero, and now use `pnorm(..., log.p = TRUE)`.

- [`dinvgamma()`](https://janolefi.github.io/RTMBdist/reference/invgamma.md),
  [`pinvgamma()`](https://janolefi.github.io/RTMBdist/reference/invgamma.md),
  [`qinvgamma()`](https://janolefi.github.io/RTMBdist/reference/invgamma.md)
  and
  [`rinvgamma()`](https://janolefi.github.io/RTMBdist/reference/invgamma.md)
  can now be called with `scale` instead of `rate`, which previously
  failed. As in
  [`stats::dgamma()`](https://rdrr.io/r/stats/GammaDist.html), giving
  both is an error.

- Fixed the copula densities
  [`cgumbel()`](https://janolefi.github.io/RTMBdist/reference/cgumbel.md)
  and
  [`cfrank()`](https://janolefi.github.io/RTMBdist/reference/cfrank.md),
  which were wrong: the last factor of the Gumbel density and the sign
  in the denominator of the Frank density were incorrect, so neither
  integrated to one and likelihoods built with them through
  [`dcopula()`](https://janolefi.github.io/RTMBdist/reference/dcopula.md)
  were wrong. Both now agree with the `copula` package. The Frank
  density is also evaluated in a form that stays accurate for strong
  dependence. The copula distribution functions
  [`Cgumbel()`](https://janolefi.github.io/RTMBdist/reference/cgumbel.md)
  and
  [`Cfrank()`](https://janolefi.github.io/RTMBdist/reference/cfrank.md),
  used with
  [`ddcopula()`](https://janolefi.github.io/RTMBdist/reference/ddcopula.md),
  were correct and are unchanged.

- Added two circular-linear copula constructors for use with
  [`dcopula()`](https://janolefi.github.io/RTMBdist/reference/dcopula.md),
  joining a circular and a linear margin such as the turning angles and
  step lengths of an animal track.
  [`cjw()`](https://janolefi.github.io/RTMBdist/reference/cjw.md) is the
  Johnson-Wehrly copula with any circular binding density,
  e.g. `cjw(dvm, mu = 0, kappa = 2)` or
  `cjw(dwrpcauchy, mu = 0, rho = 0.5)`. Its dependence is a helix, so it
  is not symmetric in the sign of the angle.
  [`cfold()`](https://janolefi.github.io/RTMBdist/reference/cfold.md)
  folds any of the linear copulas into a circular-linear copula that is
  symmetric, e.g. `cfold(cgaussian(0.5))`, and so links the straightness
  of a step to its length; this is the rectangular patchwork copula of
  Hodel and Fieberg (2022). Both allow for automatic differentiation.

- Added the distribution function
  ([`pwrpcauchy()`](https://janolefi.github.io/RTMBdist/reference/wrpcauchy.md))
  and quantile function
  ([`qwrpcauchy()`](https://janolefi.github.io/RTMBdist/reference/wrpcauchy.md))
  of the wrapped Cauchy distribution, both in closed form. By default
  the circle is cut open at the antipode of the mean direction,
  `mu - pi`, the same origin as the default of
  [`pvm()`](https://janolefi.github.io/RTMBdist/reference/vm.md), so
  `pwrpcauchy(mu)` is one half and angles outside `(mu - pi, mu + pi]`
  are wrapped onto that interval. A fixed origin can be set with `from`;
  this is needed whenever the distribution function is averaged over
  different values of `mu`, for example over hidden states or a random
  effect, because the average of distribution functions with different
  cuts is not a distribution function.
  [`pwrpcauchy()`](https://janolefi.github.io/RTMBdist/reference/wrpcauchy.md)
  is differentiable, which makes the wrapped Cauchy usable as the
  turning-angle margin in copula models for step lengths and turning
  angles.

- [`rskewt()`](https://janolefi.github.io/RTMBdist/reference/skewt.md)
  and
  [`rskewt2()`](https://janolefi.github.io/RTMBdist/reference/skewt2.md)
  now recycle vector parameters. They called
  [`sn::rst()`](https://rdrr.io/pkg/sn/man/dst.html), which is not
  vectorised over its parameters, and failed for example when simulating
  from a hidden Markov model with state-dependent parameters. The same
  held for
  [`pskewt()`](https://janolefi.github.io/RTMBdist/reference/skewt.md),
  [`qskewt()`](https://janolefi.github.io/RTMBdist/reference/skewt.md),
  [`pskewt2()`](https://janolefi.github.io/RTMBdist/reference/skewt2.md)
  and
  [`qskewt2()`](https://janolefi.github.io/RTMBdist/reference/skewt2.md)
  with vector `skew` or `df`, which now call
  [`sn::pst()`](https://rdrr.io/pkg/sn/man/dst.html) and
  [`sn::qst()`](https://rdrr.io/pkg/sn/man/dst.html) once for each
  distinct pair of `skew` and `df`.
  [`rskewt()`](https://janolefi.github.io/RTMBdist/reference/skewt.md)
  and
  [`rskewnorm()`](https://janolefi.github.io/RTMBdist/reference/skewnorm.md)
  (and with them
  [`rskewt2()`](https://janolefi.github.io/RTMBdist/reference/skewt2.md)
  and
  [`rskewnorm2()`](https://janolefi.github.io/RTMBdist/reference/skewnorm2.md))
  now draw from the stochastic representation of the skew normal and
  skew t distributions instead of calling the `sn` package, which is
  also much faster for vector parameters. Random streams for a given
  seed differ from earlier versions.

- [`pskewt()`](https://janolefi.github.io/RTMBdist/reference/skewt.md),
  [`pskewt2()`](https://janolefi.github.io/RTMBdist/reference/skewt2.md),
  [`pskewnorm()`](https://janolefi.github.io/RTMBdist/reference/skewnorm.md)
  and
  [`pskewnorm2()`](https://janolefi.github.io/RTMBdist/reference/skewnorm2.md)
  are now accurate in both tails. Outside of AD they used the `sn`
  package throughout, whose values are inaccurate in the tails: the
  upper tail was computed as `1 - p`, which loses all precision there,
  [`sn::psn()`](https://rdrr.io/pkg/sn/man/dsn.html) is far off in the
  light tail (e.g. `7e-22` instead of `9e-31` at `z = -5`, `alpha = 2`),
  and [`sn::pst()`](https://rdrr.io/pkg/sn/man/dst.html) is off by over
  1% beyond 30 scale units for non-integer `df`. Where the requested
  tail probability is below `1e-5` or `q` is that far out, the tail is
  now integrated numerically, as is already done during taping, which
  also makes `log.p = TRUE` accurate where the probability underflows.

- [`rwrpcauchy()`](https://janolefi.github.io/RTMBdist/reference/wrpcauchy.md)
  now generates by inversion of
  [`pwrpcauchy()`](https://janolefi.github.io/RTMBdist/reference/wrpcauchy.md)
  instead of calling
  [`circular::rwrappedcauchy()`](https://rdrr.io/pkg/circular/man/wrappedcauchy.html),
  so it recycles vector parameters. Random streams for a given seed
  differ from earlier versions, and with `wrap = FALSE` the angles now
  lie in `[mu - pi, mu + pi]` rather than `[0, 2 * pi)`.

- Added the half-t
  ([`dhalft()`](https://janolefi.github.io/RTMBdist/reference/halft.md))
  and half-Cauchy
  ([`dhalfcauchy()`](https://janolefi.github.io/RTMBdist/reference/halfcauchy.md))
  distributions, each with matching `p`, `q` and `r` functions. These
  are the standard weakly informative priors for the standard deviation
  of a hierarchical model, so they are aimed squarely at models fitted
  by the Laplace approximation. Both distribution functions are
  differentiable, and
  [`phalft()`](https://janolefi.github.io/RTMBdist/reference/halft.md)
  differentiates with respect to `df` as well as `sigma`, so the degrees
  of freedom can be estimated rather than fixed; one-step-ahead
  residuals via `method = "cdf"` are supported. The half-Cauchy is the
  half-t with `df = 1`, and the half-normal is
  [`dfoldnorm()`](https://janolefi.github.io/RTMBdist/reference/foldnorm.md)
  with `mu = 0`, which the half-t approaches as `df` grows.

- Added the Yule-Simon
  ([`dyules()`](https://janolefi.github.io/RTMBdist/reference/yules.md))
  and Waring
  ([`dwaring()`](https://janolefi.github.io/RTMBdist/reference/waring.md))
  distributions, two classical long-tailed count laws, each with
  matching `p` and `r` functions. Both are beta-geometric special cases
  of the beta-negative binomial, with `size` fixed at one, and that
  restriction is what gives them a closed-form distribution function
  where the general beta-negative binomial has none. One-step-ahead
  residuals via `method = "cdf"` are available.
  [`dyules()`](https://janolefi.github.io/RTMBdist/reference/yules.md)
  follows `VGAM` and is supported on the positive integers, while
  [`dwaring()`](https://janolefi.github.io/RTMBdist/reference/waring.md)
  follows the `WARING` family of `gamlss.dist`, starts at zero and has
  `mu` as its mean. The `YULE` family of `gamlss.dist` is
  `dwaring(x, mu, mu)`.

- Added the beta-negative binomial distribution
  ([`dbnbinom()`](https://janolefi.github.io/RTMBdist/reference/bnbinom.md))
  and its mean parameterisation
  ([`dbnbinom2()`](https://janolefi.github.io/RTMBdist/reference/bnbinom2.md)),
  each with a matching `r` function. It is to the negative binomial what
  the beta-binomial is to the binomial, and its extra beta layer gives a
  considerably heavier tail. In
  [`dbnbinom2()`](https://janolefi.github.io/RTMBdist/reference/bnbinom2.md),
  which follows the `BNB` family of `gamlss.dist`, `mu` is exactly the
  mean; this is the more stable parameterisation to estimate in, because
  the original one has a long likelihood ridge along which `size` and
  `shape2` trade off. The distribution function has no closed form and
  is summed from the probability mass function, see above.

- Added the extreme value distributions: the generalised extreme value
  distribution
  ([`dgev()`](https://janolefi.github.io/RTMBdist/reference/gev.md)),
  the generalised Pareto distribution
  ([`dgpd()`](https://janolefi.github.io/RTMBdist/reference/gpd.md)) and
  the Frechet distribution
  ([`dfrechet()`](https://janolefi.github.io/RTMBdist/reference/frechet.md)),
  each with matching `p`, `q` and `r` functions. The first two cover
  their three shape regimes with a single expression rather than a
  branch on the sign of `xi`, so the derivative with respect to the
  shape is exact at `xi = 0`, which is the usual starting value when the
  shape is estimated. Densities and distribution functions are
  differentiable, so simulation and one-step-ahead residuals via
  `method = "cdf"` are supported. Unlike `VGAM`, `evd` and `extraDistr`,
  [`dgpd()`](https://janolefi.github.io/RTMBdist/reference/gpd.md)
  returns `1 / sigma` rather than zero at the threshold itself, matching
  [`stats::dexp()`](https://rdrr.io/r/stats/Exponential.html) at zero.

- `RTMBdist` no longer masks anything in `stats`. The AD-compatible
  replacements for [`stats::pt()`](https://rdrr.io/r/stats/TDist.html),
  [`stats::plnorm()`](https://rdrr.io/r/stats/Lognormal.html),
  [`stats::dgeom()`](https://rdrr.io/r/stats/Geometric.html) and
  [`stats::pgeom()`](https://rdrr.io/r/stats/Geometric.html) are
  exported as
  [`pt.ad()`](https://janolefi.github.io/RTMBdist/reference/t2.md),
  [`plnorm.ad()`](https://janolefi.github.io/RTMBdist/reference/zilnorm.md),
  [`dgeom.ad()`](https://janolefi.github.io/RTMBdist/reference/geom.ad.md)
  and
  [`pgeom.ad()`](https://janolefi.github.io/RTMBdist/reference/geom.ad.md),
  and are reached through internal S4 generics that dispatch on the
  argument classes: plain numeric input goes to the `stats` versions, AD
  variables to the `.ad` versions. Previously
  [`pt()`](https://rdrr.io/r/stats/TDist.html) was exported with a
  reduced argument list, so `pt(q, df, lower.tail = FALSE)` failed for
  anyone who had loaded the package. As a side effect `lower.tail` and
  `log.p` now also work for [`pt()`](https://rdrr.io/r/stats/TDist.html)
  under automatic differentiation.

- Added the zero-inflated
  ([`dzigeom()`](https://janolefi.github.io/RTMBdist/reference/zigeom.md)),
  zero-truncated
  ([`dztgeom()`](https://janolefi.github.io/RTMBdist/reference/ztgeom.md))
  and hurdle
  ([`dhgeom()`](https://janolefi.github.io/RTMBdist/reference/hgeom.md))
  geometric distributions. These build on `RTMB`‘s AD-compatible
  negative binomial with `size = 1`, so `stats`’ own
  [`dgeom()`](https://rdrr.io/r/stats/Geometric.html) and friends are
  left untouched.

- Added the zero-inflated, zero-truncated and hurdle beta-binomial
  distributions
  ([`dzibetabinom()`](https://janolefi.github.io/RTMBdist/reference/zibetabinom.md),
  [`dztbetabinom()`](https://janolefi.github.io/RTMBdist/reference/ztbetabinom.md),
  [`dhbetabinom()`](https://janolefi.github.io/RTMBdist/reference/hbetabinom.md)).
  Their distribution functions are summed from the probability mass
  function, see above.

- The documentation of the continuous zero-inflated distributions now
  explains that, because the continuous part places no mass at zero,
  `zeroprob` is exactly the probability of a zero and zero-inflation
  coincides with a hurdle model; GAMLSS calls these zero-adjusted rather
  than zero-inflated.

- Added the hurdle (zero-altered) count distributions: Poisson
  ([`dhpois()`](https://janolefi.github.io/RTMBdist/reference/hpois.md)),
  binomial
  ([`dhbinom()`](https://janolefi.github.io/RTMBdist/reference/hbinom.md)),
  negative binomial
  ([`dhnbinom()`](https://janolefi.github.io/RTMBdist/reference/hnbinom.md))
  and its mean parameterisation
  ([`dhnbinom2()`](https://janolefi.github.io/RTMBdist/reference/hnbinom2.md)),
  each with matching `p` and `r` functions. In a hurdle distribution the
  probability of a zero is a free parameter and the positive counts
  follow the corresponding zero-truncated distribution. Unlike
  zero-inflation, which can only add zeros, a hurdle model allows
  `zeroprob` to be smaller than the Poisson would give on its own. The
  density and distribution function are both differentiable, so
  simulation and one-step-ahead residuals via `method = "cdf"` are
  supported.

- Fixed
  [`pztnbinom()`](https://janolefi.github.io/RTMBdist/reference/ztnbinom.md)
  and
  [`pztnbinom2()`](https://janolefi.github.io/RTMBdist/reference/ztnbinom2.md),
  which returned `NaN` instead of 0 for quantiles below their support.

- Added three examples to the *Worked Examples* vignette: the five
  largest annual sea levels at Venice with a latent random-walk trend
  ([`dgev()`](https://janolefi.github.io/RTMBdist/reference/gev.md),
  [`pgev()`](https://janolefi.github.io/RTMBdist/reference/gev.md)), the
  ETAS model for earthquake aftershocks
  ([`dlomax()`](https://janolefi.github.io/RTMBdist/reference/genbeta2.md),
  [`plomax()`](https://janolefi.github.io/RTMBdist/reference/genbeta2.md),
  [`dgpd()`](https://janolefi.github.io/RTMBdist/reference/gpd.md)), and
  pooling opinion polls with house effects
  ([`dbetabinom()`](https://janolefi.github.io/RTMBdist/reference/betabinom.md)).

## RTMBdist 1.1.0

CRAN release: 2026-09-06

- Added the Johnson SU distribution in both the original
  parameterisation
  ([`djsu()`](https://janolefi.github.io/RTMBdist/reference/jsu.md),
  [`pjsu()`](https://janolefi.github.io/RTMBdist/reference/jsu.md),
  [`qjsu()`](https://janolefi.github.io/RTMBdist/reference/jsu.md),
  [`rjsu()`](https://janolefi.github.io/RTMBdist/reference/jsu.md)) and
  the moment parameterisation
  ([`djsu2()`](https://janolefi.github.io/RTMBdist/reference/jsu.md),
  [`pjsu2()`](https://janolefi.github.io/RTMBdist/reference/jsu.md),
  [`qjsu2()`](https://janolefi.github.io/RTMBdist/reference/jsu.md),
  [`rjsu2()`](https://janolefi.github.io/RTMBdist/reference/jsu.md)), a
  four-parameter distribution on the real line covering a wide range of
  skewness and kurtosis. In
  [`djsu2()`](https://janolefi.github.io/RTMBdist/reference/jsu.md) the
  location and scale arguments are exactly the mean and standard
  deviation. The density and distribution function are both
  differentiable, so simulation and one-step-ahead residuals are
  supported. Unlike `gamlss.dist`, the reparameterisation stays finite
  for very large `tau`, where the distribution approaches the normal.

- Added references to the primary source for each distribution derived
  from `gamlss.dist`, and cross-links between related families.
  [`pgenpois()`](https://janolefi.github.io/RTMBdist/reference/genpois.md)
  and friends previously had no references at all.

- Removed the dependency on `gamlss.dist`, which is scheduled for
  archival on CRAN. The quantile and random generation functions of the
  Box-Cox Cole-Green
  ([`qbccg()`](https://janolefi.github.io/RTMBdist/reference/bccg.md),
  [`rbccg()`](https://janolefi.github.io/RTMBdist/reference/bccg.md)),
  Box-Cox *t*
  ([`qbct()`](https://janolefi.github.io/RTMBdist/reference/bct.md),
  [`rbct()`](https://janolefi.github.io/RTMBdist/reference/bct.md)),
  Box-Cox power exponential
  ([`qbcpe()`](https://janolefi.github.io/RTMBdist/reference/bcpe.md),
  [`rbcpe()`](https://janolefi.github.io/RTMBdist/reference/bcpe.md)),
  power exponential
  ([`qpowerexp()`](https://janolefi.github.io/RTMBdist/reference/powerexp.md),
  [`rpowerexp()`](https://janolefi.github.io/RTMBdist/reference/powerexp.md),
  [`qpowerexp2()`](https://janolefi.github.io/RTMBdist/reference/powerexp.md),
  [`rpowerexp2()`](https://janolefi.github.io/RTMBdist/reference/powerexp.md)),
  Pareto
  ([`qpareto()`](https://janolefi.github.io/RTMBdist/reference/pareto.md),
  [`rpareto()`](https://janolefi.github.io/RTMBdist/reference/pareto.md)),
  generalised Poisson
  ([`pgenpois()`](https://janolefi.github.io/RTMBdist/reference/genpois.md),
  [`qgenpois()`](https://janolefi.github.io/RTMBdist/reference/genpois.md),
  [`rgenpois()`](https://janolefi.github.io/RTMBdist/reference/genpois.md))
  and exponentially modified Gaussian
  ([`qexgauss()`](https://janolefi.github.io/RTMBdist/reference/exgauss.md))
  distributions are now implemented natively. Results are unchanged
  except for the fixes below.

- Fixed argument recycling in
  [`qbccg()`](https://janolefi.github.io/RTMBdist/reference/bccg.md),
  [`qbct()`](https://janolefi.github.io/RTMBdist/reference/bct.md),
  [`qbcpe()`](https://janolefi.github.io/RTMBdist/reference/bcpe.md),
  [`qgenpois()`](https://janolefi.github.io/RTMBdist/reference/genpois.md)
  and
  [`pgenpois()`](https://janolefi.github.io/RTMBdist/reference/genpois.md).
  Evaluating a single quantile against vectorised parameters previously
  collapsed the result to length one, and a parameter vector shorter
  than `x` silently truncated it. These functions now return one value
  per recycled argument tuple.

- Fixed [`qbct()`](https://janolefi.github.io/RTMBdist/reference/bct.md)
  and [`rbct()`](https://janolefi.github.io/RTMBdist/reference/bct.md),
  which failed with an error when `mu`, `sigma` or `tau` was supplied as
  a vector.

- [`qpareto()`](https://janolefi.github.io/RTMBdist/reference/pareto.md)
  now honours `lower.tail`, which was previously accepted but ignored.

- `log.p = TRUE` now works in
  [`qpareto()`](https://janolefi.github.io/RTMBdist/reference/pareto.md),
  [`qbct()`](https://janolefi.github.io/RTMBdist/reference/bct.md) and
  [`qgenpois()`](https://janolefi.github.io/RTMBdist/reference/genpois.md).
  These previously validated `p` before transforming it back from the
  log scale, so the argument could not be used.

- [`qexgauss()`](https://janolefi.github.io/RTMBdist/reference/exgauss.md)
  is substantially more accurate. It inverts
  [`pexgauss()`](https://janolefi.github.io/RTMBdist/reference/exgauss.md)
  with a tighter convergence tolerance, reducing the round-trip error
  `|p(q(p)) - p|` from roughly 1e-6 to roughly 1e-14.

- [`pgenpois()`](https://janolefi.github.io/RTMBdist/reference/genpois.md)
  no longer falls back to the Poisson distribution for `phi < 1e-4` and
  evaluates the generalised Poisson distribution function across the
  whole parameter range.

- [`pbetaprime()`](https://janolefi.github.io/RTMBdist/reference/betaprime.md),
  [`pinvchisq()`](https://janolefi.github.io/RTMBdist/reference/invchisq.md)
  and
  [`pinvgamma()`](https://janolefi.github.io/RTMBdist/reference/invgamma.md)
  are now differentiable, so one-step-ahead residuals via
  `method = "cdf"` are available for the beta prime, inverse chi-squared
  and inverse gamma distributions.

- Added the Bell distribution
  ([`dbell()`](https://janolefi.github.io/RTMBdist/reference/bell.md),
  [`pbell()`](https://janolefi.github.io/RTMBdist/reference/bell.md),
  [`qbell()`](https://janolefi.github.io/RTMBdist/reference/bell.md),
  [`rbell()`](https://janolefi.github.io/RTMBdist/reference/bell.md))
  and its mean parameterisation
  ([`dbell2()`](https://janolefi.github.io/RTMBdist/reference/bell2.md),
  [`pbell2()`](https://janolefi.github.io/RTMBdist/reference/bell2.md),
  [`qbell2()`](https://janolefi.github.io/RTMBdist/reference/bell2.md),
  [`rbell2()`](https://janolefi.github.io/RTMBdist/reference/bell2.md)),
  a one-parameter distribution for overdispersed counts. Log Bell
  numbers are used throughout and cached, so the density stays finite
  well past the point at which the Bell numbers themselves overflow
  double precision. One-step-ahead residuals are supported via
  `method = "cdf"`.

- Added
  [`lambertW()`](https://janolefi.github.io/RTMBdist/reference/lambertW.md),
  an AD-compatible implementation of the principal branch of the Lambert
  W function. Derivatives of all orders are exact, so it can be used in
  models fitted by Laplace approximation.

- Added the Conway-Maxwell-binomial distribution
  ([`dcombinom()`](https://janolefi.github.io/RTMBdist/reference/combinom.md),
  [`pcombinom()`](https://janolefi.github.io/RTMBdist/reference/combinom.md),
  [`qcombinom()`](https://janolefi.github.io/RTMBdist/reference/combinom.md),
  [`rcombinom()`](https://janolefi.github.io/RTMBdist/reference/combinom.md)),
  a binomial generalisation with an additional dispersion parameter
  `nu`. The density and distribution function are differentiable with
  respect to `x`, so one-step-ahead residuals are supported.

## RTMBdist 0.1.0

CRAN release: 2025-10-07

- First release on CRAN.
