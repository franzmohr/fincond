# fincond

<!-- badges: start -->
[![R-CMD-check](https://github.com/franzmohr/fincond/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/franzmohr/fincond/actions/workflows/R-CMD-check.yaml)
[![Codecov test coverage](https://codecov.io/gh/franzmohr/fincond/graph/badge.svg)](https://app.codecov.io/gh/franzmohr/fincond)
<!-- badges: end -->

Financial conditions indices from the time varying parameter FAVAR of
Koop and Korobilis (2014).

Model objects follow the conventions of
[bayests](https://github.com/franzmohr/bayests-r), the infrastructure shared by
the packages that run the samplers of the
[BayesTS](https://github.com/franzmohr/BayesTS) library, and implement its
generics, so the workflow is the one
[bvartools](https://github.com/franzmohr/bvartools) and
[dfmtools](https://github.com/franzmohr/dfmtools) use:

``` r
library("fincond")

data("koop")

model <- create_fcimodel(y = koop$macro[[96]], x = koop$financial, p = 4, n = 1)
model <- add_priors(model)
model <- add_posterior_coefficients(model)

index <- fci(model, sign_on = "vix")
plot(model, sign_on = "vix")
```

`algorithm = "FavarTvpDiscount"` swaps the two variance blocks for their conjugate
counterparts and gives the index a credible interval:

``` r
model <- create_fcimodel(y = koop$macro[[96]], x = koop$financial, p = 4, n = 1,
                         algorithm = "FavarTvpDiscount")
model <- add_posterior_coefficients(add_priors(model))
band <- fci(model, sign_on = "vix", level = 0.9)   # lower, fci, upper
```

See below for what that changes and what it still does not.

`sign_on` fixes the orientation of the index, which is otherwise arbitrary: the
sign of a factor is not identified, so it has to be chosen rather than estimated.
Pinning it to the VIX makes a high value mean stressed conditions. On the paper's
own data the index peaks in 2008 Q4, ahead of 1982, 1974 and 1981.

`factor_loadings(model)` returns the exposure of each financial series to the
index, one path per series. A loading that falls towards zero is a series
leaving the index.

## What the estimator is, and is not

The model is a FAVAR whose loadings and transition coefficients both drift as
random walks:

    [ y_t ]   [ I       0     ] [ y_t ]   [  0  ]
    [ x_t ] = [ L^y_t   L^f_t ] [ f_t ] + [ e_t ],   e_t ~ N(0, V_t)

    z_t = sum_i B_it z_{t-i} + u_t,                  u_t ~ N(0, Q_t)

with `z_t = (y_t, f_t)`. The macro block is measured without error, so that part
of the state is the data and only the factors are inferred.

It is estimated by two Kalman passes — the parameters given the factors, then the
factors given the parameters — and **not** by posterior simulation. That makes it
*approximately* Bayesian, and the approximation is worth stating:

* The Kalman recursions are exact Bayesian updating, and the initial conditions
  are genuine priors.
* Nothing to do with the variances is. Both error covariances are exponentially
  weighted moving averages of past residuals, and the drift in the two
  coefficient blocks has no variance parameter at all — it is whatever the two
  forgetting factors imply. Those are plug-in point estimates substituted into
  the filter, and their uncertainty is discarded.

So the package returns one path per quantity, as `ts` objects rather than `coda`
chains, and no interval computed from them is a credible interval. Removing
exactly those priors is what makes the estimator fast — the example above runs in
about 0.01 seconds over 175 quarters and 18 series — which is what lets the
method be run over very many candidate models, and what a simulation based factor
model cannot do.

**For a fully Bayesian dynamic factor model**, with priors on the innovation
variances and posterior draws to go with them, use
[dfmtools](https://github.com/franzmohr/dfmtools) instead.

## Two estimators for the index

`algorithm` chooses between them. `"FavarKk2014"` is the published filter, in
which both error covariances are exponentially weighted moving averages of past
residuals and the coefficient drift is a forgetting factor. `"FavarTvpDiscount"`
keeps the same model and the same two step structure, and replaces the two
moving averages with conjugate discounting:

* The loadings. Each row of `x` is a univariate regression on the state, and
  the rows are independent because the idiosyncratic covariance is diagonal --
  it has to be, or correlated errors would leave the factors nothing to
  explain. So each row is a univariate dynamic linear model with a normal
  gamma posterior and a discounted precision.
* The transition. The equations share their regressors, so this is the same
  matrix normal block `tvpvar()` runs, with a discounted Wishart. That also makes
  the transition covariance a full matrix rather than the diagonal a moving
  average of outer products could support.

Both blocks are then exact Bayesian updating, so the loadings, the coefficients
and the factor all come with posterior scales, and `fci(level = )` returns a
credible interval. On the paper's own data the index is unchanged -- it
correlates 0.995 with the published estimator's and still peaks in 2008 Q4 --
while the one step ahead predictive log density over the sample improves from
-3136 to -2956. The run takes 0.03 seconds instead of 0.01.

What it does not fix is the two pass fixed point. The parameters are conditioned
on a point factor path and the factor on point parameters, which is a Gibbs
sampler with both draws replaced by their conditional means, and no amount of
conjugacy inside the blocks repairs it: uncertainty about the factor never
reaches the loadings. The interval `fci()` returns is exact given the parameter
paths and narrower than a simulated one for that reason.

## A general estimator, without the approximations

`tvpvar()` estimates a time varying parameter VAR with stochastic volatility
exactly, in closed form:

``` r
est <- tvpvar(koop$macro[[96]], p = 2, delta_beta = 0.98, delta_sigma = 0.94)
est$posterior$coefficients_lower   # these really are credible intervals
```

The model is the matrix normal dynamic linear model of West and Harrison (1997,
ch. 16) with Uhlig's (1997) discounted Wishart on the error precision. Two
things let it run without a sampler. Every equation of a VAR has the same
regressors, so the coefficient covariance factorises as `C_t` kron `Sigma_t` and
only the small factor has to be carried; and neither the coefficient drift nor
the volatility has a free variance parameter, because both are discounts. A
discount is a model rather than a plug-in: `R_t = C_{t-1}/delta` is the exact
predicted covariance of a random walk whose innovation variance depends on the
data only through the past, and discounting the Wishart each period is a
stochastic volatility law in its own right -- multiplicative beta shocks to the
precision, where a Kim, Shephard and Chib sampler uses a Gaussian
autoregression in the log variance.

So every recursion is exact Bayesian updating, the posterior of the
coefficients is matrix Student t and the posterior of the covariance is inverse
Wishart. Setting both discount factors to one reproduces the conjugate normal
inverse Wishart posterior of a constant coefficient VAR to machine precision,
which is what the test suite checks. A five variable VAR with four lags over
200 quarters takes about three milliseconds.

What this costs against a sampler is worth stating: the volatility does not mean
revert, and one discount factor stands in for both the persistence and the
variance of the volatility process. `loglik` is the one step ahead predictive
log density, which is what settles whether that matters on a given dataset --
both against a competing discount factor and against a simulated TVP-SV model.

`tvpvar_dma()` runs a grid of discount factors and averages them by their
predictive likelihood, in the manner of Raftery, Karny and Ettler (2010). At
`alpha = 1` the weights are exact posterior model probabilities; below one they
forget, so which amount of drift is preferred may change over the sample. The
averaged posterior is a mixture of matrix Student t distributions, and its
interval is the exact quantile of that mixture rather than a normal
approximation to it.

The factor augmented estimator is the same machinery with a latent factor added,
and it is the factor that costs it the exactness: `tvpvar()` has no second block
to condition on.

### Against a sampler

On `koop$macro[[96]]` with two lags, against the `VarTvpStochvol` Gibbs sampler
in [BayesTS](https://github.com/franzmohr/BayesTS), both given the same data and
the same presample volatility level:

|                                    | BayesTS | `tvpvar()` |
| ---------------------------------- | ------: | ---------: |
| full sample estimate               |  33.2 s |    0.002 s |
| 30 expanding window forecasts      | 375.0 s |    0.010 s |
| root mean squared one step error   |  0.5096 |     0.4874 |
| cumulative log predictive score    |  -51.84 |     -48.11 |

The volatility paths agree closely -- correlations of 0.88, 0.92 and 0.98 -- but
sit at different levels, because the two models divide the same variation
between coefficient drift and noise differently. The sampler's log score is a
Gaussian fit to its forecast draws, which is the one approximation in the
comparison; everything on the right is exact. The expanding window costs the
sampler thirty separate chains and `tvpvar()` nothing at all, since a filter is
recursive and one pass already reports the one step ahead predictive of every
period.

### Against the framework's own filter

`bvartools` now estimates this same model itself, under the name
`VarTvpDiscount`, and what runs it there is the vendored BayesTS core rather
than a sampler. So there are two implementations of this posterior, and they
should not merely agree in distribution. They agree to the bit. On
`koop$macro[[96]]` with two lags, `delta_beta = 0.98` and `delta_sigma = 0.94`,
given the same matrix normal coefficient prior and the same inverse Wishart:

``` r
y <- koop$macro[[96]]
y_eff <- y[-(1:2), ]                     # tvpvar() drops the two presample rows
k <- ncol(y)

bv <- create_bvarmodel(y, p = 2, deterministic = "const",
                       algorithm = "discount", delta_beta = 0.98,
                       delta_sigma = 0.94, iterations = 10, burnin = 0, thin = 1)
bv <- add_priors(bv, coef = list(v_i = 1),
                 sigma = list(df = k + 2, scale = apply(y_eff, 2, var)))
bv <- add_posterior_coefficients(bv)

max(abs(bv$posterior$a$mean - est$posterior$coefficients))   # 0
max(abs(bv$posterior$u_sigma$scale - est$posterior$sigma))   # 0
max(abs(bv$posterior$df - est$posterior$df))                 # 0
```

Which to reach for is a question about the rest of the work rather than about
the numbers. `bvartools` puts the model in the BayesTS file format, so it comes
with the forecasting, impulse response and model comparison machinery of that
package and with a model file that the `bayests` command line can be handed.
`tvpvar()` is in-process and returns the whole filtered and smoothed path with
the mixture intervals `tvpvar_dma()` averages over, which is what the index this
package is for is built from.

## Two deviations from the published code

* **Lags of the state.** The replication code never fills the lag blocks of the
  companion state, so it predicts from `B_1` alone. That is invisible at `p = 1`
  and wrong above it. Here the blocks are carried.
* **Missing values.** The replication code replaces them with the sample mean
  throughout. Here the filter drops a series from the periods it is missing in,
  so a series that starts halfway through the sample contributes from the date it
  starts and not before. A mean is still substituted for the principal components
  the algorithm starts from, which need a complete matrix and only set a starting
  value.

## Installation

``` r
# install.packages("remotes")
remotes::install_github("franzmohr/fincond")
```

## Checks before pushing

The continuous integration runs on Linux, macOS and Windows runners, and the
things that pass on one machine and fail on another here are the compiled
code, the system dependencies and the vignette building. So the GitHub test
suite is run locally in Docker before anything is pushed:

``` sh
bash tools/check-docker.sh
```

That builds an image from `tools/docker/Dockerfile` — `rocker/r-ver` plus
pandoc, ghostscript and qpdf, with the dependencies taken from the
`DESCRIPTION`, `Remotes` included — and runs the same `R CMD build` and
`R CMD check --as-cran` arguments as `.github/workflows/R-CMD-check.yaml`,
failing on a warning just as the workflow does. The check output is left in
`check-docker/`.

`--r-version devel` or `--r-version 4.4.3` checks against the other legs of
the matrix, `--coverage` adds the `covr` pass from
`.github/workflows/test-coverage.yaml`, and `--refresh` reinstalls the
dependencies rather than reusing the cached image layer, which is what picks
up a new `bayests` or `bvartools` commit.

## References

Koop, G., & Korobilis, D. (2014). A new index of financial conditions.
*European Economic Review, 71*, 101–116.
<https://doi.org/10.1016/j.euroecorev.2014.07.002>

Raftery, A. E., Kárný, M., & Ettler, P. (2010). Online prediction under model
uncertainty via dynamic model averaging. *Technometrics, 52*(1), 52–66.

Uhlig, H. (1997). Bayesian vector autoregressions with stochastic volatility.
*Econometrica, 65*(1), 59–73. <https://doi.org/10.2307/2171812>

West, M., & Harrison, J. (1997). *Bayesian forecasting and dynamic models*
(2nd ed.). New York: Springer.
