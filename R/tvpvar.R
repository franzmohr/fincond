#' Time Varying Parameter VAR with Discounted Stochastic Volatility
#'
#' Estimates a VAR whose coefficients and error covariance both drift, by
#' closed form Bayesian updating rather than by posterior simulation.
#'
#' @param x for \code{tvpvar}, an optional time-series object of exogenous
#' variables entering contemporaneously, \eqn{T \times M}. For the print
#' method, an object of class \code{"tvpvar"}.
#' @param y a time-series object of endogenous variables, \eqn{T \times K}.
#' @param p integer of the lag order of the endogenous variables.
#' @param constant logical specifying whether an intercept should be included.
#' @param delta_beta discount factor on the coefficient state, in \eqn{(0, 1]}.
#' One means constant coefficients.
#' @param delta_sigma discount factor on the error precision, in \eqn{(0, 1]}.
#' One means constant volatility.
#' @param priors an optional list of priors, see details. Missing elements are
#' filled in.
#' @param level the credible level of the intervals attached to the
#' coefficients.
#' @param smooth logical specifying whether the retrospective pass should be
#' run. The returned posterior is the smoothed one when it is and the filtered
#' one when it is not; the filtered paths are returned either way.
#'
#' @details The model is the matrix normal dynamic linear model of West and
#' Harrison (1997, ch. 16) with Uhlig's (1997) discounted Wishart on the error
#' precision,
#'
#' \deqn{y_t' = z_t' \Theta_t + e_t', \quad e_t \sim N(0, \Sigma_t)}
#' \deqn{\Theta_t = \Theta_{t-1} + \Omega_t, \quad \Omega_t \sim N(0, W_t, \Sigma_t)}
#'
#' with \eqn{z_t} the lags, the exogenous variables and the intercept, and
#' \eqn{B_t = \Theta_t'} the usual VAR coefficient matrix. It is a time varying
#' parameter VAR with stochastic volatility, and unlike
#' \code{\link{add_posterior_coefficients.fcimodel}} it is estimated exactly:
#' every recursion is Bayesian updating for the model above and what comes back
#' is a posterior, so the intervals are credible intervals.
#'
#' Two things make that possible without a sampler. Every equation of a VAR has
#' the same regressors, so the coefficient covariance factorises as
#' \eqn{C_t \otimes \Sigma_t} and only the \eqn{n \times n} factor is carried;
#' and neither the drift nor the volatility has a free variance parameter.
#' \eqn{W_t} is the discount, \eqn{R_t = C_{t-1} / \delta_\beta}, which is a
#' model rather than a plug in because the implied innovation covariance depends
#' on the data only through the past. \eqn{\Sigma_t} drifts because its Wishart
#' posterior is discounted each period, which is a stochastic volatility law in
#' its own right: multiplicative beta shocks to the precision, rather than the
#' Gaussian autoregression in the log variance that a Kim, Shephard and Chib
#' sampler uses.
#'
#' What that costs relative to a sampler is worth stating. The volatility does
#' not mean revert, and one discount factor stands in for both the persistence
#' and the variance of the volatility process, so \code{delta_sigma} is not the
#' same object as the autoregressive parameter of a log volatility. Since the
#' degrees of freedom converge to \eqn{1 / (1 - \delta_\sigma)} regardless of
#' the prior, a small \code{delta_sigma} cannot support a large \eqn{K}. Below
#' \eqn{K} the inverse Wishart is improper and every scale read off it is
#' meaningless, which \code{\link[bvartools]{check_discount_specification}}
#' refuses for every model of this family alike. Between \eqn{K} and
#' \eqn{K + 2} it is proper but its mean need not exist, which is a posterior
#' estimate of \eqn{\Sigma_t} that is not an estimate of anything, so the
#' function warns there as well.
#'
#' \code{priors} is a list with elements
#' \describe{
#'   \item{\code{coefficients}}{a list with \code{mean}, the prior mean of
#'   \eqn{\Theta_0} as an \eqn{n \times K} matrix, and \code{cov}, its
#'   \eqn{n \times n} covariance factor. Default zero and the identity. The
#'   prior is a matrix normal, and the names are the \pkg{bayests} ones for
#'   that, rather than the \code{mu} and \code{v_inv} of a prior over the
#'   vectorised coefficients, which this is not.}
#'   \item{\code{sigma}}{a list with \code{df}, the prior degrees of freedom,
#'   and \code{scale}, the \eqn{K \times K} prior estimate of \eqn{\Sigma}.
#'   Default \eqn{K + 2} and the diagonal matrix of the sample variances of
#'   \code{y}.}
#' }
#'
#' @return An object of class \code{"tvpvar"}, a list containing
#' \item{data}{the effective sample \code{y} and the design matrix \code{z}.}
#' \item{model}{the specification: lag order, dimensions and variable names.}
#' \item{discount}{the two discount factors.}
#' \item{priors}{the priors as they were used.}
#' \item{posterior}{a list of time-series objects. \code{coefficients} is the
#' posterior mean of \eqn{B_t}, one row per period, vectorised by column as in
#' \pkg{bvartools}; \code{coefficients_sd}, \code{coefficients_lower} and
#' \code{coefficients_upper} are its Student t scale and credible interval;
#' \code{sigma} is the posterior estimate of \eqn{\Sigma_t}, vectorised by
#' column; \code{df} is the degrees of freedom the interval uses;
#' \code{forecast} is the one step ahead predictive mean; \code{loglik} is the
#' one step ahead predictive log density, which is what ranks discount factors
#' against each other or this model against a sampler. \code{filtered} holds the
#' same four parameter paths from the forward pass alone.}
#'
#' @examples
#'
#' data("koop")
#'
#' est <- tvpvar(koop$macro[[96]], p = 2)
#' plot(est$posterior$sigma[, 1])
#'
#' @references
#'
#' Uhlig, H. (1997). Bayesian vector autoregressions with stochastic volatility.
#' \emph{Econometrica, 65}(1), 59--73. \doi{10.2307/2171812}
#'
#' West, M., & Harrison, J. (1997). \emph{Bayesian forecasting and dynamic
#' models} (2nd ed.). New York: Springer.
#'
#' @seealso \code{\link{create_fcimodel}} for the factor augmented model this
#' estimator is meant to replace the approximations in.
#'
#' @export
tvpvar <- function(y, x = NULL, p = 1, constant = TRUE,
                   delta_beta = 0.99, delta_sigma = 0.96,
                   priors = NULL, level = 0.9, smooth = TRUE) {

  y <- as.matrix(y)
  if (!is.numeric(y) || ncol(y) < 1) {
    stop("'y' must be a numeric matrix with at least one column.")
  }
  if (anyNA(y)) {
    stop("'y' must not contain missing values. The conjugacy the estimator ",
         "rests on ties the equations together through a single covariance ",
         "matrix, so a period cannot be observed in part.")
  }

  p <- as.integer(p)
  if (is.na(p) || p < 0) {
    stop("'p' must be a non-negative integer.")
  }
  for (i in c("delta_beta", "delta_sigma")) {
    value <- get(i)
    if (!is.numeric(value) || length(value) != 1L || is.na(value) ||
        value <= 0 || value > 1) {
      stop("'", i, "' must be a single number in (0, 1].")
    }
  }
  if (!is.numeric(level) || length(level) != 1L || level <= 0 || level >= 1) {
    stop("'level' must be a single number in (0, 1).")
  }

  tt_full <- nrow(y)
  k <- ncol(y)

  # What a discounted model cannot be is bayests's to say, not this package's:
  # the same refusals reach any model of this family, and BayesTS raises them
  # against a model file that has already been written. Asked here, they arrive
  # while the specification is still an argument. The floor on 'delta_sigma' is
  # the one that bites -- the degrees of freedom of the discounted Wishart
  # settle at 1 / (1 - delta_sigma) whatever the prior asks for, and below k the
  # inverse Wishart is improper.
  bvartools::check_discount_specification(k = k, delta_beta = delta_beta,
                                          delta_sigma = delta_sigma)

  # ts() names an unnamed matrix "Series 1" and the rest at construction, so
  # these are only NULL for a bare matrix.
  y_names <- dimnames(y)[[2]]
  if (is.null(y_names)) {
    y_names <- paste0("y", seq_len(k))
  }

  if (!is.null(x)) {
    x <- as.matrix(x)
    if (nrow(x) != tt_full) {
      stop("'x' must have as many rows as 'y'.")
    }
    if (anyNA(x)) {
      stop("'x' must not contain missing values.")
    }
    x_names <- dimnames(x)[[2]]
    if (is.null(x_names)) {
      x_names <- paste0("x", seq_len(ncol(x)))
    }
  } else {
    x_names <- character(0)
  }

  if (tt_full <= p) {
    stop("Not enough periods for ", p, " lags.")
  }

  # The design, one row per period of the effective sample: the lags of y, then
  # the exogenous variables, then the intercept last, which is the order
  # bvartools and the Koop and Korobilis code both use.
  rows <- seq.int(p + 1L, tt_full)
  z <- NULL
  z_names <- character(0)
  if (p > 0) {
    for (i in seq_len(p)) {
      z <- cbind(z, y[rows - i, , drop = FALSE])
      z_names <- c(z_names, paste0(y_names, ".l", i))
    }
  }
  if (!is.null(x)) {
    z <- cbind(z, x[rows, , drop = FALSE])
    z_names <- c(z_names, x_names)
  }
  if (constant) {
    z <- cbind(z, 1)
    z_names <- c(z_names, "const")
  }
  if (is.null(z)) {
    stop("The model has no regressors. Set 'p' above zero, pass 'x', or keep ",
         "the intercept.")
  }
  dimnames(z) <- list(NULL, z_names)

  y_eff <- y[rows, , drop = FALSE]
  tt <- nrow(y_eff)
  n_reg <- ncol(z)

  # Priors. Only the initial conditions are priors: the drift and the volatility
  # are the two discount factors and have none.
  if (is.null(priors)) {
    priors <- list()
  }
  prior_beta <- priors[["coefficients"]]
  if (is.null(prior_beta)) {
    prior_beta <- list()
  }
  if (is.null(prior_beta[["mean"]])) {
    prior_beta[["mean"]] <- matrix(0, n_reg, k)
  }
  if (is.null(prior_beta[["cov"]])) {
    prior_beta[["cov"]] <- diag(1, n_reg)
  }
  prior_beta[["mean"]] <- matrix(prior_beta[["mean"]], n_reg, k)
  prior_beta[["cov"]] <- matrix(prior_beta[["cov"]], n_reg, n_reg)

  prior_sigma <- priors[["sigma"]]
  if (is.null(prior_sigma)) {
    prior_sigma <- list()
  }
  if (is.null(prior_sigma[["df"]])) {
    prior_sigma[["df"]] <- k + 2
  }
  if (is.null(prior_sigma[["scale"]])) {
    prior_sigma[["scale"]] <- diag(apply(y_eff, 2, stats::var), k)
  }
  prior_sigma[["scale"]] <- matrix(prior_sigma[["scale"]], k, k)
  if (prior_sigma[["df"]] <= 0) {
    stop("The prior degrees of freedom must be positive.")
  }

  # The degrees of freedom settle at 1 / (1 - delta_sigma) whatever the prior
  # says, so a short memory on the volatility cannot carry a wide system.
  if (delta_sigma < 1 && 1 / (1 - delta_sigma) < k + 2) {
    warning("With delta_sigma = ", delta_sigma, " the degrees of freedom ",
            "settle at ", format(1 / (1 - delta_sigma), digits = 3),
            ", which is too few for a ", k, " variable system. Raise it ",
            "above ", format(1 - 1 / (k + 2), digits = 4), ".")
  }

  priors <- list(coefficients = prior_beta, sigma = prior_sigma)

  result <- .tvpvar_discount(y = y_eff, f = z,
                             m0 = prior_beta[["mean"]],
                             c0 = prior_beta[["cov"]],
                             n0 = prior_sigma[["df"]],
                             s0 = prior_sigma[["scale"]],
                             delta_beta = delta_beta,
                             delta_sigma = delta_sigma,
                             smooth = smooth)

  # Within a row the coefficients run down the columns of B_t, so equation
  # varies fastest and regressor slowest.
  beta_names <- paste0(rep(y_names, times = n_reg), "_",
                       rep(z_names, each = k))
  sigma_names <- paste0(rep(y_names, times = k), "_", rep(y_names, each = k))

  tsp_y <- stats::tsp(stats::as.ts(y))
  if (is.null(tsp_y)) {
    start <- p + 1
    frequency <- 1
  } else {
    frequency <- tsp_y[3]
    start <- tsp_y[1] + p / frequency
  }
  as_ts <- function(object, names = NULL) {
    object <- stats::ts(object, start = start, frequency = frequency)
    if (!is.null(names) && !is.null(dim(object))) {
      dimnames(object)[[2]] <- names
    }
    object
  }

  chosen <- if (smooth && !is.null(result[["smoothed"]])) {
    result[["smoothed"]]
  } else {
    result[["filtered"]]
  }

  alpha <- (1 - level) / 2
  df <- as.numeric(chosen[["df"]])
  quantile <- matrix(stats::qt(1 - alpha, df = df), tt, n_reg * k)

  posterior <- list(
    coefficients = as_ts(chosen[["coefficients"]], beta_names),
    coefficients_sd = as_ts(chosen[["coefficients_sd"]], beta_names),
    coefficients_lower =
      as_ts(chosen[["coefficients"]] - quantile * chosen[["coefficients_sd"]],
            beta_names),
    coefficients_upper =
      as_ts(chosen[["coefficients"]] + quantile * chosen[["coefficients_sd"]],
            beta_names),
    sigma = as_ts(chosen[["sigma"]], sigma_names),
    df = as_ts(df),
    forecast = as_ts(result[["forecast"]], y_names),
    loglik = as_ts(as.numeric(result[["loglik"]])),
    filtered = list(
      coefficients = as_ts(result[["filtered"]][["coefficients"]], beta_names),
      coefficients_sd =
        as_ts(result[["filtered"]][["coefficients_sd"]], beta_names),
      sigma = as_ts(result[["filtered"]][["sigma"]], sigma_names),
      df = as_ts(as.numeric(result[["filtered"]][["df"]]))
    )
  )

  object <- list(
    data = list(y = as_ts(y_eff, y_names), z = as_ts(z, z_names)),
    model = list(algorithm = "VarTvpDiscount",
                 p = p, constant = constant, k = k, n_reg = n_reg,
                 smooth = smooth, level = level,
                 names = list(y = y_names, z = z_names)),
    discount = list(beta = delta_beta, sigma = delta_sigma),
    priors = priors,
    posterior = posterior
  )

  class(object) <- "tvpvar"

  return(object)
}

#' @rdname tvpvar
#'
#' @param ... not used.
#'
#' @export
print.tvpvar <- function(x, ...) {
  cat("Time varying parameter VAR with discounted stochastic volatility\n\n")
  cat("Variables:  ", paste(x[["model"]][["names"]][["y"]], collapse = ", "),
      "\n", sep = "")
  cat("Lags:       ", x[["model"]][["p"]], "\n", sep = "")
  cat("Periods:    ", nrow(x[["data"]][["y"]]), "\n", sep = "")
  cat("Discount:   beta ", x[["discount"]][["beta"]], ", sigma ",
      x[["discount"]][["sigma"]], "\n", sep = "")
  cat("Log predictive likelihood: ",
      format(sum(x[["posterior"]][["loglik"]], na.rm = TRUE), digits = 6),
      "\n", sep = "")
  invisible(x)
}
