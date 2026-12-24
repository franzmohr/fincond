#' Dynamic Model Averaging over Discount Factors
#'
#' Fits \code{\link{tvpvar}} over a grid of discount factors and averages the
#' results by their one step ahead predictive likelihood, in the manner of
#' Raftery, Karny and Ettler (2010).
#'
#' @param y a time-series object of endogenous variables, \eqn{T \times K}.
#' @param x an optional time-series object of exogenous variables entering
#' contemporaneously, \eqn{T \times M}.
#' @param p integer of the lag order of the endogenous variables.
#' @param constant logical specifying whether an intercept should be included.
#' @param delta_beta a vector of discount factors on the coefficient state.
#' @param delta_sigma a vector of discount factors on the error precision. The
#' grid is every combination of the two.
#' @param alpha the forgetting factor on the model weights, in \eqn{(0, 1]}.
#' One is recursive Bayesian model averaging, in which the weights are exact
#' posterior model probabilities; below one the weights forget, so that which
#' discount factor is preferred may change over the sample.
#' @param priors an optional list of priors, passed to \code{\link{tvpvar}}.
#' @param level the credible level of the intervals attached to the
#' coefficients.
#' @param smooth logical specifying which set of parameter paths is averaged.
#' The weights are online whatever it is set to, see details.
#' @param keep_models logical specifying whether the fitted models themselves
#' should be returned alongside the average.
#'
#' @details Each point of the grid is a model in its own right, and because
#' \code{\link{tvpvar}} is closed form each one costs milliseconds, so the
#' averaging is the cheap part rather than the expensive one. The weights follow
#' the usual two step recursion. They are carried forward by
#'
#' \deqn{\pi_{t|t-1,j} \propto \pi_{t-1|t-1,j}^\alpha}
#'
#' and then updated by the predictive density each model assigned to what
#' actually happened,
#'
#' \deqn{\pi_{t|t,j} \propto \pi_{t|t-1,j} \, p_j(y_t \mid y_{1:t-1}).}
#'
#' Those predictive densities are the multivariate Student t of the model and
#' are exact, so at \code{alpha = 1} the weights are exact posterior model
#' probabilities and nothing in the average is approximate. Below one they
#' discount the past, which is what lets the preferred amount of parameter drift
#' change over the sample.
#'
#' The weights are a function of the one step ahead predictive densities and so
#' are online by construction, whether or not \code{smooth} is set. What
#' \code{smooth} chooses is only which of each model's parameter paths is
#' averaged.
#'
#' The averaged posterior is a finite mixture of matrix Student t distributions,
#' not a Student t. Its mean and standard deviation are computed exactly,
#' including the spread across models, and the credible interval is the exact
#' quantile of the mixture, found by bisection between the smallest and largest
#' of the component quantiles.
#'
#' @return An object of class \code{"tvpvar_dma"}, a list containing
#' \item{models}{a data frame of the grid, one row per model, with the
#' cumulative predictive likelihood each one earned.}
#' \item{weights}{a time-series object of the model probabilities
#' \eqn{\pi_{t|t,j}}, one column per model, and \code{weights_predictive} the
#' same before the period was seen, which is what the forecast is averaged
#' with.}
#' \item{posterior}{a list of time-series objects, the same set
#' \code{\link{tvpvar}} returns. \code{coefficients} and \code{sigma} are the
#' averages; \code{coefficients_sd} is the standard deviation of the mixture;
#' \code{coefficients_lower} and \code{coefficients_upper} are its exact
#' quantiles; \code{forecast} is the averaged one step ahead predictive mean;
#' \code{loglik} is the predictive log density of the average, which is what
#' compares this against anything else.}
#' \item{selected}{the dynamic model selection path: the index of the most
#' probable model in each period, and its parameter paths.}
#' \item{estimates}{the fitted models, when \code{keep_models} is \code{TRUE}.}
#'
#' @examples
#'
#' data("koop")
#'
#' est <- tvpvar_dma(koop$macro[[96]], p = 2,
#'                   delta_beta = c(0.97, 0.99), delta_sigma = c(0.94, 0.98))
#' est$models
#'
#' @references
#'
#' Koop, G., & Korobilis, D. (2014). A new index of financial conditions.
#' \emph{European Economic Review, 71}, 101--116.
#' \doi{10.1016/j.euroecorev.2014.07.002}
#'
#' Raftery, A. E., Karny, M., & Ettler, P. (2010). Online prediction under model
#' uncertainty via dynamic model averaging. \emph{Technometrics, 52}(1), 52--66.
#' \doi{10.1198/TECH.2009.08104}
#'
#' @seealso \code{\link{tvpvar}}
#'
#' @export
tvpvar_dma <- function(y, x = NULL, p = 1, constant = TRUE,
                       delta_beta = c(0.96, 0.98, 0.99, 1),
                       delta_sigma = c(0.94, 0.96, 0.99),
                       alpha = 0.99, priors = NULL, level = 0.9,
                       smooth = TRUE, keep_models = FALSE) {

  if (!is.numeric(alpha) || length(alpha) != 1L || is.na(alpha) ||
      alpha <= 0 || alpha > 1) {
    stop("'alpha' must be a single number in (0, 1].")
  }

  grid <- expand.grid(delta_beta = delta_beta, delta_sigma = delta_sigma,
                      KEEP.OUT.ATTRS = FALSE)
  n_models <- nrow(grid)
  if (n_models < 2) {
    stop("The grid has a single model. Use tvpvar() directly.")
  }

  # The grid is checked whole, before any of it is estimated, so that a
  # specification no discounted model can carry is one error rather than one per
  # grid point. tvpvar() asks the same question of its own single pair.
  bvartools::check_discount_specification(k = NCOL(y), delta_beta = delta_beta,
                                          delta_sigma = delta_sigma)

  estimates <- vector("list", n_models)
  for (j in seq_len(n_models)) {
    estimates[[j]] <- tvpvar(y = y, x = x, p = p, constant = constant,
                             delta_beta = grid[j, "delta_beta"],
                             delta_sigma = grid[j, "delta_sigma"],
                             priors = priors, level = level, smooth = smooth)
  }

  # as.matrix() leaves the time series attributes on a multivariate ts, and
  # they get in the way of the array arithmetic below, so the paths are taken
  # down to bare matrices and dated again at the end.
  strip <- function(i) {
    i <- as.matrix(i)
    matrix(as.numeric(i), nrow(i), ncol(i))
  }

  template <- estimates[[1]]
  tt <- nrow(template[["data"]][["y"]])
  n_beta <- ncol(template[["posterior"]][["coefficients"]])

  # The predictive densities every model assigned to what actually happened.
  # A period a model could not evaluate is given no weight in it rather than
  # taking the whole model down.
  loglik <- vapply(estimates,
                   function(i) as.numeric(i[["posterior"]][["loglik"]]),
                   numeric(tt))
  loglik[!is.finite(loglik)] <- -Inf

  # The weight recursion, carried in logs. Model probabilities are forgotten at
  # the rate alpha and then updated by the predictive density.
  log_weight <- matrix(0, tt, n_models)
  log_weight_pred <- matrix(0, tt, n_models)
  log_predictive <- numeric(tt)
  log_current <- rep(-log(n_models), n_models)

  log_sum_exp <- function(i) {
    largest <- max(i)
    if (!is.finite(largest)) {
      return(largest)
    }
    largest + log(sum(exp(i - largest)))
  }

  for (t in seq_len(tt)) {
    log_pred <- alpha * log_current
    log_pred <- log_pred - log_sum_exp(log_pred)

    log_joint <- log_pred + loglik[t, ]
    log_predictive[t] <- log_sum_exp(log_joint)

    if (is.finite(log_predictive[t])) {
      log_current <- log_joint - log_predictive[t]
    } else {
      # No model could evaluate this period. Carry the weights and move on.
      log_current <- log_pred
    }
    log_weight[t, ] <- log_current
    log_weight_pred[t, ] <- log_pred
  }

  weight <- exp(log_weight)
  # The forecast is made before the period is seen, so it is averaged with the
  # weights as they stood before the update rather than after it.
  weight_pred <- exp(log_weight_pred)

  # The mixture. Its mean is the weighted mean and its variance is the weighted
  # variance of the components plus the variance of their means, which is the
  # part that a single model cannot express.
  coefficients <- matrix(0, tt, n_beta)
  second <- matrix(0, tt, n_beta)
  sigma <- matrix(0, tt, ncol(template[["posterior"]][["sigma"]]))
  forecast <- matrix(0, tt, ncol(template[["posterior"]][["forecast"]]))

  component_mean <- array(0, c(tt, n_beta, n_models))
  component_sd <- array(0, c(tt, n_beta, n_models))
  component_df <- matrix(0, tt, n_models)

  for (j in seq_len(n_models)) {
    mu <- strip(estimates[[j]][["posterior"]][["coefficients"]])
    sd <- strip(estimates[[j]][["posterior"]][["coefficients_sd"]])
    df <- as.numeric(estimates[[j]][["posterior"]][["df"]])

    component_mean[, , j] <- mu
    component_sd[, , j] <- sd
    component_df[, j] <- df

    # The variance of a Student t on df degrees of freedom is df/(df - 2) times
    # the square of its scale, and is not defined below two.
    inflation <- ifelse(df > 2, df / (df - 2), NA_real_)

    coefficients <- coefficients + weight[, j] * mu
    second <- second + weight[, j] * (mu^2 + inflation * sd^2)
    sigma <- sigma + weight[, j] * strip(estimates[[j]][["posterior"]][["sigma"]])
    forecast <- forecast +
      weight_pred[, j] * strip(estimates[[j]][["posterior"]][["forecast"]])
  }

  coefficients_sd <- sqrt(pmax(second - coefficients^2, 0))

  interval <- mixture_quantile(component_mean, component_sd, component_df,
                               weight, level)

  # Dynamic model selection: the single most probable model in each period.
  selected <- max.col(weight, ties.method = "first")
  selected_coefficients <- matrix(0, tt, n_beta)
  selected_sigma <- matrix(0, tt, ncol(sigma))
  for (j in seq_len(n_models)) {
    rows <- selected == j
    if (any(rows)) {
      selected_coefficients[rows, ] <-
        strip(estimates[[j]][["posterior"]][["coefficients"]])[rows, , drop = FALSE]
      selected_sigma[rows, ] <-
        strip(estimates[[j]][["posterior"]][["sigma"]])[rows, , drop = FALSE]
    }
  }

  tsp_y <- stats::tsp(template[["posterior"]][["coefficients"]])
  as_ts <- function(object, names = NULL) {
    object <- stats::ts(object, start = tsp_y[1], frequency = tsp_y[3])
    if (!is.null(names) && !is.null(dim(object))) {
      dimnames(object)[[2]] <- names
    }
    object
  }

  beta_names <- dimnames(template[["posterior"]][["coefficients"]])[[2]]
  sigma_names <- dimnames(template[["posterior"]][["sigma"]])[[2]]
  model_names <- paste0("b", grid[["delta_beta"]], "_s", grid[["delta_sigma"]])

  grid[["loglik"]] <- colSums(loglik)

  object <- list(
    models = grid,
    weights = as_ts(weight, model_names),
    weights_predictive = as_ts(weight_pred, model_names),
    posterior = list(
      coefficients = as_ts(coefficients, beta_names),
      coefficients_sd = as_ts(coefficients_sd, beta_names),
      coefficients_lower = as_ts(interval[["lower"]], beta_names),
      coefficients_upper = as_ts(interval[["upper"]], beta_names),
      sigma = as_ts(sigma, sigma_names),
      forecast = as_ts(forecast, template[["model"]][["names"]][["y"]]),
      loglik = as_ts(log_predictive)
    ),
    selected = list(
      model = as_ts(selected),
      coefficients = as_ts(selected_coefficients, beta_names),
      sigma = as_ts(selected_sigma, sigma_names)
    ),
    data = template[["data"]],
    model = c(template[["model"]], list(alpha = alpha, n_models = n_models)),
    priors = template[["priors"]]
  )

  if (keep_models) {
    object[["estimates"]] <- estimates
  }

  class(object) <- "tvpvar_dma"

  return(object)
}

#' Quantiles of a mixture of Student t distributions
#'
#' The averaged posterior is a mixture and not a member of any of the families
#' it mixes, so its quantiles have no closed form. They do have exact bounds:
#' a mixture quantile lies between the smallest and the largest of the component
#' quantiles at the same level, because the mixture distribution function lies
#' between the smallest and the largest of the component distribution functions.
#' Bisection from that bracket halves the interval forty times, which is past
#' what the result can represent, and runs over the whole array at once. It is
#' the expensive part of the call: everything else about an average over a grid
#' of closed form models costs milliseconds.
#'
#' @param mu array of component means, periods by parameters by models.
#' @param sd array of component scales, the same shape.
#' @param df matrix of degrees of freedom, periods by models.
#' @param weight matrix of model probabilities, periods by models.
#' @param level the credible level.
#'
#' @return A list with the matrices \code{lower} and \code{upper}.
#'
#' @noRd
mixture_quantile <- function(mu, sd, df, weight, level) {

  tt <- dim(mu)[1]
  n_beta <- dim(mu)[2]
  n_models <- dim(mu)[3]

  # Held as a list of matrices rather than indexed out of the array each time,
  # which also keeps a single parameter from dropping to a vector.
  component_mean <- lapply(seq_len(n_models),
                           function(j) matrix(mu[, , j], tt, n_beta))
  component_sd <- lapply(seq_len(n_models),
                         function(j) matrix(sd[, , j], tt, n_beta))

  target <- c((1 - level) / 2, 1 - (1 - level) / 2)

  solve_one <- function(probability) {
    lower <- NULL
    upper <- NULL
    for (j in seq_len(n_models)) {
      component <- component_mean[[j]] +
        stats::qt(probability, df = df[, j]) * component_sd[[j]]
      lower <- if (is.null(lower)) component else pmin(lower, component)
      upper <- if (is.null(upper)) component else pmax(upper, component)
    }

    for (i in seq_len(40)) {
      middle <- (lower + upper) / 2
      cumulative <- matrix(0, tt, n_beta)
      for (j in seq_len(n_models)) {
        cumulative <- cumulative +
          weight[, j] * stats::pt((middle - component_mean[[j]]) /
                                    component_sd[[j]], df = df[, j])
      }
      below <- cumulative < probability
      lower[below] <- middle[below]
      upper[!below] <- middle[!below]
    }

    (lower + upper) / 2
  }

  list(lower = solve_one(target[1]), upper = solve_one(target[2]))
}

#' @rdname tvpvar_dma
#'
#' @param ... not used.
#'
#' @export
print.tvpvar_dma <- function(x, ...) {
  cat("Dynamic model averaging over ", x[["model"]][["n_models"]],
      " discount factor pairs\n\n", sep = "")
  cat("Variables:  ", paste(x[["model"]][["names"]][["y"]], collapse = ", "),
      "\n", sep = "")
  cat("Lags:       ", x[["model"]][["p"]], "\n", sep = "")
  cat("Periods:    ", nrow(x[["data"]][["y"]]), "\n", sep = "")
  cat("Forgetting: ", x[["model"]][["alpha"]], "\n", sep = "")
  cat("Log predictive likelihood of the average: ",
      format(sum(x[["posterior"]][["loglik"]], na.rm = TRUE), digits = 6),
      "\n\n", sep = "")

  weights <- as.matrix(x[["weights"]])
  final <- as.numeric(weights[nrow(weights), ])
  best <- order(final, decreasing = TRUE)[seq_len(min(5, length(final)))]
  cat("Most probable in the final period:\n")
  summary <- x[["models"]][best, c("delta_beta", "delta_sigma")]
  summary[["weight"]] <- round(final[best], 4)
  print(summary, row.names = FALSE)

  invisible(x)
}
