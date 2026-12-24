make_data <- function(tt = 120, k = 3, seed = 42) {
  set.seed(seed)
  y <- matrix(stats::rnorm(tt * k), tt, k,
              dimnames = list(NULL, paste0("y", seq_len(k))))
  stats::ts(y, start = c(1990, 1), frequency = 4)
}

test_that("the estimated paths have the shapes the model implies", {
  y <- make_data()
  est <- tvpvar(y, p = 2)

  tt <- nrow(y) - 2
  n_reg <- 3 * 2 + 1
  n_beta <- n_reg * 3

  expect_s3_class(est, "tvpvar")
  expect_equal(dim(est$posterior$coefficients), c(tt, n_beta))
  expect_equal(dim(est$posterior$coefficients_sd), c(tt, n_beta))
  expect_equal(dim(est$posterior$sigma), c(tt, 9))
  expect_length(est$posterior$df, tt)
  expect_length(est$posterior$loglik, tt)
  expect_equal(dim(est$posterior$filtered$coefficients), c(tt, n_beta))

  for (i in c("coefficients", "coefficients_sd", "coefficients_lower",
              "coefficients_upper", "sigma", "df", "forecast", "loglik")) {
    expect_true(stats::is.ts(est$posterior[[i]]), info = i)
    expect_true(all(is.finite(est$posterior[[i]])), info = i)
  }

  # The effective sample starts p periods into y and everything is dated by it.
  expect_equal(stats::start(est$posterior$coefficients), c(1990, 3))
  expect_equal(stats::tsp(est$posterior$sigma),
               stats::tsp(est$posterior$coefficients))

  expect_equal(dimnames(est$posterior$coefficients)[[2]][1:3],
               c("y1_y1.l1", "y2_y1.l1", "y3_y1.l1"))
  expect_equal(utils::tail(dimnames(est$posterior$coefficients)[[2]], 1),
               "y3_const")

  # An unnamed matrix is named after the model rather than left blank.
  bare <- tvpvar(matrix(stats::rnorm(60), 30, 2), p = 1)
  expect_equal(bare$model$names$y, c("y1", "y2"))
})

test_that("without discounting the filter is the exact conjugate posterior", {
  # The one check that settles whether the recursions are right. With both
  # discount factors at one the model is a constant coefficient VAR with a
  # constant covariance, whose matrix normal inverse Wishart posterior is
  # available in closed form, so the final period of the filter has a known
  # answer rather than a plausible one.
  y <- make_data()
  est <- tvpvar(y, p = 2, delta_beta = 1, delta_sigma = 1, smooth = FALSE)

  z <- as.matrix(est$data$z)
  y_eff <- as.matrix(est$data$y)
  m0 <- est$priors$coefficients$mean
  c0_inv <- solve(est$priors$coefficients$cov)
  n0 <- est$priors$sigma$df
  d0 <- n0 * est$priors$sigma$scale

  c_t <- solve(c0_inv + crossprod(z))
  m_t <- c_t %*% (c0_inv %*% m0 + crossprod(z, y_eff))
  n_t <- n0 + nrow(y_eff)
  d_t <- d0 + crossprod(y_eff) + t(m0) %*% c0_inv %*% m0 -
    t(m_t) %*% solve(c_t) %*% m_t
  s_t <- d_t / n_t

  last <- nrow(y_eff)
  expect_equal(as.numeric(est$posterior$coefficients[last, ]),
               as.numeric(t(m_t)))
  expect_equal(matrix(est$posterior$sigma[last, ], 3, 3), s_t,
               ignore_attr = TRUE)
  expect_equal(as.numeric(est$posterior$df[last]), n_t)

  # And the reported scale is the one the matrix t implies.
  expect_equal(as.numeric(est$posterior$coefficients_sd[last, ]),
               as.numeric(t(sqrt(outer(diag(c_t), diag(s_t))))))
})

test_that("the reported log likelihood is the multivariate t predictive", {
  y <- make_data()
  delta_beta <- 0.99
  delta_sigma <- 0.95
  est <- tvpvar(y, p = 2, delta_beta = delta_beta, delta_sigma = delta_sigma,
                smooth = FALSE)

  z <- as.matrix(est$data$z)
  y_eff <- as.matrix(est$data$y)
  k <- ncol(y_eff)

  m <- est$priors$coefficients$mean
  cc <- est$priors$coefficients$cov
  df <- est$priors$sigma$df
  d <- df * est$priors$sigma$scale

  expected <- numeric(nrow(y_eff))
  for (i in seq_len(nrow(y_eff))) {
    r <- cc / delta_beta
    df_pred <- delta_sigma * df
    d_pred <- delta_sigma * d
    zt <- z[i, ]
    q <- as.numeric(t(zt) %*% r %*% zt) + 1
    e <- y_eff[i, ] - as.numeric(t(m) %*% zt)
    psi <- q * d_pred / df_pred
    expected[i] <- lgamma((df_pred + k) / 2) - lgamma(df_pred / 2) -
      (k / 2) * log(df_pred * pi) -
      0.5 * as.numeric(determinant(psi, logarithm = TRUE)$modulus) -
      ((df_pred + k) / 2) * log1p(as.numeric(t(e) %*% solve(psi, e)) / df_pred)
    a <- r %*% zt / q
    m <- m + a %*% t(e)
    cc <- r - (a %*% t(a)) * q
    df <- df_pred + 1
    d <- d_pred + outer(e, e) / q
  }

  expect_equal(as.numeric(est$posterior$loglik), expected)
})

test_that("smoothing a constant model returns the final posterior everywhere", {
  y <- make_data()
  est <- tvpvar(y, p = 2, delta_beta = 1, delta_sigma = 1, smooth = TRUE)

  last <- nrow(est$data$y)
  for (i in c("coefficients", "coefficients_sd", "sigma", "df")) {
    path <- as.matrix(est$posterior[[i]])
    expect_equal(path, matrix(path[last, ], nrow(path), ncol(path),
                              byrow = TRUE),
                 ignore_attr = TRUE, info = i)
  }

  # The filtered paths are not flat, so the check above is not vacuous.
  expect_gt(diff(range(est$posterior$filtered$coefficients[, 1])), 0)
})

test_that("a drifting coefficient and a volatility break are recovered", {
  set.seed(11)
  tt <- 400
  beta <- 0.2 + 0.5 * seq(0, 1, length.out = tt)
  sigma <- c(rep(0.3, tt / 2), rep(1.2, tt / 2))
  y <- numeric(tt + 1)
  for (i in seq_len(tt)) {
    y[i + 1] <- beta[i] * y[i] + stats::rnorm(1, sd = sigma[i])
  }
  y <- stats::ts(matrix(y[-1], tt, 1))

  est <- tvpvar(y, p = 1, constant = FALSE, delta_beta = 0.98,
                delta_sigma = 0.94)

  beta <- beta[-1]
  sigma <- sigma[-1]
  beta_hat <- as.numeric(est$posterior$coefficients)
  sigma_hat <- sqrt(as.numeric(est$posterior$sigma))

  expect_gt(stats::cor(beta, beta_hat), 0.9)
  expect_gt(stats::cor(sigma, sigma_hat), 0.9)
  expect_equal(mean(sigma_hat[1:199]), 0.3, tolerance = 0.15)
  expect_equal(mean(sigma_hat[200:399]), 1.2, tolerance = 0.15)
})

test_that("exogenous variables enter contemporaneously", {
  y <- make_data(k = 2)
  x <- stats::ts(matrix(stats::rnorm(nrow(y) * 2), nrow(y), 2),
                 start = stats::start(y), frequency = stats::frequency(y))
  dimnames(x)[[2]] <- c("a", "b")

  est <- tvpvar(y, x = x, p = 1)

  expect_equal(est$model$names$z, c("y1.l1", "y2.l1", "a", "b", "const"))
  expect_equal(as.numeric(est$data$z[, "a"]), as.numeric(x[-1, 1]))
})

test_that("the estimator rejects what it cannot handle", {
  y <- make_data()

  expect_error(tvpvar(y, p = 2, delta_beta = 0), "in \\(0, 1\\]")
  expect_error(tvpvar(y, p = 2, delta_sigma = 1.5), "in \\(0, 1\\]")
  expect_error(tvpvar(y, p = nrow(y) + 1), "Not enough periods")
  expect_error(tvpvar(y, p = 0, constant = FALSE), "no regressors")
  expect_error(tvpvar(y, p = 2, level = 1), "in \\(0, 1\\)")

  y_na <- y
  y_na[5, 2] <- NA
  expect_error(tvpvar(y_na, p = 2), "missing values")

  # The degrees of freedom settle at 1 / (1 - delta_sigma) whatever the prior,
  # so a short memory cannot carry a wide system. Between k and k + 2 the
  # inverse Wishart is proper but its mean need not exist, which is a warning.
  expect_warning(tvpvar(y, p = 2, delta_sigma = 0.7), "degrees of freedom")
})

test_that("a discount bayests refuses is refused here too", {
  y <- make_data()

  # Below k the inverse Wishart is improper, and that is a refusal every model
  # of this family shares. It is asked of the framework rather than restated
  # here, so the message is the framework's and a refusal added there arrives
  # without this package being changed.
  expect_error(tvpvar(y, p = 2, delta_sigma = 0.5), "too small for")
  expect_error(tvpvar_dma(y, p = 1, delta_beta = c(0.98, 1),
                          delta_sigma = c(0.5, 0.95)), "too small for")
})

test_that("tvpvar() agrees with the framework's own VarTvpDiscount", {
  skip_on_cran()

  # The same posterior has two implementations now -- this one, and the
  # vendored BayesTS core that bvartools reaches as VarTvpDiscount -- so they
  # are held to agreeing exactly rather than merely in distribution. Both are
  # closed form and consume no random numbers, so anything above zero here is a
  # divergence in the filter and not Monte Carlo error.
  y <- make_data()
  k <- ncol(y)
  y_eff <- y[-(1:2), , drop = FALSE]
  scale <- apply(y_eff, 2, stats::var)

  est <- tvpvar(y, p = 2, delta_beta = 0.98, delta_sigma = 0.94)

  bv <- bvartools::create_bvarmodel(
    y, p = 2, deterministic = "const", algorithm = "discount",
    delta_beta = 0.98, delta_sigma = 0.94,
    iterations = 10, burnin = 0, thin = 1)
  expect_equal(bv$model$algorithm, est$model$algorithm)

  bv <- bvartools::add_priors(bv, coef = list(v_i = 1),
                              sigma = list(df = k + 2, scale = scale))
  bv <- bvartools::add_posterior_coefficients(bv)

  expect_equal(unname(bv$posterior$a$mean),
               unname(matrix(as.numeric(est$posterior$coefficients),
                             nrow(y_eff))))
  expect_equal(unname(bv$posterior$u_sigma$scale),
               unname(matrix(as.numeric(est$posterior$sigma), nrow(y_eff))))
  expect_equal(as.numeric(bv$posterior$df), as.numeric(est$posterior$df))
})

test_that("the estimator is deterministic", {
  y <- make_data()
  expect_identical(as.numeric(tvpvar(y, p = 2)$posterior$coefficients),
                   as.numeric(tvpvar(y, p = 2)$posterior$coefficients))
})
