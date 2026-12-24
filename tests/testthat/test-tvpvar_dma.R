make_data <- function(tt = 90, k = 2, seed = 5) {
  set.seed(seed)
  y <- matrix(stats::rnorm(tt * k), tt, k,
              dimnames = list(NULL, paste0("y", seq_len(k))))
  stats::ts(y, start = c(1990, 1), frequency = 4)
}

test_that("the averaged paths have the shapes the grid implies", {
  y <- make_data()
  est <- tvpvar_dma(y, p = 1, delta_beta = c(0.97, 1),
                    delta_sigma = c(0.95, 0.99))

  tt <- nrow(y) - 1
  n_beta <- (2 * 1 + 1) * 2

  expect_s3_class(est, "tvpvar_dma")
  expect_equal(nrow(est$models), 4)
  expect_equal(dim(est$weights), c(tt, 4))
  expect_equal(dim(est$posterior$coefficients), c(tt, n_beta))
  expect_equal(dim(est$posterior$coefficients_lower), c(tt, n_beta))
  expect_length(est$posterior$loglik, tt)
  expect_length(est$selected$model, tt)

  for (i in names(est$posterior)) {
    expect_true(stats::is.ts(est$posterior[[i]]), info = i)
    expect_true(all(is.finite(est$posterior[[i]])), info = i)
  }
  expect_equal(stats::tsp(est$weights), stats::tsp(est$posterior$coefficients))

  expect_equal(as.numeric(rowSums(est$weights)), rep(1, tt))
  expect_true(all(est$weights >= 0))
})

test_that("a grid of one repeated model reproduces tvpvar exactly", {
  # The averaging must not move anything when there is nothing to average over,
  # which pins the weights, the mixture moments and the mixture quantile at once.
  y <- make_data()
  one <- tvpvar(y, p = 2, delta_beta = 0.98, delta_sigma = 0.96)
  two <- tvpvar_dma(y, p = 2, delta_beta = c(0.98, 0.98), delta_sigma = 0.96,
                    alpha = 1)

  expect_equal(as.numeric(two$posterior$coefficients),
               as.numeric(one$posterior$coefficients))
  expect_equal(as.numeric(two$posterior$sigma),
               as.numeric(one$posterior$sigma))
  expect_equal(as.numeric(two$posterior$loglik),
               as.numeric(one$posterior$loglik))
  expect_equal(as.numeric(two$posterior$coefficients_lower),
               as.numeric(one$posterior$coefficients_lower),
               tolerance = 1e-10)
  expect_equal(as.numeric(two$posterior$coefficients_upper),
               as.numeric(one$posterior$coefficients_upper),
               tolerance = 1e-10)
})

test_that("without forgetting the weights are exact posterior model odds", {
  # At alpha = 1 the recursion has a closed form: the weight of a model is its
  # prior weight times the product of every predictive density it has assigned
  # so far, normalised.
  y <- make_data()
  est <- tvpvar_dma(y, p = 1, delta_beta = c(0.96, 1),
                    delta_sigma = c(0.95, 1), alpha = 1, keep_models = TRUE)

  loglik <- vapply(est$estimates,
                   function(i) as.numeric(i$posterior$loglik),
                   numeric(nrow(est$weights)))
  cumulative <- apply(loglik, 2, cumsum)
  expected <- t(apply(cumulative, 1, function(i) {
    i <- i - max(i)
    exp(i) / sum(exp(i))
  }))

  expect_equal(as.numeric(est$weights), as.numeric(expected))
})

test_that("the mixture moments and quantiles are the mixture's own", {
  y <- make_data()
  est <- tvpvar_dma(y, p = 1, delta_beta = c(0.96, 1), delta_sigma = 0.95,
                    keep_models = TRUE, level = 0.8)

  weight <- as.matrix(est$weights)
  mu <- vapply(est$estimates,
               function(i) as.numeric(i$posterior$coefficients),
               numeric(length(est$posterior$coefficients)))
  sd <- vapply(est$estimates,
               function(i) as.numeric(i$posterior$coefficients_sd),
               numeric(length(est$posterior$coefficients)))
  df <- vapply(est$estimates, function(i) as.numeric(i$posterior$df),
               numeric(nrow(weight)))

  tt <- nrow(weight)
  n_beta <- ncol(est$posterior$coefficients)
  long_weight <- apply(weight, 2, function(i) rep(i, times = n_beta))
  long_df <- apply(df, 2, function(i) rep(i, times = n_beta))

  expect_equal(as.numeric(est$posterior$coefficients),
               rowSums(long_weight * mu))

  variance <- rowSums(long_weight * (mu^2 + long_df / (long_df - 2) * sd^2)) -
    rowSums(long_weight * mu)^2
  expect_equal(as.numeric(est$posterior$coefficients_sd), sqrt(variance))

  # The interval is the quantile it claims to be: the mixture distribution
  # function evaluated at the reported bound returns the level asked for.
  for (bound in c("coefficients_lower", "coefficients_upper")) {
    at <- as.numeric(est$posterior[[bound]])
    cumulative <- rowSums(long_weight * stats::pt((at - mu) / sd, df = long_df))
    expected <- if (bound == "coefficients_lower") 0.1 else 0.9
    expect_equal(cumulative, rep(expected, length(cumulative)),
                 tolerance = 1e-8)
  }
})

test_that("dynamic model selection picks the most probable model", {
  y <- make_data()
  est <- tvpvar_dma(y, p = 1, delta_beta = c(0.96, 0.99, 1),
                    delta_sigma = c(0.95, 0.99), keep_models = TRUE)

  expect_equal(as.numeric(est$selected$model),
               as.numeric(max.col(as.matrix(est$weights),
                                  ties.method = "first")))

  # And returns that model's own path rather than an average.
  period <- 20
  chosen <- est$selected$model[period]
  expect_equal(as.numeric(est$selected$coefficients[period, ]),
               as.numeric(est$estimates[[chosen]]$posterior$coefficients[period, ]))
})

test_that("averaging beats the worst model and the weights find the drift", {
  # A series whose volatility breaks. The grid contains a constant volatility
  # model, and the weights should leave it.
  set.seed(4)
  tt <- 300
  sigma <- c(rep(0.3, tt / 2), rep(1.5, tt / 2))
  z <- numeric(tt + 1)
  for (i in seq_len(tt)) {
    z[i + 1] <- 0.6 * z[i] + stats::rnorm(1, sd = sigma[i])
  }
  y <- stats::ts(matrix(z[-1], tt, 1))

  est <- tvpvar_dma(y, p = 1, delta_beta = c(0.98, 1),
                    delta_sigma = c(0.94, 1), alpha = 0.99)

  expect_gt(sum(est$posterior$loglik), min(est$models$loglik))

  drifting <- est$models$delta_sigma < 1
  final <- as.matrix(est$weights)[nrow(est$weights), ]
  expect_gt(sum(final[drifting]), 0.9)
})

test_that("the averaging rejects what it cannot handle", {
  y <- make_data()

  expect_error(tvpvar_dma(y, p = 1, alpha = 0), "in \\(0, 1\\]")
  expect_error(tvpvar_dma(y, p = 1, alpha = 1.2), "in \\(0, 1\\]")
  expect_error(tvpvar_dma(y, p = 1, delta_beta = 0.98, delta_sigma = 0.96),
               "single model")
})
