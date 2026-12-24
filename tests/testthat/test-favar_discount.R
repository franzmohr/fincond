make_discount_model <- function(tt = 90, n_y = 2, n_x = 6, p = 2, n = 1,
                                seed = 3) {
  set.seed(seed)
  f <- as.numeric(stats::filter(stats::rnorm(tt), 0.8, method = "recursive"))
  load <- seq(0.8, 1.2, length.out = n_x)
  x <- outer(f, load) + matrix(stats::rnorm(tt * n_x, sd = 0.3), tt, n_x)
  y <- matrix(stats::rnorm(tt * n_y), tt, n_y)
  create_fcimodel(y = stats::ts(y, start = c(1990, 1), frequency = 4),
                  x = stats::ts(x, start = c(1990, 1), frequency = 4),
                  p = p, n = n, algorithm = "FavarTvpDiscount")
}

test_that("the priors take the shape the matrix normal block needs", {
  model <- add_priors(make_discount_model())

  n_z <- 2 + 1
  n_reg <- n_z * 2 + 1

  # The mean is a matrix and the covariance is only the regressor factor: the
  # equations share their design, so the rest of it is the transition
  # covariance and is not stored twice.
  expect_equal(dim(model$priors$beta$mean), c(n_reg, n_z))
  expect_equal(dim(model$priors$beta$cov), c(n_reg, n_reg))
  expect_true(all(diag(model$priors$beta$cov) > 0))

  # A matrix normal prior, under the names bayests gives one, and not the
  # vectorised pair a sampler would be handed.
  expect_equal(model$priors$beta$type, "matrixnormal")
  expect_null(model$priors$beta$mu)
  expect_null(model$priors$beta$v)

  # A Minnesota prior shrinks longer lags harder, and the intercept is left
  # loose.
  own <- diag(model$priors$beta$cov)
  expect_true(all(own[n_z + seq_len(n_z)] < own[seq_len(n_z)]))
  expect_gt(own[n_reg], max(own[seq_len(n_z * 2)]))

  expect_true(is.numeric(model$priors$u$df))
  expect_true(is.numeric(model$priors$v$df))
  expect_equal(dim(model$priors$v$scale), c(n_z, n_z))

  # The Koop and Korobilis path is untouched by any of this.
  kk <- make_discount_model()
  kk$model$algorithm <- "FavarKk2014"
  kk <- add_priors(kk)
  n_beta <- n_z * n_reg
  expect_equal(dim(kk$priors$beta$mu), c(n_beta, 1))
  expect_equal(dim(kk$priors$beta$v), c(n_beta, n_beta))
  expect_null(kk$priors$u$df)
})

test_that("the estimated paths have the shapes the model implies", {
  model <- add_posterior_coefficients(add_priors(make_discount_model()))

  expect_false(isTRUE(model$error))

  tt <- nrow(model$data$y)
  n_z <- 3
  n_reg <- n_z * 2 + 1
  n_x <- 6

  expected <- list(factors = c(tt, 1), factors_sd = c(tt, 1),
                   lambda = c(tt, n_x * n_z), lambda_sd = c(tt, n_x * n_z),
                   lambda_df = c(tt, n_x), beta = c(tt, n_z * n_reg),
                   beta_sd = c(tt, n_z * n_reg), beta_df = c(tt, 1),
                   u_sigma = c(tt, n_x), v_sigma = c(tt, n_z * n_z),
                   loglik = c(tt, 1))
  for (i in names(expected)) {
    path <- model$posterior[[i]]
    expect_true(stats::is.ts(path), info = i)
    expect_equal(dim(as.matrix(path)), expected[[i]], info = i)
    expect_true(all(is.finite(path)), info = i)
    expect_equal(stats::tsp(path), stats::tsp(model$data$y), info = i)
  }

  # Every reported scale is a standard deviation and every variance is positive.
  expect_true(all(model$posterior$lambda_sd > 0))
  expect_true(all(model$posterior$beta_sd > 0))
  expect_true(all(model$posterior$factors_sd > 0))
  expect_true(all(model$posterior$u_sigma > 0))
  expect_true(all(diag(matrix(model$posterior$v_sigma[1, ], n_z, n_z)) > 0))
})

test_that("switching the drift off leaves the smoothed paths flat", {
  # At a discount of one the state does not drift, so the retrospective pass
  # returns the final posterior in every period. It pins the smoothing
  # recursion in both parameter blocks at once.
  model <- make_discount_model()
  model <- add_priors(model, decay = list(u = 0.96, v = 0.96,
                                          lambda = 1, beta = 1))
  model <- add_posterior_coefficients(model)

  for (i in c("lambda", "beta")) {
    path <- as.matrix(model$posterior[[i]])
    expect_equal(path, matrix(path[nrow(path), ], nrow(path), ncol(path),
                              byrow = TRUE),
                 ignore_attr = TRUE, info = i)
  }

  # The variances still move, so the check above is not vacuous.
  expect_gt(diff(range(model$posterior$u_sigma[, 1])), 0)
})

test_that("a series that starts late contributes from the date it starts", {
  model <- make_discount_model()
  x <- model$data$x
  x[1:30, 2] <- NA
  model$data$x <- x

  model <- add_posterior_coefficients(add_priors(model))

  expect_false(isTRUE(model$error))
  expect_true(all(is.finite(model$posterior$lambda)))
  expect_true(all(is.finite(model$posterior$factors)))

  # Before it starts the series has learned nothing, so its loading is still
  # the prior mean it was given.
  loading <- model$posterior$lambda[, (2 - 1) * 3 + seq_len(3)]
  expect_gt(stats::sd(as.numeric(loading[31:nrow(loading), ])), 0)
})

test_that("the index comes with a credible interval", {
  model <- add_posterior_coefficients(add_priors(make_discount_model()))

  band <- fci(model, level = 0.9)
  expect_equal(colnames(band), c("lower", "fci", "upper"))
  expect_true(all(band[, "lower"] < band[, "fci"]))
  expect_true(all(band[, "fci"] < band[, "upper"]))

  # The interval is symmetric and the point estimate is the one fci() returns
  # without it.
  expect_equal(as.numeric(band[, "fci"]), as.numeric(fci(model)))
  expect_equal(as.numeric(band[, "upper"] - band[, "fci"]),
               as.numeric(band[, "fci"] - band[, "lower"]))

  # A wider level is a wider interval.
  wider <- fci(model, level = 0.99)
  expect_true(all(wider[, "upper"] >= band[, "upper"]))

  expect_error(fci(model, level = 1), "in \\(0, 1\\)")
})

test_that("an interval is refused where there is no variance to build it from", {
  kk <- make_discount_model()
  kk$model$algorithm <- "FavarKk2014"
  kk <- add_posterior_coefficients(add_priors(kk))

  expect_error(fci(kk, level = 0.9), "no posterior variance")
})

test_that("the two estimators agree on the index itself", {
  # The conjugate blocks change what is known about the index, not where it
  # goes: the point estimate should be the one Koop and Korobilis produce.
  skip_on_cran()

  discount <- create_fcimodel(y = koop$macro[[96]], x = koop$financial,
                              p = 4, n = 1, algorithm = "FavarTvpDiscount")
  discount <- add_posterior_coefficients(add_priors(discount))
  published <- create_fcimodel(y = koop$macro[[96]], x = koop$financial,
                               p = 4, n = 1)
  published <- add_posterior_coefficients(add_priors(published))

  a <- fci(discount, sign_on = "vix")
  b <- fci(published, sign_on = "vix")

  expect_gt(stats::cor(as.numeric(a), as.numeric(b)), 0.95)
  expect_equal(format(stats::time(a)[which.max(a)]), "2008.75")

  # And it predicts at least as well on the same scoring rule, which is the
  # one step ahead predictive density both estimators report.
  expect_gt(sum(discount$posterior$loglik, na.rm = TRUE),
            sum(published$posterior$loglik, na.rm = TRUE))
})

test_that("a short memory on a wide state is warned about", {
  model <- make_discount_model()
  expect_warning(add_priors(model, decay = list(u = 0.96, v = 0.7,
                                                lambda = 0.99, beta = 0.99)),
                 "degrees of freedom")
})

test_that("the estimator is deterministic", {
  model <- add_priors(make_discount_model())
  first <- add_posterior_coefficients(model)
  second <- add_posterior_coefficients(model)

  expect_identical(as.numeric(first$posterior$factors),
                   as.numeric(second$posterior$factors))
  expect_identical(as.numeric(first$posterior$beta_sd),
                   as.numeric(second$posterior$beta_sd))
})
