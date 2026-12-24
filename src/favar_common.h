// Helpers shared by the two factor augmented estimators in this package:
// the Koop and Korobilis filter in kk_favar.cpp and the exact discounted
// blocks in favar_discount.cpp. Both need the same companion form, the same
// transition regressors and the same principal component starting values, so
// they live here rather than being kept in step by hand.

#ifndef FINCOND_FAVAR_COMMON_H
#define FINCOND_FAVAR_COMMON_H

#include <RcppArmadillo.h>

namespace fincond
{


// Solves F X = rhs' for a small symmetric F, falling back on the pseudo-inverse
// when F is rank deficient.
//
// It regularly is, and structurally rather than by accident: the macro block is
// measured without error, so once a period has been seen its state has no
// conditional variance left, and the lag blocks of the predicted state
// covariance are exactly singular from the second period on. The pseudo-inverse
// is the right answer there rather than a rescue -- a direction that is known
// exactly needs no correction -- so the approximate solution Armadillo would
// otherwise warn about is suppressed with no_approx and taken deliberately here.
inline arma::mat right_solve(const arma::mat &rhs, const arma::mat &f)
{
  arma::mat out;
  if (arma::solve(out, f, rhs.t(),
                  arma::solve_opts::likely_sympd + arma::solve_opts::no_approx))
  {
    return out.t();
  }
  return rhs * arma::pinv(f);
}

// log density of a multivariate normal with covariance `f`, evaluated at the
// prediction error `e`. Used for the one step ahead predictive likelihood, which
// is what a dynamic model averaging layer weights the model by. Returns NA when
// the covariance is not positive definite rather than throwing: a single
// unusable period should not lose the whole path.
inline double log_density(const arma::vec &e, const arma::mat &f)
{
  double sign = 0.0;
  double log_det = 0.0;
  if (!arma::log_det(log_det, sign, f) || sign <= 0.0)
  {
    return NA_REAL;
  }
  arma::vec sol;
  if (!arma::solve(sol, f, e,
                   arma::solve_opts::likely_sympd + arma::solve_opts::no_approx))
  {
    return NA_REAL;
  }
  return -0.5 * (static_cast<double>(e.n_elem) * std::log(2.0 * M_PI) + log_det +
                 arma::dot(e, sol));
}

// The companion matrix of the transition, built from one period's coefficients.
// `beta` is vec(B) with B of n_z x (n_z p + n_const); the intercept column, when
// there is one, is the last and is returned separately in `intercept`.
inline arma::mat companion(const arma::vec &beta, const int n_z, const int p,
                    const int n_const, arma::vec &intercept)
{
  const int n_reg = n_z * p + n_const;
  const arma::mat b = arma::reshape(beta, n_z, n_reg);

  const int n_s = n_z * p;
  arma::mat comp(n_s, n_s, arma::fill::zeros);
  comp.rows(0, n_z - 1) = b.cols(0, n_s - 1);
  if (p > 1)
  {
    comp.submat(n_z, 0, n_s - 1, n_s - n_z - 1) =
      arma::eye<arma::mat>(n_s - n_z, n_s - n_z);
  }

  intercept.zeros(n_s);
  if (n_const > 0)
  {
    intercept.head(n_z) = b.col(n_reg - 1);
  }
  return comp;
}

// The regressors of the transition equation, one column per period:
// [z_{t-1}' .. z_{t-p}' (1)]'. Periods before the sample are zero, and the
// filter does not update the coefficients until period p anyway.
inline arma::mat transition_regressors(const arma::mat &z, const int p, const int n_const)
{
  const arma::uword tt = z.n_rows;
  const arma::uword n_z = z.n_cols;
  arma::mat out(n_z * p + n_const, tt, arma::fill::zeros);
  for (int j = 1; j <= p; j++)
  {
    for (arma::uword t = static_cast<arma::uword>(j); t < tt; t++)
    {
      out.submat((j - 1) * n_z, t, j * n_z - 1, t) = z.row(t - j).t();
    }
  }
  if (n_const > 0)
  {
    out.row(n_z * p + n_const - 1).ones();
  }
  return out;
}

// Principal components of an already normalised matrix, scaled the way Koop and
// Korobilis scale them: the loadings are sqrt(n_x) times the eigenvectors, and
// the factors are x L / n_x. The scale is arbitrary in a factor model but it is
// the starting value the filter runs from, so it is worth matching.
inline arma::mat principal_components(const arma::mat &x, const int n_fac)
{
  arma::mat coeff;
  arma::vec eigval;
  const arma::mat xx = arma::cov(x);
  if (!arma::eig_sym(eigval, coeff, xx))
  {
    Rcpp::stop("The principal component decomposition of 'x' failed.");
  }
  // eig_sym returns ascending eigenvalues; take the largest n_fac.
  const arma::uword n_x = x.n_cols;
  arma::mat load(n_x, n_fac);
  for (int j = 0; j < n_fac; j++)
  {
    load.col(j) = coeff.col(n_x - 1 - static_cast<arma::uword>(j));
  }
  load *= std::sqrt(static_cast<double>(n_x));
  return x * load / static_cast<double>(n_x);
}


} // namespace fincond

#endif
