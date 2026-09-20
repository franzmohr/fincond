// A time varying parameter VAR with discounted conjugate stochastic volatility.
//
// Unlike the Koop and Korobilis filter next door, nothing here is approximate.
// The model is the matrix normal dynamic linear model of West and Harrison
// (1997, ch. 16) with Uhlig's (1997) discounted Wishart on the observation
// precision, and every recursion below is exact Bayesian updating for it. What
// it buys over a Gibbs sampler is that the whole posterior is closed form.
//
//   y_t' = z_t' Theta_t + e_t',        e_t ~ N(0, Sigma_t)
//   Theta_t = Theta_{t-1} + Omega_t,   Omega_t ~ N(0, W_t, Sigma_t)
//
// with Theta_t of n_reg x K, so that B_t = Theta_t' is the usual VAR
// coefficient matrix. Two things make this conjugate where a general TVP-VAR is
// not:
//
// * Every equation of a VAR has the same regressors, so the coefficient
//   covariance factorises as C_t kron Sigma_t and only the n_reg x n_reg factor
//   has to be carried. That is the matrix normal structure, and it is why the
//   forecast scale q_t below is a scalar.
// * Neither the drift covariance W_t nor the volatility has a free parameter.
//   W_t is the discount, R_t = C_{t-1}/delta_beta, which is an exact model
//   rather than a plug in: the implied innovation covariance depends on the
//   data only through the past, so the state space model is well defined.
//   Sigma_t drifts because its Wishart posterior is discounted each period,
//   which is a genuine stochastic volatility law -- multiplicative beta shocks
//   to the precision rather than a Gaussian autoregression in the log variance.
//
// The price of the conjugacy is that the volatility does not mean revert and
// that one discount factor stands in for both the persistence and the variance
// of the volatility process. See the package vignette.

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

namespace
{

// Log density of the K dimensional Student t with `nu` degrees of freedom and
// scale matrix `psi`, evaluated at the forecast error `e`. This is the one step
// ahead predictive of the model and so the quantity that ranks discount factors
// against each other, or this model against a sampler.
//
// Returns NA when the scale is not positive definite rather than throwing: a
// single unusable period should not lose the whole path.
double log_mvt(const arma::vec &e, const arma::mat &psi, const double nu)
{
  const double k = static_cast<double>(e.n_elem);

  arma::mat chol_psi;
  if (!arma::chol(chol_psi, arma::symmatu(psi), "lower"))
  {
    return NA_REAL;
  }

  const double log_det = 2.0 * arma::accu(arma::log(chol_psi.diag()));
  const arma::vec sol = arma::solve(arma::trimatl(chol_psi), e);
  const double quad = arma::dot(sol, sol);

  return R::lgammafn(0.5 * (nu + k)) - R::lgammafn(0.5 * nu) -
         0.5 * k * std::log(nu * M_PI) - 0.5 * log_det -
         0.5 * (nu + k) * std::log1p(quad / nu);
}

// The marginal scale of each coefficient. Theta_t is matrix t about m with left
// covariance C and right covariance S, so element (i, j) has scale
// sqrt(C_ii S_jj) on nu degrees of freedom. Returned in the row major order the
// R side vectorises B_t by, which is column major in B and so row major in
// Theta.
arma::rowvec coefficient_scale(const arma::mat &c, const arma::mat &s)
{
  const arma::vec c_diag = c.diag();
  const arma::vec s_diag = s.diag();
  return arma::vectorise(arma::sqrt(c_diag * s_diag.t()), 1);
}

} // namespace

// Time varying parameter VAR with discounted stochastic volatility.
//
// The engine behind tvpvar(). Takes the design matrix already built so that the
// lag and deterministic bookkeeping stays on the R side.
//
// [[Rcpp::export(.tvpvar_discount)]]
Rcpp::List tvpvar_discount(const arma::mat &y, const arma::mat &f,
                           const arma::mat &m0, const arma::mat &c0,
                           const double n0, const arma::mat &s0,
                           const double delta_beta, const double delta_sigma,
                           const bool smooth)
{
  const arma::uword tt = y.n_rows;
  const arma::uword k = y.n_cols;
  const arma::uword n = f.n_cols;

  // The posterior as it currently stands: (Theta_t | Sigma) is matrix normal
  // about `m` with left covariance `c`, and Sigma is inverse Wishart with `df`
  // degrees of freedom and sum of squares `d`.
  arma::mat m = m0;
  arma::mat c = c0;
  double df = n0;
  arma::mat d = n0 * s0;

  // Filtered paths, kept whole because the retrospective pass runs over them.
  arma::cube m_path(n, k, tt, arma::fill::zeros);
  arma::cube c_path(n, n, tt, arma::fill::zeros);
  arma::cube s_path(k, k, tt, arma::fill::zeros);
  arma::vec df_path(tt, arma::fill::zeros);

  arma::vec loglik(tt, arma::fill::zeros);
  arma::mat forecast(tt, k, arma::fill::zeros);

  for (arma::uword t = 0; t < tt; t++)
  {
    // Evolution. The coefficient state gains variance by being discounted, and
    // the precision loses information by the same device, which leaves its
    // point estimate alone and lets it drift.
    const arma::mat r = c / delta_beta;
    const double df_pred = delta_sigma * df;
    const arma::mat d_pred = delta_sigma * d;
    const arma::mat s_pred = d_pred / df_pred;

    // Forecast. Because every equation shares the design, the whole measurement
    // covariance is q_t Sigma with q_t a scalar -- no K x K solve is needed
    // here and no (n_reg K) x (n_reg K) covariance is ever formed.
    const arma::vec z = f.row(t).t();
    const arma::vec rz = r * z;
    const double q = arma::dot(z, rz) + 1.0;
    const arma::vec fc = m.t() * z;
    const arma::vec e = y.row(t).t() - fc;

    forecast.row(t) = fc.t();
    loglik(t) = log_mvt(e, q * s_pred, df_pred);

    // Update.
    const arma::vec a = rz / q;
    m += a * e.t();
    c = arma::symmatu(r - (a * a.t()) * q);
    df = df_pred + 1.0;
    d = arma::symmatu(d_pred + (e * e.t()) / q);

    m_path.slice(t) = m;
    c_path.slice(t) = c;
    s_path.slice(t) = d / df;
    df_path(t) = df;
  }

  // Assemble one set of paths from a cube of coefficient means, a cube of left
  // covariances, a cube of covariance estimates and a vector of degrees of
  // freedom. Used for the filtered and the smoothed output alike.
  auto collect = [&](const arma::cube &mm, const arma::cube &cc,
                     const arma::cube &ss, const arma::vec &nn) {
    arma::mat coefficients(tt, n * k, arma::fill::zeros);
    arma::mat coefficients_sd(tt, n * k, arma::fill::zeros);
    arma::mat sigma(tt, k * k, arma::fill::zeros);
    for (arma::uword t = 0; t < tt; t++)
    {
      coefficients.row(t) = arma::vectorise(mm.slice(t), 1);
      coefficients_sd.row(t) = coefficient_scale(cc.slice(t), ss.slice(t));
      sigma.row(t) = arma::vectorise(ss.slice(t), 1).eval();
    }
    return Rcpp::List::create(Rcpp::Named("coefficients") = coefficients,
                              Rcpp::Named("coefficients_sd") = coefficients_sd,
                              Rcpp::Named("sigma") = sigma,
                              Rcpp::Named("df") = nn);
  };

  Rcpp::List filtered = collect(m_path, c_path, s_path, df_path);
  Rcpp::RObject smoothed = R_NilValue;

  if (smooth && tt > 1)
  {
    // The retrospective pass. For a random walk whose predicted covariance is
    // C_{t-1}/delta the Rauch-Tung-Striebel gain is exactly delta times the
    // identity, so the mean recursion is backward exponential smoothing and the
    // covariance one collapses with it:
    //
    //   m_t^T = (1 - d) m_t + d m_{t+1}^T
    //   C_t^T = (1 - d) C_t + d^2 C_{t+1}^T
    //
    // The volatility smooths the same way on the precision scale, which is the
    // retrospective distribution of a discounted Wishart.
    arma::cube m_s = m_path;
    arma::cube c_s = c_path;
    arma::cube s_s = s_path;
    arma::vec df_s = df_path;

    for (arma::uword t = tt - 1; t-- > 0;)
    {
      m_s.slice(t) = (1.0 - delta_beta) * m_path.slice(t) +
                     delta_beta * m_s.slice(t + 1);
      c_s.slice(t) = arma::symmatu((1.0 - delta_beta) * c_path.slice(t) +
                                   delta_beta * delta_beta * c_s.slice(t + 1));

      df_s(t) = (1.0 - delta_sigma) * df_path(t) + delta_sigma * df_s(t + 1);

      const arma::mat precision =
        (1.0 - delta_sigma) * arma::inv_sympd(s_path.slice(t)) +
        delta_sigma * arma::inv_sympd(s_s.slice(t + 1));
      s_s.slice(t) = arma::symmatu(arma::inv_sympd(arma::symmatu(precision)));
    }

    smoothed = collect(m_s, c_s, s_s, df_s);
  }

  return Rcpp::List::create(Rcpp::Named("filtered") = filtered,
                            Rcpp::Named("smoothed") = smoothed,
                            Rcpp::Named("forecast") = forecast,
                            Rcpp::Named("loglik") = loglik);
}
