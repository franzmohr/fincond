// A time varying parameter FAVAR whose parameter blocks are exact.
//
// Same model as kk_favar.cpp -- loadings and transition coefficients that drift
// as random walks, a macro block measured without error -- and the same two
// step structure. What changes is everything to do with the variances. Koop and
// Korobilis replace the priors on them with exponentially weighted moving
// averages of past squared residuals, which is a plug in and not a posterior.
// Here each block is conjugate instead:
//
// * The loadings. Row i of x is a univariate regression on the state, and the
//   rows are independent because the idiosyncratic covariance is diagonal -- it
//   has to be, or correlated errors would leave the factors nothing to explain.
//   So each row is a univariate dynamic linear model with a normal gamma
//   posterior and a discounted precision (West and Harrison 1997, sec. 10.8).
// * The transition. The equations of a VAR share their regressors, so the
//   coefficient covariance factorises as C_t kron Q_t and the block is the
//   matrix normal dynamic linear model with a discounted Wishart, the same one
//   tvpvar_discount.cpp runs. That also makes the transition covariance a full
//   matrix rather than the diagonal the moving average could produce.
//
// Both are exact Bayesian updating, so the loadings and the coefficients come
// out as Student t posteriors with credible intervals rather than as single
// paths, and so does the factor.
//
// One approximation is left, and it is the one the factor causes: the
// parameters are conditioned on a point factor path and the factor on point
// parameters, iterated to a fixed point. That is a Gibbs sampler with both
// draws replaced by their conditional means, and no amount of conjugacy inside
// the blocks repairs it -- uncertainty about the factor never reaches the
// loadings. It is the whole of what separates this estimator from a simulated
// one.

#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

#include "favar_common.h"

using namespace fincond;

// The exact block FAVAR behind add_posterior_coefficients.fcimodel() when the
// algorithm is "FavarTvpDiscount". Not exported: it takes the model object apart
// itself and assumes add_priors.fcimodel() has filled it in.
//
// [[Rcpp::export(.favar_discount)]]
Rcpp::List favar_discount(Rcpp::List object)
{
  Rcpp::List data = object["data"];
  Rcpp::List model = object["model"];
  Rcpp::List priors = object["priors"];
  Rcpp::List decay = model["decay"];

  const arma::mat y = Rcpp::as<arma::mat>(data["y"]); // tt x n_y
  const arma::mat x = Rcpp::as<arma::mat>(data["x"]); // tt x n_x

  const int p = Rcpp::as<int>(model["p"]);
  const int n_fac = Rcpp::as<int>(model["n"]);
  const bool constant = Rcpp::as<bool>(model["constant"]);
  const int passes = Rcpp::as<int>(model["iterations"]);

  const double d_u = Rcpp::as<double>(decay["u"]);           // idiosyncratic
  const double d_v = Rcpp::as<double>(decay["v"]);           // transition
  const double d_lambda = Rcpp::as<double>(decay["lambda"]); // loading state
  const double d_beta = Rcpp::as<double>(decay["beta"]);     // coefficient state

  const arma::uword tt = y.n_rows;
  const arma::uword n_y = y.n_cols;
  const arma::uword n_x = x.n_cols;
  const arma::uword n_z = n_y + static_cast<arma::uword>(n_fac);
  const arma::uword n_s = n_z * static_cast<arma::uword>(p);
  const arma::uword n_const = constant ? 1 : 0;
  const arma::uword n_reg = n_z * static_cast<arma::uword>(p) + n_const;
  const arma::uword n_obs = n_y + n_x;

  Rcpp::List prior_lambda = priors["lambda"];
  Rcpp::List prior_beta = priors["beta"];
  Rcpp::List prior_factors = priors["factors"];
  Rcpp::List prior_u = priors["u"];
  Rcpp::List prior_v = priors["v"];

  const arma::vec lambda_mu = Rcpp::as<arma::vec>(prior_lambda["mu"]);  // n_z
  const arma::mat lambda_v = Rcpp::as<arma::mat>(prior_lambda["v"]);    // n_z^2
  // The transition prior is a matrix normal, so the pair is `mean` and `cov`
  // rather than the `mu` and `v` of a prior over the vectorised coefficients.
  const arma::mat beta_mean = Rcpp::as<arma::mat>(prior_beta["mean"]);  // n_reg x n_z
  const arma::mat beta_cov = Rcpp::as<arma::mat>(prior_beta["cov"]);    // n_reg^2
  const arma::vec factor_mu = Rcpp::as<arma::vec>(prior_factors["mu"]); // n_s
  const arma::mat factor_v = Rcpp::as<arma::mat>(prior_factors["v"]);   // n_s^2
  const double u_df = Rcpp::as<double>(prior_u["df"]);
  const arma::vec u_scale = Rcpp::as<arma::vec>(prior_u["v"]);          // n_x
  const double v_df = Rcpp::as<double>(prior_v["df"]);
  const arma::mat v_scale = Rcpp::as<arma::mat>(prior_v["scale"]);      // n_z^2

  arma::mat factors;
  if (data.containsElementNamed("factors"))
  {
    factors = Rcpp::as<arma::mat>(data["factors"]);
  }
  if (factors.n_rows != tt || factors.n_cols != static_cast<arma::uword>(n_fac))
  {
    factors = principal_components(x, n_fac);
  }

  // Everything returned.
  arma::mat lambda(tt, n_x * n_z, arma::fill::zeros);
  arma::mat lambda_sd(tt, n_x * n_z, arma::fill::zeros);
  arma::mat lambda_df(tt, n_x, arma::fill::zeros);
  arma::mat u_sigma(tt, n_x, arma::fill::zeros);
  arma::mat beta(tt, n_z * n_reg, arma::fill::zeros);
  arma::mat beta_sd(tt, n_z * n_reg, arma::fill::zeros);
  arma::vec beta_df(tt, arma::fill::zeros);
  arma::mat v_sigma(tt, n_z * n_z, arma::fill::zeros);
  arma::mat factor_sd(tt, n_fac, arma::fill::zeros);
  arma::vec loglik(tt, arma::fill::zeros);

  for (int pass = 0; pass < passes; pass++)
  {
    const arma::mat z = arma::join_rows(y, factors); // tt x n_z

    // ---------------------------------------------------------------------
    // Step one, first block: the loadings. One univariate dynamic linear
    // model per row of x, each with its own discounted precision.
    // ---------------------------------------------------------------------
    for (arma::uword i = 0; i < n_x; i++)
    {
      arma::vec state = lambda_mu;
      arma::mat s_cov = lambda_v;
      double df = u_df;
      double d = u_df * u_scale(i);

      arma::mat m_path(n_z, tt, arma::fill::zeros);
      arma::cube c_path(n_z, n_z, tt, arma::fill::zeros);
      arma::vec s_path(tt, arma::fill::zeros);
      arma::vec df_path(tt, arma::fill::zeros);

      for (arma::uword t = 0; t < tt; t++)
      {
        const arma::mat r = s_cov / d_lambda;
        const double df_pred = d_u * df;
        const double d_pred = d_u * d;
        const double s_pred = d_pred / df_pred;

        if (std::isfinite(x(t, i)))
        {
          const arma::vec zt = z.row(t).t();
          const arma::vec rz = r * zt;
          // The observation variance sits inside the scale here rather than
          // beside it: in the univariate normal gamma parametrisation the
          // state covariance carries the variance estimate with it.
          const double qq = arma::dot(zt, rz) + s_pred;
          const double e = x(t, i) - arma::dot(state, zt);
          const arma::vec a = rz / qq;

          state += a * e;
          df = df_pred + 1.0;
          d = d_pred + s_pred * e * e / qq;
          const double s = d / df;
          s_cov = arma::symmatu((s / s_pred) * (r - (a * a.t()) * qq));
        }
        else
        {
          // A series that has not started yet learns nothing and forgets at
          // the rate the discounts set.
          df = df_pred;
          d = d_pred;
          s_cov = r;
        }

        m_path.col(t) = state;
        c_path.slice(t) = s_cov;
        s_path(t) = d / df;
        df_path(t) = df;
      }

      // The retrospective pass. The state gain is exactly the discount, and
      // the precision smooths harmonically, as it does in tvpvar_discount.
      arma::mat m_s = m_path;
      arma::cube c_s = c_path;
      arma::vec s_s = s_path;
      arma::vec df_s = df_path;
      for (arma::uword t = tt - 1; t-- > 0;)
      {
        m_s.col(t) = (1.0 - d_lambda) * m_path.col(t) + d_lambda * m_s.col(t + 1);
        c_s.slice(t) = arma::symmatu((1.0 - d_lambda) * c_path.slice(t) +
                                     d_lambda * d_lambda * c_s.slice(t + 1));
        df_s(t) = (1.0 - d_u) * df_path(t) + d_u * df_s(t + 1);
        s_s(t) = 1.0 / ((1.0 - d_u) / s_path(t) + d_u / s_s(t + 1));
        // The state covariance is stated relative to the variance estimate it
        // was filtered with, so it moves with the smoothed one.
        c_s.slice(t) *= s_s(t) / s_path(t);
      }

      for (arma::uword t = 0; t < tt; t++)
      {
        lambda.submat(t, i * n_z, t, (i + 1) * n_z - 1) = m_s.col(t).t();
        lambda_sd.submat(t, i * n_z, t, (i + 1) * n_z - 1) =
          arma::sqrt(c_s.slice(t).diag()).t();
        lambda_df(t, i) = df_s(t);
        u_sigma(t, i) = s_s(t);
      }
    }

    // ---------------------------------------------------------------------
    // Step one, second block: the transition coefficients, as one matrix
    // normal state against the shared design.
    // ---------------------------------------------------------------------
    const arma::mat z_lag = transition_regressors(z, p, n_const);

    {
      arma::mat state = beta_mean; // n_reg x n_z
      arma::mat s_cov = beta_cov;
      double df = v_df;
      arma::mat d = v_df * v_scale;

      arma::cube m_path(n_reg, n_z, tt, arma::fill::zeros);
      arma::cube c_path(n_reg, n_reg, tt, arma::fill::zeros);
      arma::cube s_path(n_z, n_z, tt, arma::fill::zeros);
      arma::vec df_path(tt, arma::fill::zeros);

      for (arma::uword t = 0; t < tt; t++)
      {
        // Nothing to learn from before the first complete set of lags.
        if (t >= static_cast<arma::uword>(p))
        {
          const arma::mat r = s_cov / d_beta;
          const double df_pred = d_v * df;
          const arma::mat d_pred = d_v * d;

          const arma::vec zt = z_lag.col(t);
          const arma::vec rz = r * zt;
          const double qq = arma::dot(zt, rz) + 1.0;
          const arma::vec e = z.row(t).t() - state.t() * zt;
          const arma::vec a = rz / qq;

          state += a * e.t();
          s_cov = arma::symmatu(r - (a * a.t()) * qq);
          df = df_pred + 1.0;
          d = arma::symmatu(d_pred + (e * e.t()) / qq);
        }

        m_path.slice(t) = state;
        c_path.slice(t) = s_cov;
        s_path.slice(t) = d / df;
        df_path(t) = df;
      }

      arma::cube m_s = m_path;
      arma::cube c_s = c_path;
      arma::cube s_s = s_path;
      arma::vec df_s = df_path;
      for (arma::uword t = tt - 1; t-- > 0;)
      {
        m_s.slice(t) = (1.0 - d_beta) * m_path.slice(t) + d_beta * m_s.slice(t + 1);
        c_s.slice(t) = arma::symmatu((1.0 - d_beta) * c_path.slice(t) +
                                     d_beta * d_beta * c_s.slice(t + 1));
        df_s(t) = (1.0 - d_v) * df_path(t) + d_v * df_s(t + 1);
        const arma::mat precision = (1.0 - d_v) * arma::inv_sympd(s_path.slice(t)) +
                                    d_v * arma::inv_sympd(s_s.slice(t + 1));
        s_s.slice(t) = arma::symmatu(arma::inv_sympd(arma::symmatu(precision)));
      }

      for (arma::uword t = 0; t < tt; t++)
      {
        beta.row(t) = arma::vectorise(m_s.slice(t), 1);
        const arma::vec c_diag = c_s.slice(t).diag();
        const arma::vec s_diag = s_s.slice(t).diag();
        beta_sd.row(t) = arma::vectorise(arma::sqrt(c_diag * s_diag.t()), 1);
        v_sigma.row(t) = arma::vectorise(s_s.slice(t), 1).eval();
        beta_df(t) = df_s(t);
      }
    }

    // ---------------------------------------------------------------------
    // Step two: the factors, given the parameters. A Kalman filter and a
    // Rauch-Tung-Striebel smoother on the companion form, as in kk_favar.cpp,
    // except that the transition covariance is now a full matrix and the
    // smoothed state covariance is kept rather than thrown away.
    // ---------------------------------------------------------------------
    arma::mat s_pred(n_s, tt, arma::fill::zeros);
    arma::mat s_upd(n_s, tt, arma::fill::zeros);
    arma::cube r_cov(n_s, n_s, tt, arma::fill::zeros);
    arma::cube s_cov(n_s, n_s, tt, arma::fill::zeros);
    arma::cube comp(n_s, n_s, tt, arma::fill::zeros);

    arma::mat load(n_obs, n_z, arma::fill::zeros);
    load.submat(0, 0, n_y - 1, n_y - 1) = arma::eye<arma::mat>(n_y, n_y);

    for (arma::uword t = 0; t < tt; t++)
    {
      arma::vec intercept(n_s, arma::fill::zeros);
      // beta.row(t) is vec(B_t) with B_t of n_z x n_reg, which is what the
      // companion helper expects.
      comp.slice(t) = companion(beta.row(t).t(), n_z, p, n_const, intercept);

      if (t == 0)
      {
        s_pred.col(t) = factor_mu;
        r_cov.slice(t) = factor_v;
      }
      else
      {
        s_pred.col(t) = comp.slice(t - 1) * s_upd.col(t - 1) + intercept;
        arma::mat state_var(n_s, n_s, arma::fill::zeros);
        state_var.submat(0, 0, n_z - 1, n_z - 1) =
          arma::reshape(v_sigma.row(t).t(), n_z, n_z);
        r_cov.slice(t) =
          comp.slice(t - 1) * s_cov.slice(t - 1) * comp.slice(t - 1).t() + state_var;
      }

      load.submat(n_y, 0, n_obs - 1, n_z - 1) =
        arma::reshape(lambda.row(t), n_z, n_x).t();

      arma::mat design(n_obs, n_s, arma::fill::zeros);
      design.cols(0, n_z - 1) = load;

      arma::vec obs(n_obs);
      obs.head(n_y) = y.row(t).t();
      obs.tail(n_x) = x.row(t).t();

      arma::mat meas_var(n_obs, n_obs, arma::fill::zeros);
      meas_var.submat(n_y, n_y, n_obs - 1, n_obs - 1) =
        arma::diagmat(u_sigma.row(t).t());

      arma::uvec seen(n_obs);
      arma::uword n_seen = 0;
      for (arma::uword j = 0; j < n_obs; j++)
      {
        if (std::isfinite(obs(j))) { seen(n_seen++) = j; }
      }
      seen.resize(n_seen);
      if (n_seen < n_obs)
      {
        obs = obs.elem(seen);
        design = design.rows(seen);
        meas_var = meas_var.submat(seen, seen);
      }

      r_cov.slice(t) = arma::symmatu(r_cov.slice(t));
      const arma::mat rz = r_cov.slice(t) * design.t();
      const arma::mat f = design * rz + meas_var;
      const arma::vec e = obs - design * s_pred.col(t);

      if (pass == passes - 1)
      {
        // Normal rather than Student t, and deliberately so. The factor step
        // conditions on point parameter paths -- that is the one approximation
        // left in this estimator -- and given those the predictive really is
        // normal. A t here would need degrees of freedom that no single block
        // supplies, since the measurement covariance mixes one per series from
        // the loadings with the state covariance. It is the same quantity
        // kk_favar.cpp reports, so the two are directly comparable.
        loglik(t) = log_density(e, f);
      }

      const arma::mat gain = right_solve(rz, f);
      s_upd.col(t) = s_pred.col(t) + gain * e;
      s_cov.slice(t) = arma::symmatu(r_cov.slice(t) - gain * rz.t());
    }

    arma::mat s_new = s_upd;
    arma::cube cov_new = s_cov;
    for (arma::uword t = tt - 1; t-- > 0;)
    {
      const arma::mat gain =
        right_solve(s_cov.slice(t) * comp.slice(t).t(), r_cov.slice(t + 1));
      s_new.col(t) += gain * (s_new.col(t + 1) - s_pred.col(t + 1));
      cov_new.slice(t) = arma::symmatu(
        s_cov.slice(t) + gain * (cov_new.slice(t + 1) - r_cov.slice(t + 1)) *
                           gain.t());
    }

    factors = s_new.rows(n_y, n_z - 1).t();
    for (arma::uword t = 0; t < tt; t++)
    {
      const arma::vec diagonal = cov_new.slice(t).diag();
      for (int j = 0; j < n_fac; j++)
      {
        factor_sd(t, j) =
          std::sqrt(std::max(diagonal(n_y + static_cast<arma::uword>(j)), 0.0));
      }
    }
  }

  Rcpp::List posterior =
    Rcpp::List::create(Rcpp::Named("factors") = factors,
                       Rcpp::Named("factors_sd") = factor_sd,
                       Rcpp::Named("lambda") = lambda,
                       Rcpp::Named("lambda_sd") = lambda_sd,
                       Rcpp::Named("lambda_df") = lambda_df,
                       Rcpp::Named("beta") = beta,
                       Rcpp::Named("beta_sd") = beta_sd,
                       Rcpp::Named("beta_df") = beta_df,
                       Rcpp::Named("u_sigma") = u_sigma,
                       Rcpp::Named("v_sigma") = v_sigma,
                       Rcpp::Named("loglik") = loglik);

  object["posterior"] = posterior;
  return object;
}
