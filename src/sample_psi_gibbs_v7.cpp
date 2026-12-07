#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;

// MCMC7: N(mean, sd^2) truncated to (0, Inf), exact in all regimes.
// Inversion on the upper tail (stable when mean/sd is very negative); when
// P(X > 0) underflows, exact exponential rejection sampler of Robert (1995).
double rtnorm_pos_v7(double mean, double sd)
{
  double a = -mean / sd; // standardised truncation point
  if (a < 30.0)
  {
    double p_up = R::pnorm(0.0, mean, sd, 0, 0);
    double u = R::runif(0.0, 1.0) * p_up;
    double x = R::qnorm(u, mean, sd, 0, 0);
    if (R_FINITE(x) && x >= 0.0)
      return x;
  }
  double lam = (a + std::sqrt(a * a + 4.0)) / 2.0;
  while (true)
  {
    double z = a + R::exp_rand() / lam;
    if (R::unif_rand() <= std::exp(-0.5 * (z - lam) * (z - lam)))
      return mean + sd * z;
  }
}

// Same Gibbs sweep as sample_psi_gibbs_cpp (version 4), with the exact
// truncated-normal sampler above.
// [[Rcpp::export]]
arma::mat sample_psi_gibbs_v7_cpp(
    const arma::mat &psi_i,
    const arma::vec &mean_post_psi,
    const arma::mat &prec_post_psi,
    int n_gibbs = 5)
{
  int k = psi_i.n_rows;
  int p = psi_i.n_cols;
  int d = k * p;
  if ((int)mean_post_psi.n_elem != d)
    stop("mean_post_psi has wrong length");
  if ((int)prec_post_psi.n_rows != d || (int)prec_post_psi.n_cols != d)
    stop("prec_post_psi has wrong dimension");

  arma::vec psi_vec = arma::vectorise(psi_i);
  arma::vec Q_centered = prec_post_psi * (psi_vec - mean_post_psi);
  for (int istep = 0; istep < n_gibbs; ++istep)
  {
    for (int ikp = 0; ikp < d; ++ikp)
    {
      double Qjj = prec_post_psi(ikp, ikp);
      double var_marg = 1.0 / Qjj;
      double mean_marg = mean_post_psi(ikp) - var_marg * (Q_centered(ikp) - Qjj * (psi_vec(ikp) - mean_post_psi(ikp)));
      double new_val = rtnorm_pos_v7(mean_marg, std::sqrt(var_marg));
      double diff = new_val - psi_vec(ikp);
      psi_vec(ikp) = new_val;
      Q_centered += prec_post_psi.col(ikp) * diff;
    }
  }
  return arma::reshape(psi_vec, k, p);
}
