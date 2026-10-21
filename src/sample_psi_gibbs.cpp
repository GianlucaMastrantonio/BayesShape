#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;

//// Draw from N(mean, sd^2) truncated to (0, Inf)
//double rtnorm_pos_cpp(double mean, double sd)
//{
//  double lower_prob = R::pnorm(0.0, mean, sd, 1, 0);

//  if (lower_prob < 0.0)
//    lower_prob = 0.0;
//  if (lower_prob > 1.0 - 1e-12)
//    lower_prob = 1.0 - 1e-12;

//  double u = R::runif(lower_prob, 1.0);
//  return R::qnorm(u, mean, sd, 1, 0);
//}

double rtnorm_pos_cpp(double mean, double sd)
{
  double lower_prob = R::pnorm(0.0, mean, sd, 1, 0);
  double u = R::runif(lower_prob, 1.0);
  return R::qnorm(u, mean, sd, 1, 0);
}


// [[Rcpp::export]]
arma::mat sample_psi_gibbs_cpp(
    const arma::mat &psi_i,
    const arma::vec &mean_post_psi,
    const arma::mat &prec_post_psi,
    int n_gibbs = 5)
{
  int k = psi_i.n_rows;
  int p = psi_i.n_cols;
  int d = k * p;

  if ((int)mean_post_psi.n_elem != d)
  {
    stop("mean_post_psi has wrong length");
  }

  if ((int)prec_post_psi.n_rows != d || (int)prec_post_psi.n_cols != d)
  {
    stop("prec_post_psi has wrong dimension");
  }

  arma::vec psi_vec = arma::vectorise(psi_i);
  arma::vec Q_centered = prec_post_psi * (psi_vec - mean_post_psi);

  for (int istep = 0; istep < n_gibbs; ++istep)
  {
    for (int ip = 0; ip < p; ++ip)
    {
      for (int ik = 0; ik < k; ++ik)
      {
        int ikp = ip * k + ik;

        double Qjj = prec_post_psi(ikp, ikp);
        double var_marg = 1.0 / Qjj;

        double mean_marg =
            mean_post_psi(ikp) -
            var_marg * (Q_centered(ikp) -
                        Qjj * (psi_vec(ikp) - mean_post_psi(ikp)));

        double old_val = psi_vec(ikp);
        double new_val = rtnorm_pos_cpp(mean_marg, std::sqrt(var_marg));
        double diff = new_val - old_val;

        psi_vec(ikp) = new_val;
        Q_centered += prec_post_psi.col(ikp) * diff;
      }
    }
  }

  return arma::reshape(psi_vec, k, p);
}

// [[Rcpp::export]]
arma::vec sample_psi_gibbs_cpp_new(
    const arma::vec &psi_i,
    const arma::vec &mean_post_psi,
    const arma::mat &prec_post_psi,
    int n_gibbs = 5)
{
  //int k = psi_i.n_rows;
  //int p = psi_i.n_cols;
  int d = psi_i.n_elem;

  if ((int)mean_post_psi.n_elem != d)
  {
    stop("mean_post_psi has wrong length");
  }

  if ((int)prec_post_psi.n_rows != d || (int)prec_post_psi.n_cols != d)
  {
    stop("prec_post_psi has wrong dimension");
  }
  
  arma::vec psi_vec = psi_i;
  //arma::vec psi_vec = arma::vectorise(psi_i);
  arma::vec Q_centered = prec_post_psi * (psi_vec - mean_post_psi);

  for (int istep = 0; istep < n_gibbs; ++istep)
  {
    for (int ikp = 0; ikp < d; ++ikp)
    {
      double Qjj = prec_post_psi(ikp, ikp);
      double var_marg = 1.0 / Qjj;

      double mean_marg =   mean_post_psi(ikp) - var_marg * (Q_centered(ikp) -   Qjj * (psi_vec(ikp) - mean_post_psi(ikp)));

      double old_val = psi_vec(ikp);
      double new_val = rtnorm_pos_cpp(mean_marg, std::sqrt(var_marg));
      double diff = new_val - old_val;

      psi_vec(ikp) = new_val;
      Q_centered += prec_post_psi.col(ikp) * diff;
    }
  }

  return psi_vec;
}
