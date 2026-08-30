#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]

using namespace Rcpp;

// [[Rcpp::export]]
List update_alpha_delta_structured_cpp(
    const arma::mat &xcov,
    const arma::cube &psi,
    const arma::cube &ytrans,
    const arma::mat &sigma_inv,
    arma::mat h_post,
    arma::mat Q_post)
{
  int k = ytrans.n_rows;
  int p = ytrans.n_cols;
  int n = ytrans.n_slices;
  int m = xcov.n_cols;
  int d = k * p;

  int q_alpha = d * m;
  int q = q_alpha + d;

  if ((int)h_post.n_rows != q || (int)Q_post.n_rows != q || (int)Q_post.n_cols != q)
  {
    stop("h_post or Q_post has incompatible dimensions");
  }

  arma::vec y(d);
  arma::vec psi_i(d);
  arma::vec S_y(d);

  for (int iobs = 0; iobs < n; ++iobs)
  {
    y = arma::vectorise(ytrans.slice(iobs));
    psi_i = arma::vectorise(psi.slice(iobs));
    S_y = sigma_inv * y;

    // h_alpha: x_ia * Sigma^{-1} y
    for (int a = 0; a < m; ++a)
    {
      double xa = xcov(iobs, a);

      for (int r = 0; r < d; ++r)
      {
        h_post(a * d + r, 0) += xa * S_y(r);
      }
    }

    // h_delta: diag(psi_i) Sigma^{-1} y
    for (int r = 0; r < d; ++r)
    {
      h_post(q_alpha + r, 0) += psi_i(r) * S_y(r);
    }

    // Q_alpha_alpha: x_ia x_ib Sigma^{-1}
    for (int a = 0; a < m; ++a)
    {
      double xa = xcov(iobs, a);

      for (int b = 0; b < m; ++b)
      {
        double xaxb = xa * xcov(iobs, b);

        for (int col = 0; col < d; ++col)
        {
          for (int row = 0; row < d; ++row)
          {
            Q_post(a * d + row, b * d + col) +=
                xaxb * sigma_inv(row, col);
          }
        }
      }
    }

    // Q_alpha_delta: x_ia Sigma^{-1} diag(psi_i)
    // Q_delta_alpha is its transpose.
    for (int a = 0; a < m; ++a)
    {
      double xa = xcov(iobs, a);

      for (int col = 0; col < d; ++col)
      {
        double psi_col = psi_i(col);

        for (int row = 0; row < d; ++row)
        {
          double val = xa * sigma_inv(row, col) * psi_col;

          Q_post(a * d + row, q_alpha + col) += val;
          Q_post(q_alpha + col, a * d + row) += val;
        }
      }
    }

    // Q_delta_delta: diag(psi_i) Sigma^{-1} diag(psi_i)
    for (int col = 0; col < d; ++col)
    {
      double psi_col = psi_i(col);

      for (int row = 0; row < d; ++row)
      {
        Q_post(q_alpha + row, q_alpha + col) +=
            psi_i(row) * sigma_inv(row, col) * psi_col;
      }
    }
  }

  return List::create(
      Named("mean") = h_post,
      Named("precision") = Q_post);
}