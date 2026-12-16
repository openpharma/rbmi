functions {
  // Normal quantile from a log probability, without tail clipping.
  real std_normal_quantile_log(real lp) {
    real small_lp = lp < log(0.5) ? lp : log1m_exp(lp);
    real q;
    if (small_lp > -36) {
      q = inv_Phi(exp(small_lp));
    } else {
      q = -sqrt(-2 * small_lp);
      for (k in 1:6) {
        real lcdf = normal_lcdf(q | 0, 1);
        q -= (lcdf - small_lp) * exp(lcdf - normal_lpdf(q | 0, 1));
      }
    }
    return lp < log(0.5) ? q : -q;
  }
  // GHK log weight of one block's observed signs at fixed auxiliary variables.
  // Rows of Q, sign_y and v are visit-major: subject i at visit j is (j - 1) * n + i.
  real block_log_weight(matrix Q, vector theta, vector sign_y, vector v,
                        matrix L, int n, int K) {
    matrix[n, K] mu = to_matrix(Q * theta, n, K);
    matrix[n, K] s = to_matrix(sign_y, n, K);
    matrix[n, K - 1] u;
    matrix[n, K - 1] e;
    real log_weight = 0;
    if (K > 1) u = to_matrix(v, n, K - 1);
    for (j in 1:K) {
      vector[n] a = col(mu, j);
      if (j > 1) a += block(e, 1, 1, n, j - 1) * L[j, 1:(j - 1)]';
      a = col(s, j) .* a / L[j, j];
      if (j == K) {
        log_weight += std_normal_lcdf(a);
      } else {
        for (i in 1:n) {
          real log_mass = std_normal_lcdf(a[i]);
          real log_q = std_normal_lcdf(u[i, j]) + log_mass;
          log_weight += log_mass;
          e[i, j] = -s[i, j] * std_normal_quantile_log(log_q);
        }
      }
    }
    return log_weight;
  }
  real partial_log_weight(array[] int blocks, int first, int last,
                          vector theta, array[] matrix L_full, matrix Q,
                          vector sign_y, vector v, array[] int K,
                          array[,] int visit, array[] int n_subject,
                          array[] int start, array[] int v_start,
                          array[] int cov_group, array[] int leading) {
    real total = 0;
    for (b in blocks) {
      int k = K[b];
      int n = n_subject[b];
      matrix[k, k] L;
      vector[n * (k - 1)] block_v;
      if (k == 1) {
        L = rep_matrix(1.0, 1, 1);
      } else {
        block_v = segment(v, v_start[b], n * (k - 1));
        if (leading[b]) {
          L = L_full[cov_group[b]][1:k, 1:k];
        } else {
          // A is the selected rows of L_full. QR of A' gives A * A' = R' * R.
          L = qr_thin_R(L_full[cov_group[b]][visit[b, 1:k], ]')';
        }
      }
      total += block_log_weight(block(Q, start[b], 1, n * k, cols(Q)), theta,
                                segment(sign_y, start[b], n * k), block_v, L,
                                n, k);
    }
    return total;
  }
}
data {
  int<lower=1> D; // number of visits
  int<lower=1> P; // number of predictors
  int<lower=1> G; // number of covariance groups
  int<lower=1> R; // number of rows in the design matrix
  int<lower=1> B; // number of blocks
  int<lower=0> U; // number of auxiliary variables
  matrix[R, P] Q; // design matrix in QR coordinates
  matrix[P, P] R_inv; // maps QR coefficients to the regression coefficients
  vector[R] sign_y; // observed signs of the response
  array[B] int<lower=1, upper=D> K; // number of visits per block
  array[B, D] int<lower=1, upper=D> visit; // visit indices for each block
  array[B] int<lower=1> n_subject; // number of subjects per block
  array[B] int<lower=1, upper=R> start; // starting row index for each block
  array[B] int<lower=1> v_start; // starting auxiliary index for each block
  array[B] int<lower=1, upper=G> cov_group; // covariance group for each block
  array[B] int<lower=0, upper=1> leading; // block visits are 1, ..., K
  real<lower=0> beta_sd; // zero selects a flat coefficient prior
  real<lower=0> lkj_eta; // LKJ correlation prior parameter
  int<lower=1> grainsize; // blocks per reduce_sum_static partial sum
}
transformed data {
  array[B] int block_id = linspaced_int_array(B, 1, B);
}
parameters {
  vector[P] theta; // regression coefficients in QR coordinates
  array[G] cholesky_factor_corr[D] L_Omega; // Cholesky factors of correlation matrices
  vector[U] v; // auxiliary variables
}
transformed parameters {
  vector[P] beta = R_inv * theta; // regression coefficients
}
model {
  for (g in 1:G) L_Omega[g] ~ lkj_corr_cholesky(lkj_eta);
  v ~ std_normal();
  if (beta_sd > 0) beta ~ normal(0, beta_sd); // linear in theta: constant Jacobian
  target += reduce_sum_static(partial_log_weight, block_id, grainsize, theta,
                              L_Omega, Q, sign_y, v, K, visit, n_subject,
                              start, v_start, cov_group, leading);
}
generated quantities {
  // Only retain stochastic elements so unit diagonals do not enter diagnostics.
  array[G] vector[D * (D - 1) / 2] rho;
  if (D > 1) {
    for (g in 1:G) {
      matrix[D, D] Omega = multiply_lower_tri_self_transpose(L_Omega[g]);
      int k = 1;
      for (col in 1:(D - 1)) {
        for (row in (col + 1):D) {
          rho[g][k] = Omega[row, col];
          k += 1;
        }
      }
    }
  }
}
