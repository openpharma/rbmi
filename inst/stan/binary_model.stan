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
  // Log weight of the observed signs for one subject at fixed v.
  real probit_subject_log_weight(vector mu, vector sign_y, matrix L, vector v) {
    int K = num_elements(mu);
    vector[K - 1] e;
    real log_weight = 0;
    for (j in 1:K) {
      real conditional_mu = mu[j];
      real log_mass;
      if (j > 1) conditional_mu += L[j, 1:(j - 1)] * head(e, j - 1);
      log_mass = normal_lcdf(sign_y[j] * conditional_mu / L[j, j] | 0, 1);
      log_weight += log_mass;
      if (j < K) {
        real log_q = normal_lcdf(v[j] | 0, 1) + log_mass;
        e[j] = -sign_y[j] * std_normal_quantile_log(log_q);
      }
    }
    return log_weight;
  }
}
data {
  int<lower=1> D; // number of visits
  int<lower=1> P; // number of predictors
  int<lower=1> G; // number of covariance groups
  int<lower=1> R; // number of rows in the design matrix
  int<lower=1> B; // number of blocks
  int<lower=0> U; // number of auxiliary variables
  matrix[R, P] X; // design matrix
  vector[R] sign_y; // observed signs of the response
  array[B] int<lower=1, upper=D> K; // number of visits per block
  array[B, D] int<lower=1, upper=D> visit; // visit indices for each block
  array[B] int<lower=1> n_subject; // number of subjects per block
  array[B] int<lower=1, upper=R> start; // starting row index for each block
  array[B] int<lower=1, upper=G> cov_group; // covariance group for each block
  real<lower=0> beta_sd; // zero selects a flat coefficient prior
  real<lower=0> lkj_eta; // LKJ correlation prior parameter
}
parameters {
  vector[P] beta; // regression coefficients
  array[G] cholesky_factor_corr[D] L_Omega; // Cholesky factors of correlation matrices
  vector[U] v; // auxiliary variables
}
model {
  array[G] matrix[D, D] Omega;
  vector[R] mu = X * beta;
  int v_pos = 1;
  for (g in 1:G)
    Omega[g] = multiply_lower_tri_self_transpose(L_Omega[g]);
  v ~ std_normal(); // prior for auxiliary variables
  if (beta_sd > 0) beta ~ normal(0, beta_sd); // prior for regression coefficients
  for (g in 1:G) L_Omega[g] ~ lkj_corr_cholesky(lkj_eta); // prior for Cholesky factors of correlation matrices
  for (b in 1:B) { // loop over blocks
    array[K[b]] int visit_idx = visit[b, 1:K[b]]; // visit indices for this block
    matrix[K[b], K[b]] L = cholesky_decompose( // Cholesky factor for this block's covariance submatrix
      Omega[cov_group[b]][visit_idx, visit_idx]);
    for (i in 1:n_subject[b]) { // loop over subjects within this block
      int first_row = start[b] + (i - 1) * K[b];
      vector[K[b] - 1] subject_v;
      if (K[b] > 1) subject_v = segment(v, v_pos, K[b] - 1);
      target += probit_subject_log_weight(
        segment(mu, first_row, K[b]), segment(sign_y, first_row, K[b]),
        L, subject_v);
      v_pos += K[b] - 1;
    }
  }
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
