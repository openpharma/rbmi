functions {
  // Geweke-Hajivassiliou-Keane (GHK) log weight of one block's observed signs
  // at fixed auxiliary variables.
  //
  // See the appendix of vignette("stat_specs_binary") for the details and derivation of
  // the recursion algorithm.
  //
  // Notes:
  // - All n subjects of a block share the same K fitted visits and covariance group.
  // - Rows of Q, sign_y and v are stored in visit-major format: 
  //   subject i at visit j is element (j - 1) * n + i.
  //   Therefore the to_matrix() calls below reshape the vectors correctly into 
  //   subject by visit matrices.
  //
  // Arguments:
  // Q: design rows of the block in QR coordinates, n * K rows and P columns.
  // theta: regression coefficients in QR coordinates, length P.
  // sign_y: observed signs 2 * y - 1 when y is 0 or 1 giving -1 or 1, length n * K.
  // v: standard normal auxiliary variables, length n * (K - 1); u = Phi(v).
  // L: Cholesky factor of the latent correlation matrix of the K visits.
  // n: number of subjects in the block.
  // K: number of fitted visits in the block.
  //
  // Returns:
  // The sum over subjects of log P(observed signs | theta, L, v).
  real block_log_weight(matrix Q, vector theta, vector sign_y, vector v,
                        matrix L, int n, int K) {
    matrix[n, K] mu = to_matrix(Q * theta, n, K); // latent means, subject by visit
    matrix[n, K] s = to_matrix(sign_y, n, K);
    matrix[n, K - 1] u; // auxiliary variables on the standard normal scale
    matrix[n, K - 1] e; // innovations of the visits already processed
    real log_weight = 0;
    if (K > 1) u = to_matrix(v, n, K - 1);
    for (j in 1:K) {
      // a_j is the standardised conditional mean of visit j given earlier innovations,
      // signed so that the observed sign has probability Phi(a):
      vector[n] a = col(mu, j);
      if (j > 1) a += block(e, 1, 1, n, j - 1) * L[j, 1:(j - 1)]';
      a = col(s, j) .* a / L[j, j];
      if (j == K) {
        // The last visit needs no innovation; std_normal_lcdf sums over subjects.
        log_weight += std_normal_lcdf(a);
      } else {
        for (i in 1:n) {
          real log_mass = std_normal_lcdf(a[i]); // log p_j
          real log_u = std_normal_lcdf(u[i, j]); // log u_j
          real log_q = log_u + log_mass; // log(u_j * p_j)
          log_weight += log_mass;
          // Innovation e_j = -s_j * Phi^{-1}(u_j * p_j). The plain quantile is
          // cheaper and exact while exp(log_q) is a normal double; below that the
          // log-scale quantile keeps tiny probabilities from underflowing.
          if (log_q <= log(0.5)) {
            e[i, j] = -s[i, j] * (log_q > -600
                                  ? inv_Phi(exp(log_q))
                                  : std_normal_log_qf(log_q));
          } else {
            // Evaluate 1 - Phi(u) * Phi(a) before either CDF rounds to one.
            e[i, j] = s[i, j] * std_normal_log_qf(log_sum_exp(
              std_normal_lcdf(-u[i, j]), log_u + std_normal_lcdf(-a[i])));
          }
        }
      }
    }
    return log_weight;
  }

  // Sum of block_log_weight over a slice of blocks, for reduce_sum_static.
  //
  // Notes:
  // - The arguments first, last are required by reduce_sum_static, even if unused here.
  //
  // Arguments:
  // blocks: block indices of this slice (the sliced argument).
  // first, last: positions of the slice within all blocks (unused).
  // theta: regression coefficients in QR coordinates.
  // L_full: Cholesky factors of the D by D latent correlation matrix per group.
  // Omega: the latent correlation matrices L_full * L_full' per group.
  // well_conditioned: 1 if the smallest eigenvalue of Omega is at least min_eigen.
  // Q: design rows of all blocks.
  // sign_y: observed signs of all blocks.
  // v: auxiliary variables of all blocks.
  // K: number of fitted visits per block.
  // visit: visit indices of the fitted visits per block.
  // n_subject: number of subjects per block.
  // start: first row of Q and sign_y for the block.
  // v_start: first element of v for the block.
  // cov_group: covariance group per block.
  // leading: 1 if the block's visits are 1, ..., K.
  //
  // Returns:
  // The sum of the blocks' log weights.
  real partial_log_weight(array[] int blocks, int first, int last,
                          vector theta, array[] matrix L_full,
                          array[] matrix Omega, int well_conditioned,
                          matrix Q, vector sign_y, vector v, array[] int K,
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
          // The leading submatrix of a Cholesky factor is the factor of the
          // leading correlation submatrix.
          L = L_full[cov_group[b]][1:k, 1:k];
        } else if (well_conditioned) {
          // The eigenvalue bound keeps the direct factor of the correlation
          // submatrix accurate, and it is cheaper than the QR route.
          L = cholesky_decompose(
            Omega[cov_group[b]][visit[b, 1:k], visit[b, 1:k]]
          );
        } else {
          // A is the selected rows of L_full. QR of A' gives A * A' = R' * R.
          // L is then the upper triangular matrix in the thin QR decomposition of A, 
          // which implies that the resulting matrix is square with the same number of 
          // columns as A.
          L = qr_thin_R(
            L_full[cov_group[b]][visit[b, 1:k], ]'
          )';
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
  real<lower=0, upper=1> min_eigen; // lower bound on the smallest eigenvalue
  int<lower=1> grainsize; // blocks per reduce_sum_static partial sum
}
transformed data {
  array[B] int block_id = linspaced_int_array(B, 1, B);
}
parameters {
  vector[P] theta; // regression coefficients in QR coordinates
  array[G] cholesky_factor_corr[D] L_Gamma; // Cholesky factors before the eigenvalue truncation
  vector[U] v; // auxiliary variables
}
transformed parameters {
  vector[P] beta = R_inv * theta; // regression coefficients
}
model {
  array[G] matrix[D, D] L_full;
  array[G] matrix[D, D] Omega;
  for (g in 1:G) {
    if (min_eigen > 0) {
      // First uniform sample for the truncated correlation matrix.
      L_Gamma[g] ~ lkj_corr_cholesky(1);
      Omega[g] = add_diag(
        (1 - min_eigen) * multiply_lower_tri_self_transpose(L_Gamma[g]),
        min_eigen);
      // Then use a manual LKJ prior density for the truncated correlation matrix.
      L_full[g] = cholesky_decompose(Omega[g]);    
      target += 2 * (lkj_eta - 1) * sum(log(diagonal(L_full[g])));
    } else {
      L_full[g] = L_Gamma[g];
      Omega[g] = multiply_lower_tri_self_transpose(L_Gamma[g]);
      L_Gamma[g] ~ lkj_corr_cholesky(lkj_eta);
    }
  }
  v ~ std_normal();
  if (beta_sd > 0) beta ~ normal(0, beta_sd); // linear in theta: constant Jacobian
  target += reduce_sum_static(partial_log_weight, block_id, grainsize, theta,
                              L_full, Omega, min_eigen >= 1e-4, Q, sign_y, v,
                              K, visit, n_subject, start, v_start, cov_group,
                              leading);
}
generated quantities {
  // Only retain stochastic elements so unit diagonals do not enter diagnostics.
  array[G] vector[(D * (D - 1)) %/% 2] rho;
  if (D > 1) {
    for (g in 1:G) {
      matrix[D, D] Omega = add_diag(
        (1 - min_eigen) * multiply_lower_tri_self_transpose(L_Gamma[g]),
        min_eigen);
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
