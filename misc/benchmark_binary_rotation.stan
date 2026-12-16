// Research model for a bivariate probit with known means and uniform rho.
data {
  int<lower=1> N;
  array[N] int sign1;
  array[N] int sign2;
  vector[2] mu;
  int<lower=0, upper=3> method; // exact (zero means), sequential, shared, difference
}
transformed data {
  if (method == 0 && dot_self(mu) > 0)
    reject("The arcsine identity requires zero means.");
}
parameters {
  real<lower=-1, upper=1> rho;
  vector[method == 0 ? 0 : N] v;
}
model {
  v ~ std_normal();
  for (i in 1:N) {
    real r = sign1[i] * sign2[i] * rho;
    real m1 = sign1[i] * mu[1];
    real m2 = sign2[i] * mu[2];
    real a = sqrt((1+r)/2);
    real b = sqrt((1-r)/2);
    if (method == 0) {
      target += log(acos(-r) / (2*pi()));
    } else if (method == 1) {
      real mass = normal_lcdf(m1 | 0, 1);
      real z = -std_normal_quantile_log(mass + normal_lcdf(v[i] | 0, 1));
      target += mass + normal_lcdf((m2+r*z)/(2*a*b) | 0, 1);
    } else if (method == 2) {
      target += normal_lcdf(fmin(m1+b*v[i], m2-b*v[i])/a | 0, 1);
    } else {
      real mass = normal_lcdf((m1+m2)/(2*a) | 0, 1);
      real u = -std_normal_quantile_log(mass + normal_lcdf(v[i] | 0, 1));
      real lo = (-m1-a*u)/b;
      real hi = (m2+a*u)/b;
      if (lo > 0)
        target += mass + log_diff_exp(normal_lccdf(lo | 0, 1), normal_lccdf(hi | 0, 1));
      else
        target += mass + log_diff_exp(normal_lcdf(hi | 0, 1), normal_lcdf(lo | 0, 1));
    }
  }
}
