functions {
  // The R compiler supplies the normalized log density at a reference
  // point. Recenter the kernel there, including for truncated priors.
  real kernel(real x, int kind, vector p) {
    if (kind == 1) return normal_lpdf(x | p[1], p[2]);
    if (kind == 2) return lognormal_lpdf(x | p[1], p[2]);
    if (kind == 3) return cauchy_lpdf(x | p[1], p[2]);
    if (kind == 4) return student_t_lpdf(x | p[3], p[1], p[2]);
    if (kind == 5) return gamma_lpdf(x | p[1], p[2]);
    if (kind == 6) return inv_gamma_lpdf(x | p[1], p[2]);
    if (kind == 7) return uniform_lpdf(x | p[1], p[2]);
    if (kind == 8) return beta_lpdf(x | p[1], p[2]);
    if (kind == 9) return exponential_lpdf(x | p[1]);
    if (kind == 10) return 0;       // common flat location prior
    if (kind == 11) return -log(x); // common 1 / variance prior
    reject("Undeclared RoBTT law.");
    return 0;
  }

  // Student CDF derivatives in Stan 2.32 are undefined exactly at
  // zero. The first omitted term here is cubic in x. For nu > 2 and
  // |x| < 1e-6 the absolute CDF error is below 1e-18.
  real student_log_probability(real x, real nu) {
    if (abs(x) < 1e-6) return log(0.5 + x * exp(student_t_lpdf(0 | nu, 0, 1)));
    return student_t_lcdf(x | nu, 0, 1);
  }

  // Subtract lower-tail probabilities in the nearer tail. Reflection
  // also handles an interval truncated on just one side.
  real interval_log_mass(vector bounds, array[] int finite, real mu, real s, vector theta) {
    int student = num_elements(theta) == 5;
    int reflect = finite[2] == 0 || (finite[1] == 1 && bounds[1] >= mu);
    real high = reflect == 1 ? (mu - bounds[1]) / s : (bounds[2] - mu) / s;
    real low = reflect == 1 ? (mu - bounds[2]) / s : (bounds[1] - mu) / s;
    real hi;
    real lo;
    if (student == 1) {
      hi = student_log_probability(high, 2 + theta[5]);
      if (finite[1] * finite[2] == 0) return hi;
      lo = student_log_probability(low, 2 + theta[5]);
    } else {
      hi = normal_lcdf(high | 0, 1);
      if (finite[1] * finite[2] == 0) return hi;
      lo = normal_lcdf(low | 0, 1);
    }
    return log_diff_exp(hi, lo);
  }
}
data {
  array[2] int<lower=1> N;
  vector[2] average;
  vector<lower=0>[2] ss;
  matrix[2,2] window;
  array[2,2] int<lower=0,upper=1> bounded;
  int<lower=4,upper=5> K;
  // Student components require observations, Normal components use
  // sufficient statistics even when raw data were supplied.
  vector[K == 5 ? N[1] + N[2] : 0] y;
  int<lower=1,upper=K> P;
  array[P] int<lower=1,upper=K> index;
  array[P] int<lower=1,upper=11> kind;
  matrix[P,3] hyper;
  matrix[P,2] bounds;
  array[P,2] int<lower=0,upper=1> limited;
  vector[K] reference;
  vector[P] log_prior_reference;
}
transformed data {
  vector[P] adjustment;
  for (j in 1:P) {
    adjustment[j] = log_prior_reference[j] - kernel(reference[index[j]], kind[j], hyper[j]');
  }
}
parameters {
  vector[P] z;
}
transformed parameters {
  // One common geometry. The fifth coordinate exists only in Student
  // models and is the excess degrees of freedom above two.
  vector[K] theta = reference;
  vector[2] group_sd;
  vector[2] group_mean;
  real pooled;
  // Rho can round to one before its positive complement underflows.
  // Compute both fractions from the same unconstrained coordinate.
  real rho_complement = 1 - reference[4];
  for (j in 1:P) {
    if (limited[j,1] && limited[j,2]) {
      real width = bounds[j,2] - bounds[j,1];
      theta[index[j]] = bounds[j,1] + width * inv_logit(z[j]);
      if (index[j] == 4) {
        rho_complement = (1 - bounds[j,2]) + width * inv_logit(-z[j]);
      }
    } else if (limited[j,1]) {
      theta[index[j]] = bounds[j,1] + exp(z[j]);
    } else if (limited[j,2]) {
      theta[index[j]] = bounds[j,2] - exp(z[j]);
    } else {
      theta[index[j]] = z[j];
    }
  }
  group_sd[1] = sqrt(theta[2] / (2 * theta[4]));
  group_sd[2] = sqrt(theta[2] / (2 * rho_complement));
  pooled = sqrt((N[1] * square(group_sd[1]) + N[2] * square(group_sd[2])) / (N[1] + 1.0 * N[2]));
  group_mean[1] = theta[1] - 0.5 * theta[3] * pooled;
  group_mean[2] = theta[1] + 0.5 * theta[3] * pooled;
}
model {
  for (j in 1:P) {
    if (limited[j,1] && limited[j,2]) {
      target += log(bounds[j,2] - bounds[j,1]) + log_inv_logit(z[j]) + log_inv_logit(-z[j]);
    } else if (limited[j,1] || limited[j,2]) {
      target += z[j];
    }
    if (index[j] == 4 && kind[j] == 8 && theta[4] > 0.5) {
      // The Beta kernel also uses the small tail directly. Its prior
      // adjustment and the logit Jacobian are unchanged by reflection.
      target += adjustment[j] + beta_lpdf(rho_complement | hyper[j,2], hyper[j,1]);
    } else {
      target += adjustment[j] + kernel(theta[index[j]], kind[j], hyper[j]');
    }
  }
  for (g in 1:2) {
    real s = group_sd[g];
    if (K == 5) {
      real nu = 2 + theta[5];
      s *= sqrt(theta[5] / nu);
      target += student_t_lpdf(segment(y, g == 1 ? 1 : N[1] + 1, N[g]) | nu, group_mean[g], s);
    } else {
      target += -N[g] * (0.5 * log(2 * pi()) + log(s))
                - 0.5 * (ss[g] + N[g] * square(average[g] - group_mean[g])) / square(s);
    }
    if (bounded[g,1] || bounded[g,2]) {
      target += -N[g] * interval_log_mass(window[g]', bounded[g], group_mean[g], s, theta);
    }
  }
}
