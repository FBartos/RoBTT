functions {
  // The R compiler supplies the normalized log density at a reference
  // point. Recenter the kernel there, including for truncated priors.
  // MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
  // BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
  // same quantities.
  //' Scalar prior log densities before truncation
  //'
  //' The transformed data and model blocks use the same `kernel()`.
  //'
  //' @section Model and estimand of a scalar prior:
  //' Each free coordinate has a law from `.plan()`. For a proper base
  //' density \eqn{f} restricted to \eqn{(a,b)}, the target there is
  //' \deqn{\log \pi(x)=\log f(x)-\log \int_a^b f(t)\,dt.}
  //' The common reference measures are \eqn{d\mu} and \eqn{dv/v}.
  //'
  //' @section Derivation:
  //' 1. `kind` 1 to 4 use Normal, lognormal (log units), Cauchy and
  //'    Student densities with location and scale in `p` and Student df
  //'    in slot 3. Kinds 5 to 9 use gamma (shape, rate), inverse gamma
  //'    (shape, scale), uniform (limits), beta (shapes) and exponential
  //'    (rate). Each log density includes its base normalizer.
  //' 2. At the prior median \eqn{r} from `BayesTools::bt_quantile()`,
  //'    `.stan_data()` supplies `BayesTools::bt_log_density()` of the
  //'    restricted law. The missing constant is independent of \eqn{x}.
  //'    \deqn{\mathrm{adjustment}=\log\pi(r)-\log f(r),\qquad \log\pi(x)=\mathrm{adjustment}+\mathrm{kernel}(x).}
  //' 3. For kinds 10 and 11 the log kernels are zero and \eqn{-\log v}.
  //'    The references 0 and 1 give zero adjustment. For a beta density,
  //'    \eqn{f_{a,b}(\rho)=f_{b,a}(1-\rho)} by symmetry of the beta
  //'    constant. Reflection retains the original adjustment.
  //'
  //' @section What must not change:
  //' Use the same reference constants across models. A point has mass
  //' one and contributes no continuous density.
  //'
  //' @section Decisions:
  //' None recorded
  //' @section Checks:
  //' `tests/testthat/test-target.R` and `tests/testthat/test-maths-s2.R`
  //' @param x Physical value.
  //' @param kind Law index in `.laws`.
  //' @param p Ordered hyperparameters.
  //' @return Base log density or log reference weight.
  //' @noRd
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
  // Student CDF approximation derived in interval_log_mass().
  real student_log_probability(real x, real nu) {
    if (abs(x) < 1e-6) return log(0.5 + x * exp(student_t_lpdf(0 | nu, 0, 1)));
    return student_t_lcdf(x | nu, 0, 1);
  }

  // Subtract lower-tail probabilities in the nearer tail. Reflection
  // also handles an interval truncated on just one side.
  // MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
  // BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
  // same quantities.
  //' Retention probability for one group
  //'
  //' The likelihood uses this normalizer once per retained observation.
  //'
  //' @section Model and estimand of window mass:
  //' For \eqn{Y=\mu+sZ} with standard Normal or standard Student
  //' \eqn{Z} of CDF \eqn{F}, compute \eqn{\log P(L\le Y\le U)}.
  //'
  //' @section Derivation:
  //' 1. Set \eqn{a=(L-\mu)/s,\ b=(U-\mu)/s}. Symmetry gives
  //'    \deqn{P(L\le Y\le U)=F(b)-F(a)=F(-a)-F(-b).}
  //'    `low, high` are \eqn{(-b,-a)} for an infinite upper bound
  //'    or a window to the right of the mean, otherwise \eqn{(a,b)}.
  //' 2. For one finite end the lower probability is zero. Otherwise
  //'    `log_diff_exp(hi, lo)` subtracts the probabilities on the log scale.
  //' 3. For Student \eqn{\nu=2+\mathrm{theta}_5}, the density is even,
  //'    so \eqn{f'(0)=0}. Near zero `student_log_probability()` uses
  //'    \eqn{F(x)=1/2+xf(0)+O(x^3)} before taking logs.
  //'
  //' @section What must not change:
  //' Use the likelihood scale, including the Student variance correction.
  //' An unbounded window has log mass zero and bypasses this function.
  //'
  //' @section Decisions:
  //' None recorded
  //' @section Checks:
  //' `tests/testthat/test-target.R` and `tests/testthat/test-maths-s2.R`
  //' @param bounds Window endpoints.
  //' @param finite Flags for actual endpoints.
  //' @param mu Group location.
  //' @param s Sampling scale.
  //' @param theta Physical coordinates, with excess df only for Student models.
  //' @return Log probability of retention.
  //' @noRd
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
// MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
// BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
// same quantities.
//' Joint density of an independent two-group comparison
//'
//' The sampler and `.stan_target()` use the same density for each
//' component of `RoBTT()`. Parameter definitions follow the RoBTT help.
//'
//' @section Model and estimand of the joint target:
//' Before exclusion the groups have means \eqn{m_g}, SDs \eqn{\sigma_g}
//' and independent observations \eqn{Y_{gi}=m_g+s_g Z_{gi}}.
//' The standardized errors have a common standard Normal or Student
//' law with density \eqn{f} and CDF \eqn{F}. Condition on the resolved
//' windows \eqn{[L_g,U_g]} and retained sizes \eqn{n_g}.
//' The midpoint is \eqn{\mu=(m_1+m_2)/2}, the reference variance is
//' \eqn{v=2/(\sigma_1^{-2}+\sigma_2^{-2})}, and \eqn{\rho} is group
//' one's fraction of total precision. The standardized effect is
//' \deqn{\delta=(m_2-m_1)/S,\qquad S^2=\frac{n_1\sigma_1^2+n_2\sigma_2^2}{n_1+n_2}.}
//' For Student errors the excess is \eqn{h=\nu-2>0}.
//' The target with respect to the free coordinates `z` is
//' \deqn{\log\left[L(y\mid\theta)\prod_{j=1}^P \pi_j(T_j(z_j))\,|T'_j(z_j)|\right],}
//' where \eqn{L} is the retained data density, \eqn{\pi_j} are the
//' independent priors from `.plan()`, and \eqn{T_j} maps to the
//' physical coordinate selected by `index`.
//'
//' @section Derivation:
//' 1. Start `theta` at `reference` for fixed values. Its entries are
//'    \eqn{(\mu,v,\delta,\rho)} and, only for `K` equal to five, \eqn{h}.
//'    With \eqn{q(z)=1/(1+e^{-z})}, finite limits give
//'    \deqn{T(z)=a+(b-a)q(z),\qquad |T'(z)|=(b-a)q(z)q(-z).}
//'    Thus `rho_complement` is \eqn{1-b+(b-a)q(-z)} for free rho.
//'    For \eqn{a+e^z} or \eqn{b-e^z} the log absolute derivative is
//'    \eqn{z}. The identity contributes zero. Add these terms to
//'    the adjusted log priors from `kernel()`.
//' 2. Split precision \eqn{2/v} in fractions \eqn{\rho,1-\rho}.
//'    Taking reciprocal square roots gives `group_sd` and hence `pooled`
//'    by the definition of \eqn{S}. Solving for the two means gives
//'    \deqn{\sigma_1^2=\frac{v}{2\rho},\quad \sigma_2^2=\frac{v}{2(1-\rho)},\quad m_{1,2}=\mu\mp\delta S/2.}
//'    These `group_mean` and SD values are derived quantities with no
//'    additional prior or Jacobian.
//' 3. Normal errors have unit variance so \eqn{s_g=\sigma_g}. For Student
//'    errors \eqn{\mathrm{Var}(Z)=\nu/h}, hence `s` is
//'    \eqn{\sigma_g\sqrt{h/\nu}}. For \eqn{r=(y-m_g)/s_g} the
//'    Student log density of one observation before truncation is
//'    \deqn{\log\frac{\Gamma((\nu+1)/2)}{\Gamma(\nu/2)\sqrt{\nu\pi}\,s_g}-\frac{\nu+1}{2}\log(1+r^2/\nu).}
//'    `student_t_lpdf` sums this over the group's segment of `y`.
//' 4. For Normal data the centered residuals sum to zero. With `average`
//'    equal to \eqn{\bar y_g} and `ss` equal to \eqn{Q_g=\sum_i(y_{gi}-\bar y_g)^2},
//'    expanding the squares gives the untruncated group log density
//'    \deqn{-n_g[\log(2\pi)/2+\log s_g]-[Q_g+n_g(\bar y_g-m_g)^2]/(2s_g^2).}
//' 5. Divide each density by `interval_log_mass()` on the probability
//'    scale. The log correction in each group is
//'    \deqn{-n_g\log[F((U_g-m_g)/s_g)-F((L_g-m_g)/s_g)].}
//'
//' @section What must not change:
//' Use retained `N` as weights on variances. Add two to fixed and free
//' excess df alike. Keep all density constants for marginal likelihoods.
//' Apply the support Jacobian once. Removed counts contribute no factor.
//'
//' @section Decisions:
//' None recorded
//' @section Checks:
//' `maths/checks/paired.wl`, `tests/testthat/test-target.R` and
//' `tests/testthat/test-maths-s2.R`
//' @param z Unconstrained coordinates of free laws.
//' @return Joint log density accumulated in `target`.
//' @name model
//' @noRd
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
