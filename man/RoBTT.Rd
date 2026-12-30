\name{RoBTT}
\alias{RoBTT}
\alias{RoBTT-package}
\alias{check_setup}
\alias{prior}
\alias{prior_none}
\alias{set_control}
\alias{set_convergence_checks}
\alias{RoBTT.options}
\alias{RoBTT.get_option}
\alias{is.RoBTT}
\alias{rho2logsdr}
\title{Fit a robust Bayesian independent two-group comparison}
\description{
Construct the crossed hypotheses about standardized mean difference,
precision fraction, and tail distribution. Each combination is fitted
by Stan. BayesTools computes normal or Warp-III bridge estimates on the
independent Stan coordinates.
}
\usage{
RoBTT(x1 = NULL, x2 = NULL, mean1 = NULL, mean2 = NULL,
  sd1 = NULL, sd2 = NULL, N1 = NULL, N2 = NULL, truncation = NULL,
  prior_delta = prior("cauchy", list(0, 1/sqrt(2))),
  prior_rho = prior("beta", list(1, 1)),
  prior_nu = prior("exponential", list(1)),
  prior_delta_null = prior("point", list(0)),
  prior_rho_null = prior("point", list(0.5)), prior_nu_null = prior_none(),
  prior_mu = NULL, prior_sigma2 = NULL, chains = 4, iter = 10000,
  warmup = 5000, thin = 1, parallel = FALSE, control = set_control(),
  convergence_checks = set_convergence_checks(), save = "all", seed = NULL,
  silent = TRUE, ...)

check_setup(prior_delta = prior("cauchy", list(0, 1/sqrt(2))),
  prior_rho = prior("beta", list(1, 1)),
  prior_nu = prior("exponential", list(1)),
  prior_delta_null = prior("point", list(0)),
  prior_rho_null = prior("point", list(0.5)), prior_nu_null = prior_none(),
  prior_mu = NULL, prior_sigma2 = NULL, truncation = NULL,
  models = FALSE, silent = FALSE)

prior(distribution, parameters, truncation = list(lower = -Inf, upper = Inf),
  prior_weights = 1)

prior_none(prior_weights = 1)

set_control(adapt_delta = 0.80, max_treedepth = 15, bridge_max_iter = 1000,
  method = "normal", repetitions = 1L)

set_convergence_checks(max_Rhat = 1.05, min_ESS = 500)

RoBTT.options(...)
RoBTT.get_option(name)
is.RoBTT(x)
rho2logsdr
}
\arguments{
\item{x1,x2}{Finite vectors of individual observations. A group can have one observation when
the observations of the other group differ. Supply both groups or all six summary statistics.}
\item{mean1,mean2,sd1,sd2,N1,N2}{Retained means, sample SDs, and group sizes.
The SD of a single observation is zero or missing. For summary data omit Student alternatives by specifying \code{prior_nu=NULL}.}
\item{truncation}{For a fit, a named list giving common bounds \code{x}, or separate
\code{x1} and \code{x2} bounds. With individual observations, positive
multiples of the common SD (\code{sigma}) or each group's SD
(\code{sigma1} and \code{sigma2}) define windows around the corresponding
sample means. Observations outside are removed. A supplied summary must
already describe retained observations. For both fitting and \code{check_setup},
an all-infinite window uses the ordinary model. A finite endpoint or a
positive SD distance selects truncated-model defaults. In that case the
Student alternative is omitted unless \code{prior_nu} is supplied explicitly. In \code{prior}, this
argument supplies lower and upper limits for a scalar law.}
\item{prior_delta,prior_rho,prior_nu}{Laws under each alternative.
Use \code{NULL} to omit a hypothesis. Delta is the mean in group two minus
that in group one, divided by the pooled population SD. Rho is group one's
share of the total precision and must lie in (0,1). A positive law for nu
specifies degrees of freedom minus two. \code{prior_none()} selects the
Normal likelihood with infinite degrees of freedom.}
\item{prior_delta_null,prior_rho_null,prior_nu_null}{Corresponding null
hypotheses. Null and alternative are roles and can each be continuous.
For delta and rho, \code{prior_none()} selects a point at zero or one half.}
\item{prior_mu,prior_sigma2}{Continuous laws for midpoint and reference
variance. The latter must be positive. Without truncation, defaults are
flat location and inverse variance, with the same arbitrary constants in
all models. Compare log evidence only within the same analysis. Truncation
uses proper unit Cauchy and rate-one exponential defaults.}
\item{distribution,parameters,prior_weights}{See \code{\link[BayesTools]{prior}}.
Available laws are Normal, lognormal, Cauchy, Student t, gamma, inverse gamma,
uniform, beta, exponential and point. The product of prior
weights determines the relative weight of a component. Priors for rho, nu and the
reference variance that extend beyond the valid range are truncated to it
with a warning.}
\item{chains,iter,warmup,thin}{Stan chains, total iterations per chain,
warm-up iterations and thinning interval. Retain at least twelve draws per chain.
Use longer chains for inference.}
\item{parallel}{If true, fit separate components in separate R processes,
with one Stan core in each, up to \code{RoBTT.options(max_cores=2L)} by default.}
\item{control,convergence_checks}{Settings from the corresponding constructors.
Use \code{NULL} for convergence checks to omit the additional ESS and
R-hat thresholds. Stan warnings remain available.}
\item{save}{\code{"all"} stores component posteriors, diagnostics and bridge
records. \code{"min"} omits the unconstrained Stan coordinates and
detailed bridge records while retaining the joint posterior. Neither stores an executable pointer.}
\item{seed}{Optional nonnegative integer for the component and bridge streams.}
\item{silent}{Suppress progress, or suppress setup printing.}
\item{models}{Include the individual model table.}
\item{adapt_delta,max_treedepth}{Stan target acceptance and maximum tree depth.}
\item{bridge_max_iter,method,repetitions}{Bridge iteration limit, proposal
(\code{"normal"} or \code{"warp3"}) and number of proposal replicates.}
\item{max_Rhat,min_ESS}{Maximum rank-based R-hat and minimum bulk effective sample size.}
\item{name}{Option name, currently \code{"max_cores"}.}
\item{x}{Object to inspect.}
\item{...}{Named option settings in \code{RoBTT.options}, or optional
\code{is_JASP} flag in \code{RoBTT}.}
}
\details{
Let \eqn{v} be the reference variance. Group variances are
\eqn{v/(2\rho)} and \eqn{v/[2(1-\rho)]}. Their sample-size weighted
average gives the squared pooled SD. For the Student model each scale
equals its group SD times \eqn{\sqrt{(\nu-2)/\nu}}. A fixed law on
excess degrees of freedom receives the same shift of two as a continuous
one. Truncated Student probabilities use these same scales. At
least one group needs observations that differ. When all \eqn{n} observations
of the other group are equal, its likelihood is unbounded as its SD approaches
zero. The posterior of models with unequal variances is then proper only for
\eqn{n \le 2}{n <= 2} under the default priors without truncation, and in general
when the prior densities of rho and of the reference variance fall fast enough
where this SD is zero, for example when \code{prior_sigma2} has a positive lower
limit. Otherwise the call fails. \code{prior_rho = NULL} fits equal variances only.
A group whose observations all lie on a truncation limit is refused under any prior,
and one whose observations equal an end of \code{prior_mu} with an unbounded density is
refused except in Normal models with a fixed \code{rho}. For Student models, at most
two-thirds of the retained observations in a group of two or more may share the
same value, and fewer if it is also the value of a single observation in the other
group. Beyond that, the posterior can be improper when the degrees of
freedom are close to two. \code{prior_nu = NULL} fits Normal models only.
}
\value{
\code{RoBTT} returns a locked fit with model declarations and joint
posterior sources. \code{check_setup} returns a summary invisibly.
The prior constructors return a scalar law or a structural absence marker.
The settings constructors and option setter return lists, the getter a single
value and the predicate a logical. \code{rho2logsdr} supplies \code{fun},
\code{inv} and \code{jac} for the log group-two to group-one SD ratio.
}
\examples{
check_setup(models = TRUE)
check_setup(prior_nu = NULL, prior_rho = NULL)
}
\seealso{\code{\link{tt_samples}}, \code{\link{prepare_tt_plot}}}
