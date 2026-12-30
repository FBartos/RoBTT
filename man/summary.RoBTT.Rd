\name{tt_samples}
\alias{tt_samples}
\alias{coef.RoBTT}
\alias{print.RoBTT}
\alias{summary.RoBTT}
\alias{print.summary.RoBTT}
\alias{as.data.frame.summary.RoBTT}
\alias{predict.RoBTT}
\alias{update.RoBTT}
\alias{interpret}
\alias{interpret.RoBTT}
\alias{check_RoBTT}
\title{Joint draws, posterior prediction and model-averaged inference}
\description{
Inspect or update a fit. Component and group quantities retain their
joint model, chain and iteration indices throughout inference.
}
\usage{
tt_samples(object, quantities = NULL, event = NULL, n = NULL, seed = NULL)

\method{coef}{RoBTT}(object, ...)
\method{print}{RoBTT}(x, ...)
\method{summary}{RoBTT}(object, type = "ensemble", conditional = FALSE,
  group_estimates = FALSE, probs = c(.025, .975), logBF = FALSE, BF01 = FALSE,
  short_name = FALSE, remove_spike_0 = FALSE, ...)
\method{print}{summary.RoBTT}(x, digits = NULL, ...)
\method{as.data.frame}{summary.RoBTT}(x, row.names = NULL, optional = FALSE, ...)
\method{predict}{RoBTT}(object, ..., n = 1000L, seed = NULL, event = NULL,
  type = "response")
\method{update}{RoBTT}(object, refit_failed = TRUE, prior_weights = NULL,
  chains = NULL, iter = NULL, warmup = NULL, thin = NULL, parallel = NULL,
  control = NULL, convergence_checks = NULL, save = NULL, seed = NULL,
  silent = NULL, ...)
check_RoBTT(fit)
\method{interpret}{RoBTT}(object, ...)
}
\arguments{
\item{object,fit}{A current \code{\link{RoBTT}} fit.}
\item{x}{A fit or a summary.}
\item{quantities}{Names drawn from \code{delta}, \code{rho}, \code{nu},
\code{mu}, \code{sigma2}, \code{pooled_sigma}, \code{mu[1]}, \code{mu[2]},
\code{sigma[1]} and \code{sigma[2]}. All are returned by default.}
\item{event}{A declared alternative (\code{"delta"}, \code{"rho"} or
\code{"nu"}) or a sampling family (\code{"normal"} or \code{"student"}).
The default uses the full ensemble.}
\item{n}{Requested resample size. A NULL draw count returns all weighted rows.}
\item{seed}{A nonnegative integer controlling sampling.}
\item{type}{For summary, one of \code{"ensemble"}, \code{"models"},
\code{"individual"} and \code{"diagnostics"}. For prediction,
\code{"response"} generates a new observation per group from the retained
sampling distribution. \code{"parameters"} returns its joint posterior inputs.}
\item{conditional,group_estimates}{Include separate alternative-specific
estimates or mean and SD estimates for both groups.}
\item{probs}{Distinct posterior quantile probabilities, or NULL.}
\item{logBF,BF01}{Report log Bayes factors, or reverse the comparison.}
\item{short_name,remove_spike_0}{Use compact prior labels or omit labels for zero spikes.}
\item{digits,row.names,optional}{Standard printing and data frame arguments.}
\item{refit_failed}{Repeat components with warnings if no new model weights
or sampling controls are supplied. A new seed or sampling control requests a
fresh fit of every component, including an explicit \code{seed = NULL}
to start from the session RNG. A seeded retry advances the Stan and
bridge streams of each retried component deterministically.}
\item{prior_weights}{One nonnegative weight per component in model-table order.
A pure weight update preserves the draws and marginal likelihoods.}
\item{chains,iter,warmup,thin,parallel,control,convergence_checks,save,silent}{See
\code{\link{RoBTT}}. Omitted settings are inherited. Explicit
\code{convergence_checks = NULL} disables additional convergence thresholds.
An upgrade from compact to full storage needs a fresh fit of every component.
Supply a seed or sampling control for that refit.}
\item{...}{Further print arguments, or optional \code{is_JASP} flag in
\code{update}. Other methods take no additional settings.}
}
\details{
The estimator uses complete weighted populations. If model weights are
smaller than the numerical resolution of a resample, the resampler warns
and uses the representable masses. The full log weights remain available.
Use
\code{\link[BayesTools]{bt_sample_info}} for row provenance and log weights.
Averaging over positive Normal model mass gives an infinite mean of nu.
Conditional estimation first selects the alternative, including when its
prior has a point mass. Model-specific Bayes factors compare a model against
the other models, preserving their relative prior weights. When one side
has zero prior mass the Bayes factor is undefined.
}
\value{
\code{tt_samples} returns a \code{bt_samples} projection. Prediction returns
a two-column numeric matrix with source rows or a resampled projection.
Summaries contain full-precision tables and support long data frame coercion.
\code{coef} returns averaged delta and rho. Prints return their input invisibly.
\code{check_RoBTT} emits and invisibly returns recorded warning messages (or
\code{NULL} when none exist); use \code{summary(fit, type = "diagnostics")} for
the full parameter diagnostic table. \code{interpret} returns a single scalar
narrative string covering the components present in the ensemble, and
\code{update} returns a new fit. Old fits fail with
\code{RoBTT_refit_required}. Inputs fail with \code{RoBTT_input_error}.
Sampling warnings carry \code{RoBTT_diagnostic} and include model-specific
details in their \code{issues} field.
}
