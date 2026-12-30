# Generate new observations from the same paired source row. When a
# sampling window is present, prediction is conditional on retention.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Draw a retained observation from one group
#'
#' `predict.RoBTT()` applies inverse probability sampling to each row.
#'
#' @section Model and estimand of a retained response:
#' For one posterior draw, \eqn{Y=\mu+sZ} has population SD \eqn{\sigma}.
#' The CDF \eqn{F} of \eqn{Z} is standard Student with \eqn{\nu>2}
#' or standard Normal for \eqn{\nu=\infty}. Given retention in
#' \eqn{[L,U]}, the CDF within the window is
#' \deqn{P(Y\le y\mid L\le Y\le U,\theta)=\frac{F((y-\mu)/s)-F((L-\mu)/s)}{F((U-\mu)/s)-F((L-\mu)/s)}.}
#'
#' @section Derivation:
#' 1. Divide `sigma` by the SD of \eqn{Z} to get `scale`,
#'    \eqn{s=\sigma\sqrt{(\nu-2)/\nu}} for Student and
#'    \eqn{s=\sigma} for Normal. Standardize the limits to `lower`
#'    and `upper`. When `lower` is nonnegative, symmetry permits
#'    sampling \eqn{-Z} between the negated, exchanged endpoints.
#' 2. On this working interval `lo, hi` set \eqn{a=F(\mathrm{lo})}
#'    and \eqn{b=F(\mathrm{hi})}. Equating the conditional CDF to
#'    `u` uniform on \eqn{(0,1)} requires probability \eqn{a+u(b-a)}.
#'    With `lp` and `hp` the log endpoints, `p` is
#'    \deqn{\log b+\log[u+(1-u)\exp(\log a-\log b)].}
#' 3. `qt` inverts the log probability. Undo `mirror` and return
#'    \eqn{\mu\pm sF^{-1}(\exp p)} using minus for reflected draws.
#'
#' @section What must not change:
#' Use the same window and sampling scale as the fitted likelihood.
#' The supplied df already include the shift of two.
#'
#' @section Decisions:
#' None recorded
#' @section Checks:
#' `tests/testthat/test-maths-s2.R` and `tests/testthat/test-target.R`
#' @param mu,sigma,nu Group locations, SDs and reported degrees of freedom.
#' @param limits Retention endpoints.
#' @return One new response per row.
#' @noRd
.predict_group <- function(mu, sigma, nu, limits) {
  student <- is.finite(nu)
  scale <- sigma
  scale[student] <- sigma[student] * sqrt((nu[student]-2)/nu[student])
  lower <- (limits[1L]-mu)/scale
  upper <- (limits[2L]-mu)/scale
  mirror <- lower >= 0
  lo <- ifelse(mirror, -upper, lower)
  hi <- ifelse(mirror, -lower, upper)
  # pt and qt use the normal limit for infinite degrees of freedom.
  lp <- stats::pt(lo,df=nu,log.p=TRUE)
  hp <- stats::pt(hi,df=nu,log.p=TRUE)
  if (anyNA(lp) || anyNA(hp) || any(hp <= lp)) {
    .tt_error("The predictive window cannot be resolved on this scale.", "RoBTT_numerical_error")
  }
  u <- stats::runif(length(mu))
  p <- hp + log(u + (1-u)*exp(lp-hp))
  value <- mu + scale * ifelse(mirror,-1,1) * stats::qt(p,df=nu,log.p=TRUE)
  if (any(!is.finite(value) | value < limits[1L] | value > limits[2L])) {
    .tt_error("A predictive value cannot be represented inside the truncation window.", "RoBTT_numerical_error")
  }
  value
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Joint posterior prediction for both groups
#'
#' Generate the next retained observation in each group or return the
#' corresponding joint inputs from `tt_samples()`.
#'
#' @section Model and estimand of a predictive pair:
#' Let \eqn{E} select a declared alternative, a family or all models.
#' Write \eqn{f_{gm}^W} for the window-normalized density of group
#' \eqn{g} in model \eqn{m}. Conditional independence gives
#' \deqn{p(y'_1,y'_2\mid y,E)=\sum_{m\in E}P(m\mid y,E)\int f_{1m}^W(y'_1\mid\theta)f_{2m}^W(y'_2\mid\theta)\,dP(\theta\mid y,m).}
#'
#' @section Derivation:
#' 1. Resample `n` entire rows from the event with `tt_samples()`,
#'    requesting both means, both SDs and the common df.
#' 2. For `response` call `.predict_group()` separately for each group
#'    on those same rows. Attach `BayesTools::bt_sample_info()` of
#'    the sample to identify the shared source.
#'
#' @section What must not change:
#' A pair shares model, chain and iteration. Only the two observation
#' errors are drawn independently given the row.
#'
#' @section Decisions:
#' None recorded
#' @section Checks:
#' `tests/testthat/test-ensemble.R` and `tests/testthat/test-target.R`
#' @param object Current fit.
#' @param ... Unused.
#' @param n,seed Number of pairs and optional random seed.
#' @param event Optional conditioning event.
#' @param type Response pairs or parameter rows.
#' @return Two response columns with provenance or the input projection.
#' @name predict.RoBTT
#' @noRd
NULL

#' @rdname tt_samples
#' @method predict RoBTT
#' @order 3
#' @param type `"response"` generates one new observation per group and row
#'   from the fitted Normal or Student distribution, conditional on retention
#'   within each group's truncation window. The two observations are
#'   independent given the shared posterior row. `"parameters"` returns the
#'   joint draws of both population means and SDs before truncation and
#'   the degrees of freedom used for prediction.
#' @return For `type = "response"`, `predict()` returns an `n`-row numeric
#'   matrix in observation units with columns `x1` and `x2`. Its `source`
#'   attribute is the row information from [BayesTools::bt_sample_info()].
#'   For `type = "parameters"` it returns a resampled `bt_samples` object
#'   with columns `mu[1]`, `mu[2]`, `sigma[1]`, `sigma[2]` and `nu`, in that
#'   order. Use the same `n`, `event` and non-`NULL` seed to recover the
#'   rows behind a response prediction. An unresolved window or a simulated
#'   value outside the window raises `RoBTT_numerical_error`.
predict.RoBTT <- function(object, ..., n=1000L, seed=NULL, event=NULL, type="response") {
  .require_fit(object)
  .no_dots(...)
  .choice(type, c("response","parameters"), "type")
  .number(n,"n",1,integer=TRUE)
  if (!is.null(seed)) {
    .number(seed,"seed",0,integer=TRUE)
    saved <- get0(".Random.seed",envir=globalenv(),inherits=FALSE)
    on.exit({
      if (is.null(saved)) rm(".Random.seed",envir=globalenv())
      else assign(".Random.seed",saved,envir=globalenv())
    })
    set.seed(seed)
  }
  sample <- tt_samples(object,c(.groups,"nu"),event=event,n=n)
  if (type=="parameters") return(sample)
  draws <- as.matrix(sample)
  result <- matrix(NA_real_, nrow(draws), 2L, dimnames=list(NULL,c("x1","x2")))
  for (g in seq_len(2L)) {
    result[,g] <- .predict_group(draws[,g],draws[,g+2L],draws[,"nu"],object$observations$window[g,])
  }
  attr(result,"source") <- BayesTools::bt_sample_info(sample)
  result
}
