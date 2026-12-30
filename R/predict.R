# Generate new observations from the same paired source row. When a
# sampling window is present, prediction is conditional on retention.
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
