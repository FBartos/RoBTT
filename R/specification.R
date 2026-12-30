# A component declares a sampling law, its hypothesis membership and
# the reporting transformation separately. No prior object is mutated.
.tt_error <- function(message, class = "RoBTT_input_error", ...) {
  stop(errorCondition(message, class = c(class, "RoBTT_error"), call = NULL, ...))
}

.tt_warn <- function(message, class = "RoBTT_diagnostic", ...) {
  warning(warningCondition(message, class = c(class, "RoBTT_warning"), call = NULL, ...))
}

# A warning about the specification is printed before the models are fitted.
.tt_warn_now <- function(message, class) {
  if (getOption("warn") == 0) {
    old <- options(warn = 1)
    on.exit(options(old))
  }
  .tt_warn(message, class)
}

.flag <- function(value, label) {
  if (!isTRUE(value) && !isFALSE(value)) .tt_error(sprintf("Supply TRUE or FALSE for '%s'.", label))
  value
}

.number <- function(x, label, min = -Inf, max = Inf, integer = FALSE) {
  if (!is.numeric(x) || !is.null(dim(x)) || length(x) != 1L || !is.finite(x) ||
      x < min || x > max || (integer && (x != floor(x) || x > .Machine$integer.max))) {
    .tt_error(sprintf("Supply a finite %s in [%s, %s] for '%s'.",
                      if (integer) "integer" else "value", min, max, label))
  }
  if (integer) as.integer(x) else as.numeric(x)
}

.choice <- function(x, allowed, label) {
  if (!is.character(x) || length(x) != 1L || !is.null(dim(x)) || !x %in% allowed) {
    .tt_error(sprintf("Use %s for '%s'.", paste(shQuote(allowed), collapse = ", "), label))
  }
  x
}

.no_dots <- function(...) {
  if (...length()) .tt_error("Unexpected extra arguments.")
}

.collect_dots <- function(...) {
  dots <- list(...)
  if (!length(dots)) return(list(is_JASP = FALSE))
  if (is.null(names(dots)) || anyNA(names(dots)) || anyDuplicated(names(dots)) ||
      !all(names(dots) %in% "is_JASP")) {
    .tt_error("Unexpected extra arguments.")
  }
  if (is.null(dots$is_JASP)) return(list(is_JASP = FALSE))
  list(is_JASP = .flag(dots$is_JASP, "is_JASP"))
}

.window <- function(truncation, groups = NULL, setup = FALSE) {
  if (is.null(truncation)) {
    if (setup) return(FALSE)
    return(matrix(c(-Inf, Inf), 2L, 2L, byrow = TRUE))
  }
  keys <- names(truncation)
  if (!is.list(truncation) || !length(keys) || anyDuplicated(keys)) {
    .tt_error("Use named truncation limits for the common sample or for both groups.")
  }
  # Setup can validate a distance without resolving sample-specific
  # endpoints. Actual fitting still requires a positive sample SD.
  if (setequal(keys, "sigma") || setequal(keys, c("sigma1","sigma2"))) {
    for (key in keys) {
      if (.number(truncation[[key]], key, min=0) == 0) .tt_error("Use a positive truncation distance.")
    }
    if (setup) return(TRUE)
    if (is.null(groups)) .tt_error("Truncation by standard deviations requires individual observations.")
  }
  distance <- function(x, k) {
    bounds <- mean(x) + c(-1, 1) * k * stats::sd(x)
    if (any(!is.finite(bounds))) .tt_error("A finite sample SD is required for truncation by distance.")
    bounds
  }
  limits <- if (setequal(keys, "x")) {
    rep(list(truncation$x), 2L)
  } else if (setequal(keys, c("x1", "x2"))) {
    truncation[c("x1", "x2")]
  } else if (setequal(keys, "sigma")) {
    rep(list(distance(unlist(groups), truncation$sigma)), 2L)
  } else if (setequal(keys, c("sigma1", "sigma2"))) {
    list(distance(groups[[1L]], truncation$sigma1), distance(groups[[2L]], truncation$sigma2))
  } else {
    .tt_error("Specify 'x', 'x1' with 'x2', 'sigma', or 'sigma1' with 'sigma2' in 'truncation'.")
  }
  valid <- function(x) is.numeric(x) && is.null(dim(x)) && length(x) == 2L && !anyNA(x) && x[1L] < x[2L]
  if (!all(vapply(limits, valid, logical(1)))) {
    .tt_error("Each truncation window needs two distinct limits in increasing order.")
  }
  bounds <- unname(do.call(rbind, limits))
  if (setup) return(any(is.finite(bounds)))
  bounds
}

.observations <- function(x1, x2, mean1, mean2, sd1, sd2, N1, N2, truncation) {
  stats <- list(mean1, mean2, sd1, sd2, N1, N2)
  absent <- vapply(stats, is.null, logical(1))
  groups <- NULL
  removed <- integer(2L)
  if (is.null(x1) && is.null(x2) && !any(absent)) {
    bounds <- .window(truncation)
    N <- c(.number(N1, "N1", 1, integer=TRUE), .number(N2, "N2", 1, integer=TRUE))
    average <- c(.number(mean1, "mean1"), .number(mean2, "mean2"))
    # sd() of a single observation is missing.
    if (N[1L] == 1 && length(sd1) == 1L && is.na(sd1)) sd1 <- 0
    if (N[2L] == 1 && length(sd2) == 1L && is.na(sd2)) sd2 <- 0
    sds <- c(.number(sd1, "sd1", 0), .number(sd2, "sd2", 0))
    if (any(N == 1 & sds > 0)) .tt_error("The standard deviation of a single observation is zero.")
    ss <- (N - 1) * sds^2
    if (any(average < bounds[,1L] | average > bounds[,2L])) {
      .tt_error("The group means must be within the specified truncation windows.")
    }
    tol <- 1 + 1e-12
    incompat <- "The supplied standard deviations are incompatible with the truncation windows (check for rounded means or SDs)."
    for (g in seq_len(2L)) {
      lo <- bounds[g, 1L]
      hi <- bounds[g, 2L]
      if (is.finite(lo) && is.finite(hi)) {
        width <- hi - lo
        p <- min(average[g] - lo, hi - average[g]) / width
        k <- floor(N[g] * p)
        r <- N[g] * p - k
        ss_max <- width^2 * (k * (N[g] * (1 - 2 * p) + k) + (N[g] - 1) * r^2) / N[g]
        if (ss[g] > ss_max * tol) .tt_error(incompat)
      } else if (is.finite(lo)) {
        if (ss[g] > N[g] * (N[g] - 1) * (average[g] - lo)^2 * tol) .tt_error(incompat)
      } else if (is.finite(hi)) {
        if (ss[g] > N[g] * (N[g] - 1) * (hi - average[g])^2 * tol) .tt_error(incompat)
      }
    }
  } else if (all(absent) && !is.null(x1) && !is.null(x2)) {
    groups <- list(x1, x2)
    if (!all(vapply(groups, function(x) {
      is.numeric(x) && is.null(dim(x)) && length(x) > 0L && all(is.finite(x))
    }, logical(1)))) .tt_error("Use a nonempty vector of finite observations for each group.")
    bounds <- .window(truncation, groups)
    for (g in seq_len(2L)) {
      keep <- groups[[g]] >= bounds[g,1L] & groups[[g]] <= bounds[g,2L]
      if (!any(keep)) .tt_error(sprintf("Truncation excluded all observations in group %d.", g))
      removed[g] <- sum(!keep)
      groups[[g]] <- groups[[g]][keep]
    }
    if (any(removed)) .tt_warn(sprintf("Truncation removed %d and %d observations from groups 1 and 2.",
                                       removed[1L], removed[2L]), "RoBTT_trimmed", counts=removed)
    N <- lengths(groups)
    average <- vapply(groups, function(x) if (all(x == x[1L])) x[1L] else mean(x), 0)
    ss <- vapply(groups, function(x) if (all(x == x[1L])) 0 else sum((x - mean(x))^2), 0)
  } else {
    .tt_error("Supply either 'x1' and 'x2' or both groups' means, standard deviations and sizes.")
  }
  if (any(!is.finite(ss)) || sum(as.double(N)) > .Machine$integer.max) {
    .tt_error("The sample sizes or sums of squares exceed the supported range.")
  }
  if (all(ss <= 0)) .tt_error("At least one group needs observations that differ.")
  if (any(ss <= 0 & (average == bounds[,1L] | average == bounds[,2L]))) {
    .tt_error("All observations of a group lie on a truncation bound, so that the posterior can be improper.")
  }
  list(groups=groups, N=N, average=average, ss=ss, window=bounds, removed=removed)
}

#' Specify a point null or the Normal likelihood
#'
#' Use `prior_none()` in either hypothesis role to fix `delta` at zero,
#' fix `rho` at one half or select the Normal likelihood for `nu`.
#' Normal models report infinite degrees of freedom. To omit the
#' hypothesis entirely, supply `NULL` instead.
#'
#' @inheritParams prior
#' @return A list of class `RoBTT_absent` with one field, `weight`. [RoBTT()] and
#'   [check_setup()] interpret the marker according to the parameter.
#' @examples
#' check_setup(prior_nu_null = prior_none(prior_weights = 2))
#' @seealso [prior()], [RoBTT()].
prior_none <- function(prior_weights = 1) {
  weight <- .number(prior_weights, "prior_weights", 0)
  if (weight == 0) .tt_error("Use NULL to omit a hypothesis or specify a positive weight.")
  structure(list(weight=weight), class="RoBTT_absent")
}

# These laws use the same constant in every component. Evidence with a
# common improper prior is meaningful only in ratios within this fit.
.reference_prior <- function(parameter) {
  variance <- parameter == "sigma2"
  structure(list(distribution=if (variance) "inverse_variance" else "flat",
                 parameters=list(), lower=if (variance) 0 else -Inf, upper=Inf),
            class="RoBTT_reference")
}

.laws <- c("normal", "lognormal", "cauchy", "t", "gamma", "invgamma",
           "uniform", "beta", "exponential", "flat", "inverse_variance")
.components <- c(delta="Effect", rho="Heterogeneity", nu="Outliers")
.groups <- c("mu[1]", "mu[2]", "sigma[1]", "sigma[2]")
.quantities <- c(names(.components), "mu", "sigma2", "pooled_sigma", .groups)

#' Create a prior distribution
#'
#' [BayesTools::prior()] is re-exported for specifying priors in [RoBTT()].
#' Use `plot()` to inspect a scalar prior before fitting.
#'
#' @name prior
#' @aliases NULL prior
#' @usage prior(distribution, parameters, truncation = list(lower = -Inf, upper = Inf),
#'   prior_weights = 1)
#' @param distribution Name of a distribution supported by [RoBTT()].
#'   Names are case insensitive. Spaces, dots, underscores and hyphens
#'   are ignored.
#' @param parameters List of finite numbers, all named or all in the order
#'   shown. Standard deviations, scales, shapes, rates, degrees of freedom
#'   and both beta parameters must be positive.
#'
#'   * `"point"` (or `"spike"`) takes `location`.
#'   * `"normal"` (or `"norm"`) takes `mean` and `sd`.
#'   * `"lognormal"` (or `"lnorm"`) takes `meanlog` and `sdlog` on the
#'     natural log scale.
#'   * `"cauchy"` takes `location` and `scale`.
#'   * `"t"` (also `"student"` or `"studentt"`) takes `location`, `scale`
#'     and `df`. The Cauchy distribution is the special case with `df = 1`.
#'   * `"gamma"` takes `shape` and `rate`.
#'   * `"invgamma"` (or `"inversegamma"`) takes `shape` and `scale`.
#'   * `"beta"` takes `alpha` and `beta`.
#'   * `"exponential"` (or `"exp"`) takes `rate`.
#'   * `"uniform"` (or `"unif"`) takes increasing bounds `lower` and `upper`
#'     (or `a` and `b`) with finite width.
#'
#'   For gamma and exponential priors a named `scale` can replace `rate`.
#'   The constructor stores its reciprocal as `rate`.
#' @param truncation List of `lower` and `upper` bounds on the prior,
#'   intersected with its support. Omitted bounds default to `-Inf` and
#'   `Inf`, respectively. A point must remain inside the bounds. A continuous
#'   prior must retain at least `1e-8` of its original probability or the
#'   constructor can raise `BayesTools_prior_truncation_mass`. Use the
#'   `truncation` argument of [RoBTT()] for limits on observations.
#' @param prior_weights Positive finite relative weight for this hypothesis.
#'   [RoBTT()] multiplies the weights for `delta`, `rho` and `nu` in each
#'   model and normalizes across models. Weights on the common priors
#'   for `mu` and `sigma2` do not enter this calculation.
#'
#' @details Use continuous priors for `mu` and `sigma2`. The precision
#' fraction `rho` must lie strictly between zero and one. Reference
#' variance `sigma2` and Student degrees of freedom minus two must be
#' positive. [RoBTT()] and [check_setup()] reject priors with no mass in
#' the required range. For partial overlap they issue `RoBTT_truncated_prior`
#' and apply the tighter bounds. The same minimum probability applies.
#' Use [prior_none()] for the Normal likelihood. A finite point at three
#' for `nu` specifies a Student likelihood with five degrees of freedom.
#' @return For these distributions, a list of class `bt_law` with fields
#'   `distribution`, `parameters`, `weight`, `lower`, `upper` and `contrast`
#'   (here `NULL`).
#' @seealso [prior_none()], [check_setup()], [BayesTools::prior()],
#'   [BayesTools::plot.bt_law()], [stats::Normal], [stats::Lognormal],
#'   [stats::Cauchy], [stats::Beta], [stats::Exponential], [stats::dgamma()].
#' @examples
#' # A Normal prior with mean one and SD one
#' p1 <- prior(distribution = "normal", parameters = list(mean = 1, sd = 1))
#' # Restrict the same prior to nonnegative values
#' p2 <- prior(distribution = "normal", parameters = list(mean = 1, sd = 1),
#'             truncation = list(lower = 0, upper = Inf))
#' plot(p1)
.check_law <- function(x, id) {
  if (inherits(x, "RoBTT_absent")) {
    if (id=="nu") return(x)
    if (id %in% c("delta","rho")) {
      return(prior("point", list(if (id=="rho") .5 else 0), prior_weights=x$weight))
    }
  }
  if (!identical(class(x), "bt_law") || !x$distribution %in% c(.laws[1:9], "point")) {
    .tt_error(sprintf("Supply a supported scalar BayesTools prior for '%s'.", id))
  }
  fixed <- x$distribution == "point"
  if (fixed && id %in% c("mu","sigma2")) .tt_error("The two common priors must be continuous.")
  if (!id %in% c("rho","nu","sigma2")) return(x)
  range <- c(0, if (id=="rho") 1 else Inf)
  if (x$upper <= range[1L] || x$lower >= range[2L]) {
    .tt_error(sprintf("The prior for '%s' has no mass %s.", id, if (id=="rho") "between zero and one" else "above zero"))
  }
  if (x$lower >= range[1L] && x$upper <= range[2L]) return(x)
  limits <- c(max(x$lower, range[1L]), min(x$upper, range[2L]))
  .tt_warn_now(sprintf("The prior for '%s' was truncated to (%s, %s).", id, format(limits[1L]), format(limits[2L])),
               "RoBTT_truncated_prior")
  prior(x$distribution, x$parameters, list(limits[1L], limits[2L]), prior_weights=x$weight)
}

.hypotheses <- function(null, alt, id) {
  pair <- Filter(Negate(is.null), list(null=null, alternative=alt))
  if (!length(pair)) .tt_error(sprintf("Specify at least one hypothesis for '%s'.", id))
  lapply(pair, .check_law, id=id)
}

.plan <- function(prior_delta, prior_rho, prior_nu, prior_delta_null, prior_rho_null,
                  prior_nu_null, prior_mu, prior_sigma2, truncated) {
  if (is.null(prior_mu)) prior_mu <- if (truncated) prior("cauchy", list(0,1)) else .reference_prior("mu")
  else prior_mu <- .check_law(prior_mu, "mu")
  if (is.null(prior_sigma2)) prior_sigma2 <- if (truncated) prior("exponential", list(1)) else .reference_prior("sigma2")
  else prior_sigma2 <- .check_law(prior_sigma2, "sigma2")
  axes <- list(delta=.hypotheses(prior_delta_null,prior_delta,"delta"),
               rho=.hypotheses(prior_rho_null,prior_rho,"rho"),
               nu=.hypotheses(prior_nu_null,prior_nu,"nu"))
  grid <- expand.grid(lapply(rev(axes), names), KEEP.OUT.ATTRS=FALSE, stringsAsFactors=FALSE)
  candidates <- lapply(seq_len(nrow(grid)), function(i) {
    selected <- lapply(names(axes), function(id) axes[[id]][[grid[[id]][i]]])
    names(selected) <- names(axes)
    active <- vapply(names(axes), function(id) grid[[id]][i]=="alternative", TRUE)
    student <- !inherits(selected$nu, "RoBTT_absent")
    log_prior <- sum(log(vapply(selected, function(x) x$weight, 0)))
    if (!student) selected$nu <- NULL
    list(family=if (student) "student" else "normal", active=active,
         laws=c(list(mu=prior_mu,sigma2=prior_sigma2), selected), log_prior=log_prior)
  })
  names(candidates) <- paste0("M", seq_along(candidates))
  candidates
}

.weights <- function(plan) {
  lp <- vapply(plan, function(m) m$log_prior, 0)
  w <- exp(lp - max(lp))
  if (any(!is.finite(w) | w == 0)) .tt_error("The prior model odds exceed the supported numerical range.")
  w/sum(w)
}

#' Convert the precision fraction to a log standard deviation ratio
#'
#' Transform group one's precision fraction `rho` to the natural logarithm
#' of the population SD in group two divided by that in group one.
#' Equal SDs give zero. A positive value means that group two has the
#' larger SD. These SDs describe the populations before truncation.
#'
#' @usage rho2logsdr
#' @format A list of three functions, each taking one numeric argument `x`.
#' @return `fun` maps a fraction in (0, 1) to the log SD ratio
#'   \eqn{\log(x/(1-x))/2}. `inv`
#'   maps a log SD ratio back to a fraction. `jac` returns the derivative
#'   of `fun` evaluated at a fraction.
#' @examples
#' rho2logsdr$fun(0.5)
#' rho2logsdr$inv(0)
#' @seealso [plot.RoBTT()].
rho2logsdr <- list(
  fun=function(x) (log(x) - log1p(-x))/2,
  inv=function(x) stats::plogis(2*x),
  jac=function(x) 1/(2*x*(1-x))
)
