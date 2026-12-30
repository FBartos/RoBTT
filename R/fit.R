# Fit control and execution. Sampler and bridge seeds are separate even
# for one model, and are attached to model IDs before parallel dispatch.
.options <- new.env(parent=emptyenv())
.options$max_cores <- 2L

RoBTT.get_option <- function(name) {
  .choice(name, "max_cores", "name")
  .options[[name]]
}

RoBTT.options <- function(...) {
  input <- list(...)
  current <- list(max_cores=.options$max_cores)
  if (!length(input)) return(current)
  if (!identical(names(input), "max_cores")) .tt_error("Specify only 'max_cores' as a named argument.")
  .options$max_cores <- .number(input$max_cores, "max_cores", 1, integer=TRUE)
  invisible(current)
}

set_control <- function(adapt_delta=.80, max_treedepth=15, bridge_max_iter=1000,
                        method="normal", repetitions=1L) {
  delta <- .number(adapt_delta,"adapt_delta",0,1)
  if (delta==0 || delta==1) .tt_error("Use an 'adapt_delta' strictly between zero and one.")
  list(adapt_delta=delta,
       max_treedepth=.number(max_treedepth,"max_treedepth",1,integer=TRUE),
       bridge_max_iter=.number(bridge_max_iter,"bridge_max_iter",1,integer=TRUE),
       method=.choice(method,c("normal","warp3"),"method"),
       repetitions=.number(repetitions,"repetitions",1,integer=TRUE))
}

set_convergence_checks <- function(max_Rhat=1.05, min_ESS=500) {
  list(max_Rhat=.number(max_Rhat,"max_Rhat",1), min_ESS=.number(min_ESS,"min_ESS",0))
}

.validate_control <- function(x, constructor, name) {
  if (!is.list(x) || (length(x) && (is.null(names(x)) || anyDuplicated(names(x)) ||
      !all(names(x) %in% names(formals(constructor)))))) {
    .tt_error(sprintf("Specify '%s' with '%s()'.", name, paste0("set_",name)))
  }
  do.call(constructor,x)
}

.settings <- function(chains,iter,warmup,thin,parallel,control,convergence_checks,save,seed,silent) {
  iter <- .number(iter,"iter",1,integer=TRUE)
  warmup <- .number(warmup,"warmup",1,integer=TRUE)
  thin <- .number(thin,"thin",1,integer=TRUE)
  if ((iter-warmup)/thin < 12) .tt_error("Retain at least 12 draws per chain after warm-up and thinning.")
  list(chains=.number(chains,"chains",1,integer=TRUE), iter=iter, warmup=warmup, thin=thin,
       parallel=.flag(parallel,"parallel"), control=.validate_control(control,set_control,"control"),
       convergence_checks=if (!is.null(convergence_checks)) {
         .validate_control(convergence_checks,set_convergence_checks,"convergence_checks")
       },
       save=.choice(save,c("all","min"),"save"),
       seed=if (!is.null(seed)) .number(seed,"seed",0,integer=TRUE),
       silent=.flag(silent,"silent"))
}

# Diagnostic thresholds used by `RoBTT()` and `update.RoBTT()`.
.component_issues <- function(result, checks) {
  d <- result$diagnostics
  issues <- result$messages
  if (d$divergences > 0) issues <- c(issues, sprintf("Stan reported %d divergent transitions.", d$divergences))
  if (d$depth > 0) issues <- c(issues, sprintf("%d transitions reached the tree depth limit.", d$depth))
  if (!is.null(checks)) {
    table <- d$parameters
    if (any(!is.finite(table$R_hat) | !is.finite(table$ESS))) {
      issues <- c(issues, "At least one chain diagnostic is unavailable.")
    }
    if (any(table$R_hat > checks$max_Rhat, na.rm=TRUE)) {
      issues <- c(issues, sprintf("Maximum R-hat was %.3f.", max(table$R_hat, na.rm=TRUE)))
    }
    if (any(table$ESS < checks$min_ESS, na.rm=TRUE)) {
      issues <- c(issues, sprintf("Minimum bulk ESS was %.1f.", min(table$ESS, na.rm=TRUE)))
    }
  }
  unique(issues)
}

# Collect the component evidence and warnings described at `.assemble()`.
.sample_candidate <- function(job, obs, settings) {
  messages <- character()
  fit <- withCallingHandlers(
    .fit_component(obs, job$model, settings, job$seed),
    warning=function(w) {
      messages <<- c(messages,conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  fit$messages <- messages
  fit$seed <- job$seed
  fit
}

.load_worker <- function(paths) {
  .libPaths(paths)
  loadNamespace("RoBTT")
  NULL
}
environment(.load_worker) <- baseenv()

# Dispatch the models defined at `RoBTT()` and scored at `.assemble()`.
.fit_models <- function(plan, obs, settings, subset=seq_along(plan), previous=NULL, is_JASP=FALSE) {
  if (!length(subset)) return(list())
  base <- if (is.null(settings$seed)) sample.int(.Machine$integer.max,1L) else settings$seed
  jobs <- lapply(subset, function(i) {
    # Each candidate owns two adjacent streams. Move a retry past
    # every candidate's pair, including ones omitted from this subset.
    stream <- if (!is.null(previous) && !is.null(settings$seed)) {
      as.double(previous[[i]]$seed) + 2*length(plan)
    } else as.double(base) + 2*(i-1)
    seed <- stream %% (.Machine$integer.max - 1)
    list(model=plan[[i]], seed=as.integer(seed))
  })
  workers <- if (settings$parallel) min(length(jobs), RoBTT.get_option("max_cores")) else 1L
  if (workers==1L) {
    start_fn <- if (isTRUE(is_JASP)) get0("startProgressbar", mode="function")
    tick_fn <- if (isTRUE(is_JASP)) get0("progressbarTick", mode="function")
    if (is.function(start_fn)) do.call(start_fn, list(length(jobs)))
    out <- vector("list", length(jobs))
    for (k in seq_along(jobs)) {
      out[[k]] <- .sample_candidate(jobs[[k]], obs=obs, settings=settings)
      if (is.function(tick_fn)) do.call(tick_fn, list())
    }
    return(out)
  }
  cl <- parallel::makePSOCKcluster(workers)
  on.exit(parallel::stopCluster(cl))
  parallel::clusterCall(cl, .load_worker, .libPaths())
  parallel::parLapply(cl,jobs,.sample_candidate,obs=obs,settings=settings)
}

is.RoBTT <- function(x) {
  inherits(x,"RoBTT") && is.environment(x) && environmentIsLocked(x) && identical(x$schema,2L)
}

.require_fit <- function(x) {
  if (!is.RoBTT(x)) .tt_error("Refit this analysis with the matched BayesTools and RoBTT builds.",
                             "RoBTT_refit_required")
  invisible(x)
}

.results <- function(object) {
  .require_fit(object)
  object$storage
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Marginal likelihoods and posterior model probabilities
#'
#' `RoBTT()` and `update.RoBTT()` combine the component fits here.
#'
#' @section Model and estimand of model averaging:
#' For independent observations retained within the two group windows,
#' let \eqn{L_m} be the Normal or Student likelihood in `paired.stan`,
#' \eqn{\Pi_m} the component prior from `.plan()` and \eqn{w_m} the
#' prior model probability. Integrate over free parameters, evaluating
#' fixed coordinates at their declared values.
#' \deqn{Z_m=\int L_m(y\mid\theta)\,d\Pi_m(\theta),\qquad p_m=P(M=m\mid y)=\frac{w_m Z_m}{\sum_k w_k Z_k}.}
#' The posterior of a quantity \eqn{X} is the mixture
#' \eqn{\sum_m p_m P(X\in\cdot\mid y,m)}.
#'
#' @section Derivation:
#' 1. Change variables to the free `z` in `paired.stan`. With joint
#'    log density \eqn{\ell_m} including support Jacobians,
#'    \deqn{Z_m=\int_{\mathbb R^{P_m}}\exp[\ell_m(z)]\,dz.}
#'    `.fit_component()` sends the complete posterior chains of `z`
#'    and `.stan_target()` to `BayesTools::bt_bridge_draws()` with the
#'    proposal method, iteration limit, repetitions and bridge seed.
#'    `logml` collects the resulting estimates of \eqn{\log Z_m}.
#' 2. Bayes' rule gives unnormalized log probabilities
#'    \eqn{\log w_m+\log Z_m}. `BayesTools::bt_model_weights()` takes
#'    `logml`, `weights` and `status` for the probability table.
#' 3. `BayesTools::bt_ensemble()` takes the joint physical `sources`
#'    and the same log masses. A draw among \eqn{D_m} retained draws
#'    of model \eqn{m} carries mass \eqn{p_m/D_m}.
#'
#' @section What must not change:
#' Common improper priors leave an arbitrary common factor in the
#' evidences. Only ratios within this analysis have meaning. Omit no
#' positive-weight component on account of a diagnostic warning.
#' Storage settings preserve the joint population.
#'
#' @section Decisions:
#' None recorded
#' @section Checks:
#' `tests/testthat/test-target.R`, `tests/testthat/test-ensemble.R`
#' and `tests/testthat/test-compatibility.R`
#' @param call Original fit call.
#' @param obs Retained observations and windows.
#' @param plan Ordered components.
#' @param weights Prior probabilities in component order.
#' @param results Component fits with sources and log evidences.
#' @param settings Fit, diagnostic and storage settings.
#' @return Locked fit with the posterior population and model probabilities.
#' @noRd
.assemble <- function(call, obs, plan, weights, results, settings) {
  logml <- vapply(results, function(x) x$logml, 0)
  status <- vapply(results, function(x) x$status, "")
  posterior <- BayesTools::bt_model_weights(logml,weights,status)
  problems <- lapply(results, .component_issues, checks=settings$convergence_checks)
  failed <- which(lengths(problems)>0)
  if (length(failed)) {
    .tt_warn(sprintf("Models %s have sampling warnings. Inspect 'check_RoBTT()' before interpreting results.",
                     paste(failed,collapse=", ")), issues=problems)
  }
  if (settings$save=="min") {
    results <- lapply(results, function(x) {
      x$bridge <- x$coordinates <- NULL
      x
    })
  }
  # The same immutable owner supports multiple compatible projections.
  sources <- lapply(results, function(x) x$source)
  population <- BayesTools::bt_ensemble(sources, log(weights)+logml)
  BayesTools::bt_record("RoBTT", list(schema=2L, call=call, observations=obs, plan=plan,
    prior_weight=weights, posterior_weight=posterior, logml=logml, settings=settings,
    problems=problems, population=population, storage=results))
}

# The SD of a group of n equal observations can approach zero while that of the
# other group cannot. The share e of the other group in the precision and the
# reference variance then approach zero together. Integrated over the mean, the
# likelihood is at most e^(-(n - 1) / 2). The prior mass of the variances is
# e^(r + s), with r from 'prior_rho' and s from 'prior_sigma2', which is zero
# for the inverse variance. The bound does not hold if the value is an end of
# 'prior_mu' with an unbounded density, which is refused, as the SD can also
# approach zero with the degrees of freedom of a Student model.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Boundary check for a constant group
#'
#' `RoBTT()` checks for possible divergence of the evidence before fitting.
#'
#' @section Model and estimand of the boundary order:
#' For \eqn{n} identical observations in one group, consider the limit
#' in which its SD tends to zero while the other SD stays positive and
#' finite. Check the power of the evidence integral near that limit
#' under the prior laws in `.plan()`. The admission rule is given in
#' the RoBTT help.
#'
#' @section Derivation:
#' 1. Let \eqn{e} be the other group's share of precision. The variance
#'    formulas give \eqn{v=2e\sigma_{\rm other}^2} and variance
#'    \eqn{v/[2(1-e)]} for the constant group. On this path the SD
#'    is of order \eqn{\sqrt e}.
#' 2. At fixed shape, a peak of height of order \eqn{e^{-n/2}}
#'    has location width of order \eqn{\sqrt e}. Integration against
#'    a bounded location density gives order \eqn{e^{-(n-1)/2}}.
#' 3. A density of order \eqn{x^{r-1}} at distance \eqn{x} from an
#'    endpoint has boundary order \eqn{r}. `BayesTools::bt_law_end_asymp()`
#'    takes the law and the relevant side. Use orders \eqn{r} for
#'    the share and \eqn{s} for `sigma2`. Changing \eqn{v} to other
#'    variance at fixed \eqn{e} contributes a factor \eqn{2e}. Thus
#'    the local power integral converges when
#'    \deqn{\int_0^\epsilon e^{r+s-1-(n-1)/2}\,de<\infty\quad\Longleftrightarrow\quad r+s>(n-1)/2.}
#' 4. `order` uses zero for the inverse variance contribution and
#'    infinity if variance is bounded away from zero. A fixed or
#'    restricted share can exclude this path. For a singleton the
#'    likelihood exponent after location integration is zero.
#'
#' @section What must not change:
#' Check the upper share endpoint for constant group one and the lower
#' for group two. Screen an unbounded location prior at the repeated
#' value separately, except for Normal models with fixed share.
#' This local calculation concerns one path to the boundary.
#'
#' @section Decisions:
#' None recorded
#' @section Checks:
#' `tests/testthat/test-compatibility.R`
#' @param obs Retained sample summaries.
#' @param plan Ordered component laws.
#' @return Invisible NULL on acceptance, otherwise an error.
#' @noRd
.check_equal_groups <- function(obs, plan) {
  end_order <- function(law, side) BayesTools::bt_law_end_asymp(law, side)$order
  for (g in which(obs$ss <= 0)) {
    for (model in plan) {
      law <- model$laws$rho
      if (law$distribution == "point" && model$family == "normal") next
      location <- model$laws$mu
      at_end <- c("lower", "upper")[c(location$lower, location$upper) == obs$average[g]]
      if (any(vapply(at_end, end_order, 0, law = location) < 1)) {
        .tt_error(sprintf("The observations in group %d equal an end of 'prior_mu' with an unbounded density, so that the posterior can be improper. Use another 'prior_mu'.", g))
      }
      if (law$distribution == "point" || obs$N[g] == 1) next
      side <- c("upper", "lower")[g]
      if (law[[side]] != c(1, 0)[g]) next
      variance <- model$laws$sigma2
      order <- end_order(law, side) + if (inherits(variance, "RoBTT_reference")) 0 else
        if (variance$lower > 0) Inf else end_order(variance, "lower")
      if (order > (obs$N[g] - 1) / 2) next
      .tt_error(paste(
        sprintf("The posterior can be improper, because the %d retained observations in group %d are equal and the priors allow an SD near zero.", obs$N[g], g),
        "Set 'prior_rho = NULL' to fit models with equal variances only, or use a 'prior_sigma2' with a positive lower limit."
      ))
    }
  }
  invisible(NULL)
}

# Requiring at most two-thirds identical observations per group bounds
# the Student likelihood uniformly across both truncated and untruncated
# models and guarantees a proper posterior for all admitted priors. A single
# observation equal to them adds one to their number.
# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Multiplicity limit for Student observations
#'
#' `RoBTT()` screens the retained groups for a collapsing Student scale.
#'
#' @section Model and estimand of the tie count:
#' For a Student component let \eqn{k} be the largest multiplicity in
#' a group of size \eqn{n>1}. The RoBTT help limits the fraction of ties
#' to two thirds, with a stricter bound when the other group consists
#' of one observation equal to a most frequent value.
#'
#' @section Derivation:
#' 1. For scale \eqn{s} tending to zero at a repeated location, each
#'    matching observation contributes a factor of order \eqn{s^{-1}}.
#'    At fixed nonzero distance the Student kernel contributes
#'    \eqn{s^{-1}(1+c/s^2)^{-(\nu+1)/2}=O(s^\nu)} for \eqn{c>0}.
#' 2. The limiting power as \eqn{\nu} decreases to two is
#'    \eqn{2(n-k)-k}. Allow one more peak factor if `joined` is true.
#'    Requiring a nonnegative power gives the count rule
#'    \deqn{3k\le 2n-\mathbf{1}_{\rm joined}.}
#'    `max_tie` is the maximum of the tabulated multiplicities.
#'
#' @section What must not change:
#' Apply the rule if any Student model is present. It is a conservative
#' screen even when the prior fixes the degrees of freedom.
#'
#' @section Decisions:
#' None recorded
#' @section Checks:
#' `tests/testthat/test-compatibility.R`
#' @param obs Retained individual observations.
#' @param plan Component families.
#' @return Invisible NULL on acceptance, otherwise an error.
#' @noRd
.check_student_ties <- function(obs, plan) {
  if (!any(vapply(plan, function(m) m$family == "student", TRUE))) return(invisible(NULL))
  for (g in seq_len(2L)) {
    y <- obs$groups[[g]]
    if (length(y) == 1L) next
    u <- unique(y)
    count <- tabulate(match(y, u))
    max_tie <- max(count)
    other <- obs$groups[[3L - g]]
    joined <- length(other) == 1L && other %in% u[count == max_tie]
    if (3 * max_tie > 2 * obs$N[g] - joined) {
      .tt_error(paste(
        if (joined) sprintf("Too many of the retained observations in group %d (%d of %d) equal the single observation in group %d,",
                            g, max_tie, obs$N[g], 3L - g) else
          sprintf("More than two-thirds of the retained observations in group %d share the same value (%d of %d),",
                  g, max_tie, obs$N[g]),
        "so that the posterior of the Student models can be improper. Set 'prior_nu = NULL' to fit Normal models only."
      ))
    }
  }
  invisible(NULL)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Fit the crossed two-group models
#'
#' Construct the posterior population used by `tt_samples()`.
#'
#' @section Model and estimand of the fitted population:
#' Independent Normal or Student groups have a standardized mean
#' difference, a precision share and a common tail family. Given the
#' retained data, the target joint law of model and parameters is
#' \deqn{P(m,d\theta\mid y)=\frac{w_m L_m(y\mid\theta)\,d\Pi_m(\theta)}{\sum_k w_k\int L_k(y\mid t)\,d\Pi_k(t)}.}
#'
#' @section Derivation:
#' 1. `.observations()` resolves the retained sample. A finite endpoint
#'    selects the truncated defaults in `.plan()` and removes an
#'    unspecified Student alternative. `.check_equal_groups()` and
#'    `.check_student_ties()` screen for improper posteriors.
#' 2. `.fit_models()` samples each conditional posterior and estimates
#'    its normalizer. `.assemble()` combines these with the model
#'    probabilities from `.weights()`.
#'
#' @section What must not change:
#' All candidates use the same retained observations and windows.
#' Separate chain warnings from model inclusion.
#'
#' @section Decisions:
#' None recorded
#' @section Checks:
#' `tests/testthat/test-ensemble.R` and `tests/testthat/test-review.R`
#' @param x1,x2,mean1,mean2,sd1,sd2,N1,N2,truncation Inputs to `.observations()`.
#' @param prior_delta,prior_rho,prior_nu,prior_delta_null,prior_rho_null,prior_nu_null Hypothesis laws.
#' @param prior_mu,prior_sigma2 Common laws.
#' @param chains,iter,warmup,thin,parallel,control,convergence_checks,save,seed,silent Fit settings.
#' @param ... Optional progress integration.
#' @return A locked model ensemble.
#' @name RoBTT
#' @noRd
NULL

RoBTT <- function(x1=NULL, x2=NULL,
                  mean1=NULL, mean2=NULL, sd1=NULL, sd2=NULL, N1=NULL, N2=NULL,
                  truncation=NULL,
                  prior_delta=prior("cauchy",list(0,1/sqrt(2))),
                  prior_rho=prior("beta",list(1,1)),
                  prior_nu=prior("exponential",list(1)),
                  prior_delta_null=prior("point",list(0)),
                  prior_rho_null=prior("point",list(.5)), prior_nu_null=prior_none(),
                  prior_mu=NULL, prior_sigma2=NULL,
                  chains=4, iter=10000, warmup=5000, thin=1, parallel=FALSE,
                  control=set_control(), convergence_checks=set_convergence_checks(),
                  save="all", seed=NULL, silent=TRUE, ...) {
  dots <- .collect_dots(...)
  obs <- .observations(x1,x2,mean1,mean2,sd1,sd2,N1,N2,truncation)
  truncated <- any(is.finite(obs$window))
  if (truncated && missing(prior_nu)) prior_nu <- NULL
  plan <- .plan(prior_delta,prior_rho,prior_nu,prior_delta_null,prior_rho_null,
                prior_nu_null,prior_mu,prior_sigma2,truncated)
  if (is.null(obs$groups) && any(vapply(plan,function(m) m$family=="student",TRUE))) {
    .tt_error("Student models require raw observations. For summary data set 'prior_nu = NULL'.")
  }
  .check_equal_groups(obs, plan)
  .check_student_ties(obs, plan)
  settings <- .settings(chains,iter,warmup,thin,parallel,control,convergence_checks,save,seed,silent)
  results <- .fit_models(plan,obs,settings,is_JASP=dots$is_JASP)
  names(results) <- names(plan)
  .assemble(match.call(), obs, plan, .weights(plan), results, settings)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Revise prior model probabilities or repeat component fits
#'
#' Update the posterior population of `RoBTT()`.
#'
#' @section Model and estimand of a reweighted fit:
#' For the original models, data and parameter priors, new relative
#' model weights \eqn{a_m\ge0} give posterior probabilities
#' \eqn{p'_m=a_m Z_m/\sum_k a_k Z_k}, with component evidences \eqn{Z_m}.
#'
#' @section Derivation:
#' 1. Divide `prior_weights` by their maximum and then by the sum of
#'    the scaled weights. The maximum cancels, giving
#'    \eqn{w'_m=a_m/\sum_k a_k}. Otherwise keep the saved probabilities.
#' 2. Only requested refits replace component results. Pass `weights`
#'    and `results` to `.assemble()`. The normalizer of the prior
#'    weights cancels in the posterior ratio.
#'
#' @section What must not change:
#' Changing only model weights leaves every conditional posterior and
#' evidence estimate intact, including those now given zero weight.
#'
#' @section Decisions:
#' None recorded
#' @section Checks:
#' `tests/testthat/test-ensemble.R` and `tests/testthat/test-review.R`
#' @param object Current fit.
#' @param refit_failed Retry components with warnings when applicable.
#' @param prior_weights Relative model weights in fit order.
#' @param chains,iter,warmup,thin,parallel,control,convergence_checks,save,seed,silent Revised settings.
#' @param ... Optional progress integration.
#' @return A new locked fit.
#' @name update.RoBTT
#' @noRd
NULL

update.RoBTT <- function(object, refit_failed=TRUE, prior_weights=NULL, chains=NULL,
                         iter=NULL, warmup=NULL, thin=NULL, parallel=NULL, control=NULL,
                         convergence_checks=NULL, save=NULL, seed=NULL, silent=NULL, ...) {
  .require_fit(object)
  dots <- .collect_dots(...)
  .flag(refit_failed,"refit_failed")
  old <- object$settings
  supplied <- list(chains=chains, iter=iter, warmup=warmup, thin=thin, parallel=parallel,
                   control=control, convergence_checks=convergence_checks, save=save, seed=seed, silent=silent)
  # NULL explicitly clears these two optional settings. All other
  # NULL defaults inherit the corresponding value from the saved fit.
  supplied_names <- names(supplied)[!vapply(supplied,is.null,TRUE)]
  if (!missing(seed)) supplied_names <- union(supplied_names, "seed")
  if (!missing(convergence_checks)) supplied_names <- union(supplied_names, "convergence_checks")
  old[supplied_names] <- supplied[supplied_names]
  settings <- do.call(.settings, old)
  results <- .results(object)
  weights <- object$prior_weight
  if (!is.null(prior_weights)) {
    if (!is.numeric(prior_weights) || !is.null(dim(prior_weights)) ||
        length(prior_weights)!=length(weights) || any(!is.finite(prior_weights) | prior_weights<0) ||
        !any(prior_weights>0) || (!is.null(names(prior_weights)) && !identical(names(prior_weights),names(weights)))) {
      .tt_error("Supply one nonnegative model weight per candidate in fit order, with positive total mass.")
    }
    weights[] <- prior_weights / max(prior_weights)
    weights <- weights/sum(weights)
  }
  # Changing a sampling setting requests a fresh fit. A pure update of
  # prior model weights must never regenerate the component posteriors.
  full <- any(supplied_names %in% c("chains","iter","warmup","thin","control","seed"))
  upgrade <- object$settings$save=="min" && settings$save=="all"
  refit <- if (full) {
    seq_along(results)
  } else if (refit_failed && is.null(prior_weights) && (!upgrade || !missing(refit_failed))) {
    which(lengths(lapply(results,.component_issues,checks=settings$convergence_checks))>0L)
  } else integer()
  if (upgrade && length(refit) < length(results)) {
    .tt_error("Compact storage omitted bridge records. Supply a seed or sampling control to refit all models.",
              "RoBTT_storage_error")
  }
  if (length(refit)) {
    results[refit] <- .fit_models(object$plan, object$observations, settings, refit,
                                  previous=if (!full) results, is_JASP=dots$is_JASP)
  }
  .assemble(object$call, object$observations, object$plan, weights, results, settings)
}
