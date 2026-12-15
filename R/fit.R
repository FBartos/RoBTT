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

.variance_zero_exponent <- function(law) {
  if (law$lower > 0 || law$distribution %in% c("invgamma", "lognormal")) return(Inf)
  if (law$distribution == "gamma") return(law$parameters$shape - 1)
  if (law$distribution == "beta") return(law$parameters$alpha - 1)
  if (law$distribution == "inverse_variance") return(-1)
  0
}

.rho_boundary_exponent <- function(law, group) {
  if (law$distribution == "point") return(Inf)
  if (group == 1L) {
    if (law$upper < 1) return(Inf)
    if (law$distribution == "beta") return(law$parameters$beta - 1)
    return(0)
  }
  if (law$lower > 0 || law$distribution %in% c("invgamma", "lognormal")) return(Inf)
  if (law$distribution == "beta") return(law$parameters$alpha - 1)
  if (law$distribution == "gamma") return(law$parameters$shape - 1)
  0
}

.delta_tail_exponent <- function(law, diff) {
  if (law$distribution == "point") return(Inf)
  if ((diff > 0 && is.finite(law$upper)) || (diff < 0 && is.finite(law$lower))) return(Inf)
  if (law$distribution == "cauchy") return(2)
  if (law$distribution == "t") return(law$parameters$df + 1)
  Inf
}

.check_posterior_propriety <- function(obs, plan) {
  if (!any(obs$ss == 0)) return(invisible(NULL))
  msg <- paste(
    "Zero within-group variation in the retained observations induces an improper posterior",
    "under the supplied 'prior_sigma2'. Supply a variance prior that vanishes at zero",
    "(such as 'invgamma' or 'lognormal') or set a strictly positive lower truncation bound."
  )
  for (m in plan) {
    v_exp <- .variance_zero_exponent(m$laws$sigma2)
    if (!is.finite(v_exp)) next
    if (all(obs$ss == 0)) {
      if (obs$average[1L] == obs$average[2L]) {
        if (v_exp <= (sum(obs$N) - 3) / 2) .tt_error(msg)
      } else {
        d_tail <- .delta_tail_exponent(m$laws$delta, obs$average[2L] - obs$average[1L])
        if (is.finite(d_tail) && v_exp + d_tail / 2 <= (sum(obs$N) - 3) / 2) .tt_error(msg)
        if (m$family == "student") {
          nu_min <- 2 + m$laws$nu$lower
          for (g in 1:2) {
            if (v_exp + obs$N[3L - g] * nu_min / 2 <= (obs$N[g] - 3) / 2) .tt_error(msg)
          }
        }
      }
    }
    for (g in which(obs$ss == 0 & obs$N >= 2L)) {
      r_exp <- .rho_boundary_exponent(m$laws$rho, g)
      if (is.finite(r_exp) && v_exp + r_exp <= (obs$N[g] - 5) / 2) {
        .tt_error(msg)
      }
    }
  }
  invisible(NULL)
}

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
  if (!truncated && is.null(prior_sigma2) && any(obs$ss==0)) {
    .tt_error("Use a proper 'prior_sigma2' when a group has no within-group variation.")
  }
  .check_posterior_propriety(obs, plan)
  settings <- .settings(chains,iter,warmup,thin,parallel,control,convergence_checks,save,seed,silent)
  results <- .fit_models(plan,obs,settings,is_JASP=dots$is_JASP)
  names(results) <- names(plan)
  .assemble(match.call(), obs, plan, .weights(plan), results, settings)
}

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
