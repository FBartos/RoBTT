# Only this adapter knows Stan's order and names. The joint target is
# always scored in the independent variables z used for sampling.
.stan_data <- function(obs, model) {
  laws <- model$laws
  student <- model$family == "student"
  if (student && is.null(obs$groups)) {
    .tt_error("Student models require raw observations. For summary data set 'prior_nu = NULL'.")
  }
  free <- which(vapply(laws, function(law) law$distribution != "point", TRUE))
  reference <- vapply(laws, function(law) {
    if (inherits(law,"RoBTT_reference")) return(if (law$distribution=="flat") 0 else 1)
    BayesTools::bt_quantile(law, .5)
  }, 0)
  log_ref <- vapply(free, function(j) {
    if (inherits(laws[[j]],"RoBTT_reference")) return(0)
    BayesTools::bt_log_density(laws[[j]], reference[j])
  }, 0)
  if (any(!is.finite(c(reference, log_ref)))) .tt_error("The prior median or its density is not finite.")
  kind <- vapply(laws[free], function(x) match(x$distribution, .laws), 1L)
  hyper <- matrix(0, length(free), 3L)
  for (j in seq_along(free)) {
    params <- laws[[free[j]]]$parameters
    if (length(params)) hyper[j,seq_along(params)] <- unlist(params)
  }
  bounds <- t(vapply(laws[free], function(x) c(x$lower,x$upper), numeric(2)))
  limited <- is.finite(bounds)
  bounds[!limited] <- 0
  bounded <- is.finite(obs$window)
  window <- obs$window
  window[!bounded] <- 0
  list(N=obs$N, average=obs$average, ss=obs$ss,
       window=window, bounded=1L*bounded,
       K=length(laws), y=if (student) unlist(obs$groups, use.names=FALSE) else numeric(),
       P=length(free), index=unname(free), kind=unname(kind), hyper=hyper,
       bounds=unname(bounds), limited=unname(1L*limited),
       reference=unname(reference), log_prior_reference=unname(log_ref))
}

.initial_z <- function(data, model) {
  values <- data$reference
  # The common reference priors have no center. Use the observed
  # mid-point and pooled variance solely as their initial state.
  if (inherits(model$laws$mu, "RoBTT_reference")) values[1] <- mean(data$average)
  if (inherits(model$laws$sigma2, "RoBTT_reference")) values[2] <- sum(data$ss)/sum(data$N)
  z <- vapply(seq_along(data$index), function(j) {
    x <- values[data$index[j]]
    b <- data$bounds[j,]
    flags <- data$limited[j,] == 1
    if (all(flags)) log(x-b[1]) - log(b[2]-x)
    else if (flags[1]) log(x-b[1])
    else if (flags[2]) log(b[2]-x)
    else x
  }, 0)
  if (any(!is.finite(z))) .tt_error("Cannot initialize the retained data and prior scales.")
  list(z=z)
}

.stan_sample <- function(data, model, settings, seed) {
  fit <- rstan::sampling(
    stanmodels[["paired"]], data=data, init=rep(list(.initial_z(data,model)), settings$chains),
    iter=settings$iter, warmup=settings$warmup, chains=settings$chains, thin=settings$thin,
    seed=seed, cores=1L, control=settings$control[c("adapt_delta","max_treedepth")],
    refresh=if (settings$silent) 0L else 100L, open_progress=FALSE,
    show_messages=!settings$silent
  )
  if (!inherits(fit,"stanfit") || fit@mode != 0L) {
    .tt_error("Stan failed to produce posterior chains. Inspect the data and prior scales.", "RoBTT_stan_error")
  }
  fit
}

.stan_source <- function(fit, model, settings) {
  raw <- rstan::extract(fit, permuted=FALSE, inc_warmup=FALSE)
  K <- length(model$laws)
  P <- sum(vapply(model$laws, function(x) x$distribution != "point", TRUE))
  if (dim(raw)[2L] != settings$chains || dim(raw)[1L] != ceiling((settings$iter-settings$warmup)/settings$thin)) {
    .tt_error("Stan returned incomplete chains.", "RoBTT_stan_error")
  }
  ids <- c(sprintf("theta[%d]", seq_len(K)), "pooled",
           "group_mean[1]", "group_mean[2]", "group_sd[1]", "group_sd[2]")
  free <- sprintf("z[%d]", seq_len(P))
  chains <- seq_len(settings$chains)
  stamp <- function(block) {
    first <- settings$warmup + 1
    attr(block,"mcpar") <- c(first, first + (nrow(block)-1)*settings$thin, settings$thin)
    block
  }
  coordinates <- BayesTools::bt_draws(lapply(chains, function(j) stamp(raw[,j,free])))
  physical <- lapply(chains, function(j) {
    x <- raw[,j,ids]
    colnames(x) <- c(names(model$laws), "pooled_sigma", .groups)
    if (model$family=="student") x[,"nu"] <- x[,"nu"] + 2
    stamp(x)
  })
  n <- dim(raw)[1] * length(chains)
  atom <- vapply(model$laws, function(law) law$distribution == "point", TRUE)
  atom <- c(atom, stats::setNames(rep(FALSE,5L), c("pooled_sigma",.groups)))
  flags <- function(x) matrix(rep(x,each=n), n, length(x), dimnames=list(NULL,names(x)))
  source <- BayesTools::bt_draws(physical, events=flags(c(model$active, student=model$family=="student", normal=model$family=="normal")), atoms=flags(atom),
                                constants=if (model$family=="normal") c(nu=Inf))
  list(coordinates=coordinates, source=source)
}

# The joint density of `paired::model` at one unconstrained draw, and its
# 'bt_batch' form for the rows of a matrix of draws.
.stan_target <- function(fit) {
  # z is already unconstrained. Its support Jacobian is in the model.
  target <- function(z) rstan::log_prob(fit, unname(z), adjust_transform=FALSE, gradient=FALSE)
  # Resolve the compiled method once per fit. Keep the public scalar method
  # if this rstan version does not expose the fitted instance.
  score <- tryCatch(fit@.MISC$stan_fit_instance$log_prob, error=function(e) NULL)
  if (is.function(score)) {
    attr(target, "bt_batch") <- function(z) {
      z <- unname(z)
      vapply(seq_len(nrow(z)), function(i) score(z[i, ], FALSE, FALSE), 0)
    }
  }
  target
}

.stan_diagnostics <- function(fit, source, settings) {
  # Use physical coordinates and rank diagnostics, never the printed table.
  atom <- BayesTools::bt_sample_masks(source)$atom[1L,]
  x <- as.matrix(source)[,!atom,drop=FALSE]
  n <- settings$chains
  parameters <- lapply(seq_len(ncol(x)), function(i) {
    draws <- matrix(x[,i], ncol=n)
    data.frame(parameter=colnames(x)[i], ESS=posterior::ess_bulk(draws),
               tail_ESS=posterior::ess_tail(draws), R_hat=posterior::rhat(draws),
               MCSE=posterior::mcse_mean(draws), SD=stats::sd(x[,i]))
  })
  chain <- rstan::get_sampler_params(fit, inc_warmup=FALSE)
  list(parameters=do.call(rbind, parameters),
       divergences=sum(vapply(chain, function(y) sum(y[,"divergent__"]), 0)),
       depth=sum(vapply(chain, function(y) sum(y[,"treedepth__"] >= settings$control$max_treedepth), 0)))
}

.fit_component <- function(obs, model, settings, seed) {
  data <- .stan_data(obs, model)
  fit <- .stan_sample(data, model, settings, seed)
  samples <- .stan_source(fit, model, settings)
  score <- BayesTools::bt_bridge_draws(
    samples$coordinates, .stan_target(fit), method=settings$control$method,
    maxiter=settings$control$bridge_max_iter, seed=seed+1L, silent=settings$silent,
    repetitions=settings$control$repetitions
  )
  if (!isTRUE(score$converged)) {
    .tt_error("Bridge sampling failed to converge. Increase 'bridge_max_iter' in 'set_control()'.",
              "RoBTT_bridge_error", diagnostics=score$repetitions)
  }
  list(status="sampled", source=samples$source, coordinates=samples$coordinates, logml=score$logml,
       diagnostics=.stan_diagnostics(fit, samples$source, settings),
       bridge_mcse=max(score$bridge$mcse_logml), overlap=min(score$bridge$overlap),
       bridge=score$bridge)
}
