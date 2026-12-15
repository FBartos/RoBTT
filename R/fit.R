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

.zero_density_exponent <- function(law) {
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
  .zero_density_exponent(law)
}

# Local mass exponent b such that P(|X - target| <= s) ~ s^b as s -> 0+.
# Returns Inf when target is outside the closed support or density vanishes faster than any power.
.local_mass_exponent <- function(law, target) {
  if (target < law$lower || target > law$upper) return(Inf)
  if (law$distribution == "point") return(if (target == law$lower) 0 else Inf)
  if (law$distribution %in% c("invgamma", "lognormal")) {
    return(if (target == 0) Inf else 1)
  }
  if (law$distribution == "gamma") {
    return(if (target == 0) law$parameters$shape else 1)
  }
  if (law$distribution == "beta") {
    if (target == 0) return(law$parameters$alpha)
    if (target == 1) return(law$parameters$beta)
    return(1)
  }
  1
}

.single_group_mu_exponent <- function(mu_law, delta_law, target, group) {
  if (delta_law$distribution == "point" && delta_law$lower == 0) {
    return(.local_mass_exponent(mu_law, target))
  }
  if (group == 1L) {
    if (delta_law$lower >= 0 && target > mu_law$upper) return(Inf)
    if (delta_law$upper <= 0 && target < mu_law$lower) return(Inf)
    if (delta_law$lower >= 0 && target == mu_law$upper) return(.local_mass_exponent(mu_law, target))
    if (delta_law$upper <= 0 && target == mu_law$lower) return(.local_mass_exponent(mu_law, target))
  } else {
    if (delta_law$lower >= 0 && target < mu_law$lower) return(Inf)
    if (delta_law$upper <= 0 && target > mu_law$upper) return(Inf)
    if (delta_law$lower >= 0 && target == mu_law$lower) return(.local_mass_exponent(mu_law, target))
    if (delta_law$upper <= 0 && target == mu_law$upper) return(.local_mass_exponent(mu_law, target))
  }
  1
}

.tail_exponent <- function(law, dir) {
  if (law$distribution == "flat") return(0)
  if (law$distribution == "point") return(Inf)
  if ((dir > 0 && is.finite(law$upper)) || (dir < 0 && is.finite(law$lower))) return(Inf)
  if (law$distribution == "cauchy") return(2)
  if (law$distribution == "t") return(law$parameters$df + 1)
  if (law$distribution == "invgamma") return(law$parameters$shape + 1)
  Inf
}

.can_cross_bound <- function(mu_law, delta_law, group, bound, is_lower) {
  delta_zero <- delta_law$distribution == "point" && delta_law$lower == 0
  if (is_lower) {
    if (mu_law$lower < bound) return(TRUE)
    if (delta_zero) return(FALSE)
    if (group == 1L) delta_law$upper > 0 else delta_law$lower < 0
  } else {
    if (mu_law$upper > bound) return(TRUE)
    if (delta_zero) return(FALSE)
    if (group == 1L) delta_law$lower < 0 else delta_law$upper > 0
  }
}

.student_v_diverges <- function(p_at_min, m_away, e_fixed, e_edge) {
  if (p_at_min < -1) return(TRUE)
  if (p_at_min > -1) return(FALSE)
  e_fixed || m_away == 0L || (is.finite(e_edge) && e_edge <= 0)
}

.check_student_propriety <- function(obs, m, v_exp) {
  y1 <- obs$groups[[1L]]
  y2 <- obs$groups[[2L]]
  N1 <- obs$N[1L]
  N2 <- obs$N[2L]
  N <- N1 + N2
  u1 <- unique(y1); k1 <- tabulate(match(y1, u1))
  u2 <- unique(y2); k2 <- tabulate(match(y2, u2))
  y_all <- c(y1, y2)
  u_all <- unique(y_all); k_all <- tabulate(match(y_all, u_all))

  e_law <- m$laws$nu
  e_fixed <- e_law$distribution == "point"
  e_exp <- if (e_fixed) Inf else .zero_density_exponent(e_law)
  e_edge <- if (e_law$lower > 0) 0 else e_exp
  nu_min <- 2 + e_law$lower
  mu_law <- m$laws$mu
  delta_law <- m$laws$delta
  rho_law <- m$laws$rho
  delta_fixed <- delta_law$distribution == "point"
  delta_zero <- delta_fixed && delta_law$lower == 0

  nu_bad <- FALSE
  v_bad <- FALSE

  # Direction S1: excess degrees of freedom (nu - 2) -> 0 with sigma2 fixed.
  if (is.finite(e_exp)) {
    # S1a/S1b: common-scale collapse with rho fixed in interior.
    if (delta_zero) {
      cand <- which(3 * k_all >= 2 * (N + e_exp + 1))
      for (idx in cand) {
        b_mu <- .local_mass_exponent(mu_law, u_all[idx])
        if (is.finite(b_mu) && e_exp + b_mu / 2 + (N - k_all[idx]) - k_all[idx] / 2 <= -1) {
          nu_bad <- TRUE
          break
        }
      }
    } else {
      # Single-group concentration (always available if one group has heavy ties).
      for (g in 1:2) {
        ug <- if (g == 1L) u1 else u2
        kg <- if (g == 1L) k1 else k2
        cand <- which(3 * kg >= 2 * (N + e_exp + 1))
        for (idx in cand) {
          b_mu <- .single_group_mu_exponent(mu_law, delta_law, ug[idx], g)
          if (is.finite(b_mu) && e_exp + b_mu / 2 + (N - kg[idx]) - kg[idx] / 2 <= -1) {
            nu_bad <- TRUE
            break
          }
        }
        if (nu_bad) break
      }
      # Simultaneous two-group concentration at (c1, c2).
      if (!nu_bad) {
        need <- (2 / 3) * (N + e_exp + 1)
        idx1 <- which(k1 + max(k2) >= need)
        idx2 <- which(k2 + max(k1) >= need)
        for (i1 in idx1) {
          for (i2 in idx2) {
            ktot <- k1[i1] + k2[i2]
            if (ktot < need) next
            diff <- u2[i2] - u1[i1]
            if (delta_fixed) {
              if (sign(diff) != sign(delta_law$lower)) next
              b_delta <- 1
            } else if (diff == 0) {
              b_delta <- .local_mass_exponent(delta_law, 0)
            } else if (diff > 0) {
              b_delta <- if (delta_law$upper > 0) 1 else Inf
            } else {
              b_delta <- if (delta_law$lower < 0) 1 else Inf
            }
            b_mu <- .local_mass_exponent(mu_law, 0.5 * (u1[i1] + u2[i2]))
            if (is.finite(b_mu) && is.finite(b_delta) &&
                e_exp + (b_mu + b_delta) / 2 + (N - ktot) - ktot / 2 <= -1) {
              nu_bad <- TRUE
              break
            }
          }
          if (nu_bad) break
        }
      }
    }
    # S1c: excess nu -> 0 and free rho -> boundary simultaneously (sigma2 fixed).
    if (!nu_bad) {
      d_cost <- if (delta_zero) 0 else if (delta_fixed) Inf else .local_mass_exponent(delta_law, 0) / 2
      if (is.finite(d_cost)) {
        for (g in 1:2) {
          r_exp <- .rho_boundary_exponent(rho_law, g)
          if (!is.finite(r_exp)) next
          ug <- if (g == 1L) u1 else u2
          kg <- if (g == 1L) k1 else k2
          Ng <- obs$N[g]
          cand <- which(3 * kg >= 2 * (Ng + e_exp + r_exp + d_cost + 2))
          for (idx in cand) {
            b_mu <- .single_group_mu_exponent(mu_law, delta_law, ug[idx], g)
            if (is.finite(b_mu) &&
                e_exp + r_exp + 1 + b_mu / 2 + d_cost + (Ng - kg[idx]) - kg[idx] / 2 <= -1) {
              nu_bad <- TRUE
              break
            }
          }
          if (nu_bad) break
        }
      }
    }
  }

  # Direction S2: variance sigma2 -> 0 with nu >= nu_min.
  if (is.finite(v_exp)) {
    # S2a: same-point concentration with rho fixed in interior.
    cand <- which((1 + nu_min) * k_all >= N * nu_min + 2 * v_exp + 2)
    for (idx in cand) {
      b_mu <- .local_mass_exponent(mu_law, u_all[idx])
      m_away <- N - k_all[idx]
      p_min <- v_exp + b_mu / 2 - k_all[idx] / 2 + m_away * nu_min / 2
      if (is.finite(b_mu) && .student_v_diverges(p_min, m_away, e_fixed, e_edge)) {
        v_bad <- TRUE
        break
      }
    }
    # S2a': distinct-point concentration requiring |delta| -> Inf.
    if (!v_bad && !delta_fixed) {
      d_pos <- .tail_exponent(delta_law, 1)
      d_neg <- .tail_exponent(delta_law, -1)
      d_min <- min(d_pos, d_neg)
      if (is.finite(d_min)) {
        need <- (N * nu_min + 2 * v_exp + d_min + 2) / (1 + nu_min)
        idx1 <- which(k1 + max(k2) >= need)
        idx2 <- which(k2 + max(k1) >= need)
        for (i1 in idx1) {
          for (i2 in idx2) {
            if (u1[i1] == u2[i2]) next
            ktot <- k1[i1] + k2[i2]
            if (ktot < need) next
            d_tail <- .tail_exponent(delta_law, u2[i2] - u1[i1])
            b_mu <- .local_mass_exponent(mu_law, 0.5 * (u1[i1] + u2[i2]))
            m_away <- N - ktot
            p_min <- v_exp + (b_mu + d_tail) / 2 - ktot / 2 + m_away * nu_min / 2
            if (is.finite(b_mu) && is.finite(d_tail) &&
                .student_v_diverges(p_min, m_away, e_fixed, e_edge)) {
              v_bad <- TRUE
              break
            }
          }
          if (v_bad) break
        }
      }
    }
    # S2b: single-group variance collapse via free rho -> boundary.
    if (!v_bad) {
      for (g in 1:2) {
        r_exp <- .rho_boundary_exponent(rho_law, g)
        if (!is.finite(r_exp)) next
        ug <- if (g == 1L) u1 else u2
        kg <- if (g == 1L) k1 else k2
        Ng <- obs$N[g]
        cand <- which((1 + nu_min) * kg >= Ng * nu_min + 2 * (v_exp + r_exp + 2))
        for (idx in cand) {
          b_mu <- .single_group_mu_exponent(mu_law, delta_law, ug[idx], g)
          m_away <- Ng - kg[idx]
          p_min <- v_exp + r_exp + 1 + b_mu / 2 - kg[idx] / 2 + m_away * nu_min / 2
          if (is.finite(b_mu) && .student_v_diverges(p_min, m_away, e_fixed, e_edge)) {
            v_bad <- TRUE
            break
          }
        }
        if (v_bad) break
      }
    }
  }

  if (nu_bad && v_bad) {
    .tt_error(paste(
      "Tied observations induce an improper Student posterior across both the degrees-of-freedom",
      "and variance boundaries. Set 'prior_nu = NULL', or bound both 'prior_nu' and 'prior_sigma2' away from zero."
    ))
  }
  if (nu_bad) {
    .tt_error(paste(
      "Tied observations induce an improper Student posterior as the degrees of freedom approach 2.",
      "Set 'prior_nu = NULL' or supply a 'prior_nu' bounded away from zero."
    ))
  }
  if (v_bad) {
    .tt_error(paste(
      "Tied observations induce an improper Student posterior under the model's variance prior.",
      "Set 'prior_nu = NULL', supply a 'prior_sigma2' that vanishes at zero (such as 'invgamma' or 'lognormal'),",
      "or set a positive lower truncation bound on 'prior_sigma2'."
    ))
  }
  invisible(NULL)
}

.check_posterior_propriety <- function(obs, plan) {
  msg_bound <- paste(
    "All retained observations in a group lie on a truncation boundary, inducing a degenerate",
    "truncated Normal likelihood. Verify the observations and truncation bounds or remove truncation."
  )
  msg_var <- paste(
    "Zero within-group variation in the retained observations induces an improper posterior",
    "under the model's variance prior. Supply a 'prior_sigma2' that vanishes at zero",
    "(such as 'invgamma' or 'lognormal') or set a strictly positive lower truncation bound."
  )
  at_lo <- (obs$ss == 0) & (obs$average == obs$window[, 1L])
  at_hi <- (obs$ss == 0) & (obs$average == obs$window[, 2L])
  at_bound <- at_lo | at_hi

  for (m in plan) {
    v_exp <- .zero_density_exponent(m$laws$sigma2)
    if (m$family == "student") {
      .check_student_propriety(obs, m, v_exp)
      next
    }
    if (!any(obs$ss == 0)) next

    # Truncated Normal boundary degeneracy when group mean can step outside the window.
    if (any(at_bound)) {
      can_cross <- vapply(1:2, function(g) {
        if (!at_bound[g]) return(FALSE)
        .can_cross_bound(m$laws$mu, m$laws$delta, g,
                         if (at_lo[g]) obs$window[g, 1L] else obs$window[g, 2L], at_lo[g])
      }, logical(1))
      dirs <- ifelse(at_lo, -1, 1)
      if (all(can_cross)) {
        if (is.finite(v_exp) && v_exp <= sum(obs$N) - 1) .tt_error(msg_bound)
        if (dirs[1L] == dirs[2L]) {
          m_tail <- .tail_exponent(m$laws$mu, dirs[1L])
          if (is.finite(m_tail) && sum(obs$N) - m_tail >= -1) .tt_error(msg_bound)
        } else {
          d_dir <- if (dirs[2L] > 0) 1 else -1
          d_tail <- .tail_exponent(m$laws$delta, d_dir)
          if (is.finite(d_tail) && sum(obs$N) - d_tail >= -1) .tt_error(msg_bound)
        }
      }
      for (g in which(can_cross)) {
        dir <- dirs[g]
        r_exp <- .rho_boundary_exponent(m$laws$rho, g)
        # B1: variance collapse s_g -> 0 via free rho.
        if (is.finite(v_exp) && is.finite(r_exp) && v_exp + r_exp <= obs$N[g] - 2) {
          .tt_error(msg_bound)
        }
        # B2: location escape mu_g -> dir * Inf with sigma2 fixed, keeping group 3-g finite.
        m_tail <- .tail_exponent(m$laws$mu, dir)
        d_dir <- if (g == 1L) -dir else dir
        d_tail <- .tail_exponent(m$laws$delta, d_dir)
        if (is.finite(m_tail) && is.finite(d_tail) && obs$N[g] - m_tail - d_tail >= -1) {
          .tt_error(msg_bound)
        }
        # B3: free rho -> boundary with sigma2 fixed (s_{3-g} -> Inf, pooled -> Inf).
        delta_ok <- if (d_dir > 0) m$laws$delta$upper > 0 else m$laws$delta$lower < 0
        if (is.finite(r_exp) && is.finite(m_tail) && delta_ok) {
          other <- 3L - g
          other_bounded <- all(is.finite(obs$window[other, ]))
          other_cost <- if (other_bounded) 0 else obs$N[other]
          if (r_exp + (m_tail - obs$N[g] + other_cost) / 2 <= -1) {
            .tt_error(msg_bound)
          }
        }
      }
    }

    if (!is.finite(v_exp)) next
    if (all(obs$ss == 0)) {
      if (obs$average[1L] == obs$average[2L]) {
        b_mu <- .local_mass_exponent(m$laws$mu, obs$average[1L])
        if (is.finite(b_mu) && v_exp + b_mu / 2 - sum(obs$N) / 2 <= -1) .tt_error(msg_var)
      } else {
        b_mu <- .local_mass_exponent(m$laws$mu, 0.5 * (obs$average[1L] + obs$average[2L]))
        d_tail <- .tail_exponent(m$laws$delta, obs$average[2L] - obs$average[1L])
        if (is.finite(b_mu) && is.finite(d_tail) &&
            v_exp + (b_mu + d_tail) / 2 - sum(obs$N) / 2 <= -1) {
          .tt_error(msg_var)
        }
      }
    }
    for (g in which(obs$ss == 0 & obs$N >= 2L)) {
      r_exp <- .rho_boundary_exponent(m$laws$rho, g)
      b_mu <- .single_group_mu_exponent(m$laws$mu, m$laws$delta, obs$average[g], g)
      if (is.finite(r_exp) && is.finite(b_mu) &&
          v_exp + r_exp + 1 + b_mu / 2 - obs$N[g] / 2 <= -1) {
        .tt_error(msg_var)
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
