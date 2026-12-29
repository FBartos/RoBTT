# Model averaging uses one population. All coordinates of a resampled
# occurrence come from the same model, chain and iteration.
.population <- function(object) {
  .require_fit(object)
  object$population
}

.conditions <- function(event) {
  if (is.null(event)) return(NULL)
  .choice(event, c(names(.components),"student","normal"), "event")
}

tt_samples <- function(object, quantities=NULL, event=NULL, n=NULL, seed=NULL) {
  .require_fit(object)
  if (is.null(quantities)) quantities <- .quantities
  BayesTools::bt_samples(.population(object), quantities=quantities,
                         event=.conditions(event), n=n, seed=seed)
}

coef.RoBTT <- function(object, ...) {
  .no_dots(...)
  table <- BayesTools::bt_summary(tt_samples(object, c("delta","rho")), numeric())
  stats::setNames(table$mean,table$parameter)
}

print.RoBTT <- function(x, ...) {
  .require_fit(x)
  cat("Robust Bayesian t-test\n")
  print(x$call)
  print(stats::coef(x), ...)
  invisible(x)
}

.logsum <- function(x) {
  if (!length(x) || !any(is.finite(x))) return(-Inf)
  peak <- max(x)
  peak + log(sum(exp(x-peak)))
}

.bayes_factor <- function(active, weights, logml, logBF, BF01) {
  mass <- log(weights)
  if (!any(active & weights>0) || !any(!active & weights>0)) return(NA_real_)
  marginal <- function(i) .logsum(mass[i]+logml[i]) - .logsum(mass[i])
  contrast <- marginal(active) - marginal(!active)
  if (BF01) contrast <- -contrast
  if (logBF) contrast else exp(contrast)
}

.bf_name <- function(logBF, BF01) {
  paste0(if (logBF) "log_", if (BF01) "BF01" else "BF10")
}

.inclusion_table <- function(plan, weights, posterior=NULL, logml=NULL, logBF=FALSE, BF01=FALSE,
                             only_present=FALSE) {
  ids <- names(.components)
  if (only_present) {
    present <- vapply(ids, function(id) {
      any(vapply(plan, function(m) m$active[[id]], TRUE) & weights > 0)
    }, TRUE)
    ids <- ids[present]
  }
  if (!length(ids)) {
    out <- data.frame(component=character(), parameter=character(), hypothesis=character(),
                      n_models=integer(), prior_prob=numeric())
    if (!is.null(logml)) {
      out$post_prob <- numeric()
      out[[.bf_name(logBF,BF01)]] <- numeric()
    }
    return(out)
  }
  do.call(rbind, lapply(ids, function(id) {
    active <- vapply(plan,function(m) m$active[[id]],TRUE)
    item <- data.frame(component="inclusion",parameter=id, hypothesis=.components[[id]],
                       n_models=sum(active), prior_prob=sum(weights[active]))
    if (!is.null(logml)) {
      item$post_prob <- sum(posterior[active])
      item[[.bf_name(logBF,BF01)]] <- .bayes_factor(active,weights,logml,logBF,BF01)
    }
    item
  }))
}

.law_name <- function(x, short, remove_zero) {
  if (is.null(x)) return("Normal limit")
  if (inherits(x,"RoBTT_reference")) return(x$distribution)
  if (x$distribution=="point" && x$lower==0 && remove_zero) return("")
  BayesTools::bt_law_info(x)[[if (short) "family_label" else "label"]]
}

.model_table <- function(plan, weights, posterior=NULL, logml=NULL, logBF=FALSE, BF01=FALSE,
                         short=FALSE, remove_zero=FALSE) {
  result <- data.frame(component="model", parameter=names(plan),
                       family=unname(vapply(plan,function(m) m$family, "")),
                       prior_prob=unname(weights))
  for (id in c("mu","sigma2",names(.components))) {
    result[[id]] <- vapply(plan, function(m) .law_name(m$laws[[id]],short,remove_zero), "")
  }
  if (!is.null(logml)) {
    result$post_prob <- unname(posterior)
    result$logml <- unname(logml)
    result[[.bf_name(logBF,BF01)]] <- vapply(seq_along(plan), function(i) {
      .bayes_factor(seq_along(plan)==i, weights, logml, logBF, BF01)
    }, 0)
  }
  result
}

check_setup <- function(prior_delta=prior("cauchy",list(0,1/sqrt(2))),
                        prior_rho=prior("beta",list(1,1)),
                        prior_nu=prior("exponential",list(1)),
                        prior_delta_null=prior("point",list(0)),
                        prior_rho_null=prior("point",list(.5)), prior_nu_null=prior_none(),
                        prior_mu=NULL, prior_sigma2=NULL, truncation=NULL,
                        models=FALSE, silent=FALSE) {
  truncated <- .window(truncation, setup=TRUE)
  if (truncated && missing(prior_nu)) prior_nu <- NULL
  plan <- .plan(prior_delta,prior_rho,prior_nu,prior_delta_null,prior_rho_null,
                prior_nu_null,prior_mu,prior_sigma2,truncated)
  weights <- .weights(plan)
  tables <- list(components=.inclusion_table(plan, weights))
  if (.flag(models,"models")) tables$models <- .model_table(plan,weights)
  out <- .summary_record(tables)
  if (!.flag(silent,"silent")) print(out)
  invisible(out)
}

# Public field names must not change with the session's printing options.
.probability_labels <- function(probs) {
  vapply(probs, format, "", trim=TRUE, digits=15L, scientific=0L, decimal.mark=".")
}

.estimates <- function(samples, probs, component) {
  requested <- unique(c(.5,probs))
  table <- BayesTools::bt_summary(samples, requested)
  # Match numeric requests in their original order. Column formatting
  # depends on scipen and a printed quantile is not a stable lookup key.
  values <- table[3L + seq_along(requested)]
  out <- data.frame(component=component, parameter=table$parameter,
                    Mean=table$mean, SD=table$sd, Median=values[[1L]])
  labels <- .probability_labels(probs)
  for (j in seq_along(probs)) out[[paste0("CI_",labels[j])]] <- values[[match(probs[j],requested)]]
  out
}

.empty_estimates <- function(probs) {
  out <- data.frame(component=character(), parameter=character(),
                    Mean=numeric(), SD=numeric(), Median=numeric())
  for (label in .probability_labels(probs)) out[[paste0("CI_",label)]] <- numeric()
  out
}

.robtt_bt_table <- function(df, id, title) {
  if (is.null(df) || !is.data.frame(df)) return(NULL)
  n <- nrow(df)
  comp_vec <- if ("component" %in% names(df)) as.character(df$component) else rep(id, n)
  param_vec <- if ("parameter" %in% names(df)) as.character(df$parameter) else as.character(seq_len(n))
  show_comp <- any(grepl("/", comp_vec, fixed = TRUE))
  data_cols <- setdiff(names(df), "component")
  if (show_comp) data_cols <- c("component", data_cols)
  clean <- as.data.frame(lapply(data_cols, function(nm) {
    v <- df[[nm]]
    if (is.logical(v)) { attributes(v) <- NULL; v }
    else if (is.factor(v)) as.character(v)
    else if (is.integer(v)) { attributes(v) <- NULL; v }
    else if (is.numeric(v)) { attributes(v) <- NULL; v }
    else as.character(v)
  }), stringsAsFactors = FALSE, check.names = FALSE, optional = TRUE)
  names(clean) <- data_cols
  rownames(clean) <- NULL

  col_specs <- lapply(data_cols, function(nm) {
    v <- clean[[nm]]
    if (grepl("BF(10|01)$", nm)) {
      is_log <- startsWith(nm, "log_")
      is_01 <- endsWith(nm, "01")
      lbl <- if (is_log) paste0("log(", if (is_01) "BF01" else "BF10", ")") else nm
      return(BayesTools::bt_column_spec(
        nm, lbl, type = "bf",
        bf = list(kind = "inclusion", direction = if (is_01) "01" else "10",
                  scale = if (is_log) "log" else "linear"),
        export_name = nm
      ))
    }
    if (startsWith(nm, "CI_")) {
      p_val <- suppressWarnings(as.numeric(sub("^CI_", "", nm)))
      iv <- if (is.finite(p_val) && p_val >= 0 && p_val <= 1) list(kind = "CI", probability = p_val) else NULL
      return(BayesTools::bt_column_spec(nm, nm, type = "number", interval = iv, export_name = nm))
    }
    tp <- if (nm %in% c("prior_prob", "post_prob")) "prob"
      else if (nm %in% c("n_models", "divergences", "at_max_depth")) "integer"
      else if (nm == "ESS") "ess"
      else if (nm %in% c("R_hat", "Rhat")) "rhat"
      else if (nm == "MCMC_error") "mcse"
      else if (is.logical(v)) "logical"
      else if (is.integer(v)) "integer"
      else if (is.numeric(v)) "number"
      else "string"
    BayesTools::bt_column_spec(nm, nm, type = tp, export_name = nm)
  })

  rows_df <- data.frame(
    id = if (n) paste0(id, ":", seq_len(n)) else character(0),
    component = comp_vec,
    parameter = param_vec,
    label = param_vec,
    role = rep(if (id == "components") "inclusion" else if (id == "models") "model" else "estimate", n),
    stringsAsFactors = FALSE
  )
  BayesTools::bt_table(
    id = id, data = clean, columns = col_specs, rows = rows_df,
    title = title, component = if (n) comp_vec[1L] else id,
    metadata = list(show_row_names = FALSE)
  )
}

.summary_titles <- c(
  components="Components summary:", models="Models overview:", diagnostics="Diagnostics overview:",
  estimates="Model-averaged estimates:", estimates_group="Group estimates:",
  estimates_conditional="Conditional estimates:")

.summary_record <- function(tables, problems=NULL, removed=NULL, call=NULL, title="Robust Bayesian t-test") {
  bt_tbls <- list()
  for (id in names(tables)) {
    ttl <- if (id %in% names(.summary_titles)) .summary_titles[[id]] else paste0("Model ", id, ":")
    bt_tbls[[id]] <- .robtt_bt_table(tables[[id]], id, ttl)
  }
  notes <- character(0)
  if (any(removed > 0)) notes <- c(notes, paste("Excluded observations by group", paste(removed, collapse = " ")))
  prob_ids <- names(problems)[lengths(problems) > 0]
  if (length(prob_ids)) notes <- c(notes, paste0("Sampling warnings in ", paste(prob_ids, collapse = ", "), " - inspect check_RoBTT()."))
  call_txt <- if (!is.null(call)) paste(deparse(call), collapse = "\n") else NULL
  res <- BayesTools::bt_table_set(
    tables = bt_tbls, id = "summary.RoBTT", title = title,
    warnings = as.list(notes),
    metadata = list(call_text = call_txt, problems = problems, removed = removed)
  )
  class(res) <- c("summary.RoBTT", class(res))
  res
}

summary.RoBTT <- function(object, type="ensemble", conditional=FALSE, group_estimates=FALSE,
                          probs=c(.025,.975), logBF=FALSE, BF01=FALSE, short_name=FALSE,
                          remove_spike_0=FALSE, ...) {
  .require_fit(object)
  .no_dots(...)
  for (id in c("conditional","group_estimates","logBF","BF01","short_name","remove_spike_0")) {
    .flag(get(id), id)
  }
  if (is.null(probs)) probs <- numeric()
  if (!is.numeric(probs) || !is.null(dim(probs)) || any(!is.finite(probs) | probs<0 | probs>1) ||
      anyDuplicated(.probability_labels(probs))) .tt_error("Use distinct probabilities between zero and one.")
  choices <- c("ensemble","models","diagnostics","individual")
  if (!is.character(type) || length(type)!=1L || is.na(pmatch(type, choices))) {
    .tt_error("Use 'ensemble', 'models', 'individual' or 'diagnostics' for 'type'.")
  }
  type <- choices[pmatch(type,choices)]
  if (conditional && type!="ensemble") .tt_error("Conditional estimates require 'type = \"ensemble\"'.")
  tables <- list()
  if (type=="models") {
    tables$models <- .model_table(object$plan,object$prior_weight,object$posterior_weight,
                                  object$logml,logBF,BF01,short_name,remove_spike_0)
  } else if (type=="diagnostics") {
    tables$diagnostics <- .diagnostics_table(object)
  } else if (type=="individual") {
    results <- .results(object)
    for (id in names(results)) {
      quantities <- c(names(.components),"mu","sigma2","pooled_sigma",if (group_estimates) .groups)
      draws <- BayesTools::bt_samples(results[[id]]$source,quantities)
      tables[[id]] <- .estimates(draws,probs,paste0("model/",id))
    }
  } else {
    tables$components <- .inclusion_table(object$plan,object$prior_weight,object$posterior_weight,
                                          object$logml,logBF,BF01,only_present=TRUE)
    population <- .population(object)
    present <- tables$components$parameter
    tables$estimates <- if (length(present)) {
      .estimates(BayesTools::bt_samples(population,present),probs,"ensemble")
    } else .empty_estimates(probs)
    if (group_estimates) {
      tables$estimates_group <- .estimates(BayesTools::bt_samples(population,.groups),probs,"group")
    }
    if (conditional) {
      ids <- tables$components$parameter[tables$components$prior_prob>0]
      if (length(ids)) tables$estimates_conditional <- do.call(rbind,lapply(ids,function(id) {
        .estimates(BayesTools::bt_samples(population,id,event=id),probs,paste0("conditional/",id))
      }))
    }
  }
  .summary_record(tables, object$problems, object$observations$removed, call=object$call)
}

`$.summary.RoBTT` <- function(x, name) {
  if (identical(name, "call")) {
    txt <- .subset2(x, "metadata")$call_text
    return(if (is.character(txt) && length(txt) == 1L && nzchar(txt)) tryCatch(str2lang(txt), error = function(e) NULL) else NULL)
  }
  if (name %in% c("problems", "removed")) return(.subset2(x, "metadata")[[name]])
  NextMethod("$")
}

`[[.summary.RoBTT` <- function(x, i, ...) {
  if (...length() == 0L && is.character(i) && length(i) == 1L) {
    if (identical(i, "call")) {
      txt <- .subset2(x, "metadata")$call_text
      return(if (is.character(txt) && length(txt) == 1L && nzchar(txt)) tryCatch(str2lang(txt), error = function(e) NULL) else NULL)
    }
    if (i %in% c("problems", "removed")) return(.subset2(x, "metadata")[[i]])
  }
  NextMethod("[[")
}

as.data.frame.summary.RoBTT <- function(x, row.names=NULL, optional=FALSE, ...) {
  NextMethod("as.data.frame")
}

print.summary.RoBTT <- function(x, digits = NULL, ...) {
  .no_dots(...)
  if (!is.null(digits)) digits <- .number(digits, "digits", 0, integer = TRUE)
  cl <- x$call
  if (!is.null(cl)) {
    cat("Call:\n")
    print(cl)
    cat("\n")
  }
  printer <- utils::getS3method("print", "bt_table_set")
  printer(x, digits = digits, na.print = "")
  invisible(x)
}

.diagnostics_table <- function(fit) {
  results <- .results(fit)
  out <- lapply(names(results), function(id) {
    model <- results[[id]]
    d <- model$diagnostics
    data.frame(component=paste0("diagnostics/",id), d$parameters, divergences=d$divergences,
               at_max_depth=d$depth, logml=model$logml,
               max_mcse_logml=model$bridge_mcse, min_overlap=model$overlap,
               warnings=paste(gsub("[\r\n]+", " ", fit$problems[[id]]), collapse="; "))
  })
  do.call(rbind,out)
}

check_RoBTT <- function(fit) {
  .require_fit(fit)
  probs <- fit$problems
  msgs <- unlist(lapply(seq_along(probs), function(i) {
    if (length(probs[[i]])) sprintf("Model (%d): %s", i, probs[[i]])
  }), use.names=FALSE)
  for (msg in msgs) {
    .tt_warn(msg, "RoBTT_check_warning")
  }
  invisible(if (length(msgs)) msgs else NULL)
}

.is_standard_null_law <- function(model, id) {
  if (id == "nu") return(identical(model$family, "normal"))
  law <- model$laws[[id]]
  target <- if (id == "rho") 0.5 else 0
  !is.null(law) && identical(law$distribution, "point") && identical(law$lower, target)
}

.is_standard_comparison <- function(plan, weights, id) {
  active_idx <- which(weights > 0)
  alt <- active_idx[vapply(plan[active_idx], function(m) m$active[[id]], TRUE)]
  null <- setdiff(active_idx, alt)
  if (!length(alt)) return(FALSE)
  alt_ok <- all(vapply(plan[alt], function(m) !.is_standard_null_law(m, id), TRUE))
  null_ok <- !length(null) || all(vapply(plan[null], .is_standard_null_law, TRUE, id = id))
  alt_ok && null_ok
}

.interpret_bf_phrase <- function(log_bf, target, symbol) {
  if (isTRUE(all.equal(log_bf, 0))) {
    phrase <- sprintf("no evidence for or against %s", target)
  } else {
    strength <- if (abs(log_bf) > log(10)) "strong" else if (abs(log_bf) > log(3)) "moderate" else "weak"
    direction <- if (log_bf > 0) "in favor of" else "against"
    phrase <- sprintf("%s evidence %s %s", strength, direction, target)
  }
  bf <- exp(log_bf)
  value <- if (bf > 0 && is.finite(bf)) BayesTools::bt_format_bf(bf) else sprintf("exp(%.4g)", log_bf)
  sprintf("%s, %s = %s", phrase, symbol, value)
}

interpret.RoBTT <- function(object, ...) {
  .require_fit(object)
  .no_dots(...)
  tab <- summary(object, conditional=TRUE, logBF=TRUE, probs=c(.025, .975))
  if (!nrow(tab$components)) {
    return("Robust Bayesian t-test contains no tested alternative hypotheses.")
  }
  labels <- c(delta="the effect", rho="the heterogeneity", nu="the outliers")
  symbols <- c(delta="BF_10", rho="BF^rho", nu="BF^nu")
  sentences <- vapply(seq_len(nrow(tab$components)), function(i) {
    id <- tab$components$parameter[i]
    log_bf <- tab$components$log_BF10[i]
    standard <- .is_standard_comparison(object$plan, object$prior_weight, id)
    target <- if (standard) labels[[id]] else sprintf("the declared alternative hypothesis for %s relative to the declared null", id)
    symbol <- if (standard) symbols[[id]] else "BF_10"
    est_row <- tab$estimates[tab$estimates$parameter == id, , drop=FALSE]
    use_cond <- identical(id, "nu") && (!nrow(est_row) || !is.finite(est_row$Mean[1L]))
    row <- if (use_cond) {
      cond <- tab$estimates_conditional
      if (is.null(cond)) est_row[0L, , drop=FALSE] else cond[cond$parameter == id, , drop=FALSE]
    } else est_row
    kind <- if (use_cond) "conditional" else "model-averaged"
    est_part <- if (nrow(row) && is.finite(row$Mean[1L])) {
      sprintf(
        "with mean %s estimate %s = %s, 95%% CI [%s, %s]",
        kind, id,
        format(round(row$Mean[1L], 3L), nsmall=3L, trim=TRUE),
        format(round(row[["CI_0.025"]][1L], 3L), nsmall=3L, trim=TRUE),
        format(round(row[["CI_0.975"]][1L], 3L), nsmall=3L, trim=TRUE)
      )
    } else NULL
    lead <- if (is.finite(log_bf)) {
      sprintf("Robust Bayesian t-test found %s", .interpret_bf_phrase(log_bf, target, symbol))
    } else {
      sprintf("Robust Bayesian t-test did not test %s (no competing null hypothesis)", target)
    }
    if (!is.null(est_part)) sprintf("%s, %s.", lead, est_part) else paste0(lead, ".")
  }, "")
  paste(sentences, collapse=" ")
}
