# Model averaging uses one population. All coordinates of a resampled
# occurrence come from the same model, chain and iteration.
# Return the population used by `tt_samples()`.
.population <- function(object) {
  .require_fit(object)
  object$population
}

# Validate the event names defined at `tt_samples()`.
.conditions <- function(event) {
  if (is.null(event)) return(NULL)
  .choice(event, c(names(.components),"student","normal"), "event")
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Project a joint posterior population
#'
#' `summary.RoBTT()`, `coef.RoBTT()`, `predict.RoBTT()` and posterior
#' panels use the population constructed by `.assemble()`.
#'
#' @section Model and estimand of posterior rows:
#' For component posterior probabilities \eqn{p_m}, draw counts
#' \eqn{D_m} and joint values \eqn{X_{mi}}, the empirical law on
#' an event \eqn{E} of positive mass assigns row \eqn{(m,i)} weight
#' \deqn{a_{mi}=\frac{\mathbf{1}_{m\in E}p_m}{D_m\sum_{k\in E}p_k}.}
#' The event includes all models by default. A parameter name selects
#' its declared alternative. A family name selects that likelihood.
#'
#' @section Derivation:
#' 1. Divide the model probability equally among its rows. Restrict
#'    to the event and divide by its total mass as above.
#' 2. `BayesTools::bt_samples()` receives the saved `population`,
#'    `quantities`, validated `event`, `n` and `seed`. A NULL count
#'    keeps the weighted population. A count requests a resample
#'    with the same allocation for every column.
#'
#' @section What must not change:
#' Condition before resampling. Every occurrence includes the same
#' source model, chain and iteration for both groups. Normal rows
#' report \eqn{\nu=\infty}.
#'
#' @section Decisions:
#' None recorded
#' @section Checks:
#' `tests/testthat/test-ensemble.R` and `tests/testthat/test-review.R`
#' @param object Current fit.
#' @param quantities Coordinates to retain, by default all reported coordinates.
#' @param event Optional alternative or family.
#' @param n,seed Optional resample size and seed.
#' @return A joint posterior projection.
#' @name tt_samples
#' @noRd
NULL

#' Joint posterior draws and predictions
#'
#' Select weighted draws from a [RoBTT()] fit or resample whole rows.
#' Both groups and all selected quantities in a row come from the same
#' model, chain and iteration. `coef()` computes model-averaged means.
#'
#' @order 1
#' @param object A current [RoBTT()] fit.
#' @param quantities Distinct names of quantities to extract. By default
#'   return all ten. The tested parameters are `delta`, `rho` and `nu`.
#'   The midpoint, reference variance and pooled SD are `mu`, `sigma2`
#'   and `pooled_sigma`. The group means and SDs are `"mu[1]"`, `"mu[2]"`,
#'   `"sigma[1]"` and `"sigma[2]"`.
#' @param event A declared alternative (`"delta"`, `"rho"` or `"nu"`) or
#'   sampling family (`"normal"` or `"student"`). The default uses the full
#'   ensemble. An alternative can include a point mass. For example,
#'   `"nu"` selects the declared alternative for tail behavior, whereas
#'   `"student"` selects every Student model in either hypothesis role.
#'   A declared event with zero mass raises `bt_empty_event`.
#' @param n Positive integer number of rows to resample. For `tt_samples()`,
#'   `NULL` returns the complete weighted population after any conditioning.
#' @param seed Optional nonnegative integer for resampling or prediction.
#'   Supply `n` when setting a seed in `tt_samples()`. A supplied seed
#'   leaves the session's random number state unchanged.
#' @param ... No extra arguments are accepted. Name the prediction arguments.
#'
#' @details The means and SDs describe the populations before truncation.
#' The pooled SD uses retained sample sizes to weight the group variances.
#' `delta` is the group-two minus group-one mean difference in pooled SDs,
#' `rho` is group one's fraction of total precision and `nu` is the actual
#' degrees of freedom. Normal models report `nu = Inf`.
#'
#' Each selected model's posterior probability, renormalized over the
#' selection, is shared equally among its retained draws. Use the full
#' population and its weights for inference. With `n` specified, rows are
#' sampled with replacement using those probabilities and the returned
#' rows have equal weight. If exponentiating a row's log weight gives zero,
#' resampling warns with `BayesTools_sampling_resolution` and uses the
#' representable masses.
#'
#' [BayesTools::bt_sample_info()] gives the `model` number, `chain`,
#' `iteration`, row index within the model (`source`), output row number
#' (`occurrence`) and normalized `log_weight`. Its `log_event_mass` and
#' `log_model_mass` attributes give the log probability of the event and
#' the conditional model log probabilities before resampling. The other
#' attributes are `generation` and `resampled`.
#' @return `tt_samples()` returns a `bt_samples` object. Use `as.matrix()`
#'   to extract its values. `coef()` returns a named numeric vector of
#'   posterior means for `delta` and `rho`, including fixed values.
#' @seealso [summary.RoBTT()], [prepare_tt_plot()].
tt_samples <- function(object, quantities=NULL, event=NULL, n=NULL, seed=NULL) {
  .require_fit(object)
  if (is.null(quantities)) quantities <- .quantities
  BayesTools::bt_samples(.population(object), quantities=quantities,
                         event=.conditions(event), n=n, seed=seed)
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Posterior means of effect and precision share
#'
#' Report two coefficients for `print.RoBTT()`.
#'
#' @section Model and estimand of the coefficients:
#' Report the full ensemble posterior mean of \eqn{X=(\delta,\rho)}.
#'
#' @section Derivation:
#' Summing \eqn{\sum_{mi}a_{mi}X_{mi}} with the weights of `tt_samples()`
#' gives the `mean` column of `BayesTools::bt_summary()` for these
#' two coordinates with no requested quantiles.
#'
#' @section Decisions:
#' None recorded
#' @section Checks:
#' `tests/testthat/test-ensemble.R`
#' @param object Current fit.
#' @param ... Unused.
#' @return Named posterior means.
#' @name coef.RoBTT
#' @noRd
NULL

#' @rdname tt_samples
#' @method coef RoBTT
#' @order 2
coef.RoBTT <- function(object, ...) {
  .no_dots(...)
  table <- BayesTools::bt_summary(tt_samples(object, c("delta","rho")), numeric())
  stats::setNames(table$mean,table$parameter)
}

#' Print a fitted RoBTT object
#'
#' Display the original fitting call and model-averaged posterior means
#' of `delta` and `rho`. After [update.RoBTT()] the coefficients reflect
#' the updated fit and the displayed call remains the original one.
#'
#' @method print RoBTT
#' @param x A current [RoBTT()] fit.
#' @param ... Further arguments passed to `print()` for the coefficients.
#' @return `x`, invisibly.
#' @seealso [coef.RoBTT()], [summary.RoBTT()].
print.RoBTT <- function(x, ...) {
  .require_fit(x)
  cat("Robust Bayesian t-test\n")
  print(x$call)
  print(stats::coef(x), ...)
  invisible(x)
}

# Log sum of exponentials used by `.bayes_factor()`.
.logsum <- function(x) {
  if (!length(x) || !any(is.finite(x))) return(-Inf)
  peak <- max(x)
  peak + log(sum(exp(x-peak)))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Evidence for a set of models against its complement
#'
#' `.inclusion_table()` compares declared roles. `.model_table()`
#' compares a single model with all the others.
#'
#' @section Model and estimand of the Bayes factor:
#' For model prior probabilities \eqn{w_m} and evidences \eqn{Z_m}
#' from `.assemble()`, let \eqn{A} be the models selected by `active`.
#' The Bayes factor is the ratio of posterior to prior odds
#' \deqn{B_{10}=\frac{P(A\mid y)/P(A^c\mid y)}{P(A)/P(A^c)}.}
#'
#' @section Derivation:
#' 1. Substitute \eqn{P(m\mid y)\propto w_m Z_m}. The common
#'    denominator cancels, leaving a ratio of conditional evidences
#'    \deqn{B_{10}=\frac{Z(A)}{Z(A^c)},\qquad Z(S)=\frac{\sum_{m\in S} w_m Z_m}{\sum_{m\in S}w_m}.}
#' 2. For `mass` equal to \eqn{\log w_m}, `marginal` subtracts the
#'    log sum of prior masses from that for `mass + logml`.
#'    `.logsum()` uses \eqn{b+\log\sum_i\exp(x_i-b)} with `peak`
#'    \eqn{b=\max_i x_i}, returning minus infinity for zero total.
#' 3. `contrast` is the difference of these log evidences.
#'    Negate for `BF01` and exponentiate unless `logBF` is requested.
#'
#' @section What must not change:
#' Preserve relative prior weights within each side. Return NA if
#' either side has zero prior probability.
#'
#' @section Decisions:
#' None recorded
#' @section Checks:
#' `tests/testthat/test-maths.R` and `tests/testthat/test-ensemble.R`
#' @param active Logical membership in the numerator hypothesis.
#' @param weights,logml Prior probabilities and log evidences.
#' @param logBF,BF01 Log scale and reverse direction flags.
#' @return One Bayes factor on the requested scale.
#' @noRd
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Inclusion probabilities and counts
#'
#' `check_setup()` reports prior probabilities. `summary.RoBTT()`
#' adds posterior probabilities and Bayes factors.
#'
#' @section Model and estimand of hypothesis inclusion:
#' For each tested parameter let \eqn{A} contain the models declaring
#' its alternative. With prior and posterior probabilities \eqn{w_m,p_m}
#' the inclusion probabilities are
#' \deqn{P(A)=\sum_{m\in A}w_m,\qquad P(A\mid y)=\sum_{m\in A}p_m.}
#' The implementation counts every model in \eqn{A}, including those
#' with zero prior weight. The public help of
#' `summary.RoBTT()` describes its table columns.
#'
#' @section Derivation:
#' 1. Sum the role flags in `active` for the count. `only_present` keeps
#'    axes with at least one positive prior weight in the alternative.
#' 2. Sum `weights` and, if fitted, `posterior` over that mask. Use
#'    `.bayes_factor()` on the same partition. `.model_table()` uses
#'    singleton masks and the individual probabilities instead.
#'
#' @section What must not change:
#' Membership is by declaration even for a point alternative or a
#' continuous null. Filtering displayed axes leaves the weights intact.
#'
#' @section Decisions:
#' None recorded
#' @section Checks:
#' `tests/testthat/test-ensemble.R` and `tests/testthat/test-compatibility.R`
#' @param plan,weights Ordered models and prior probabilities.
#' @param posterior,logml Optional posterior probabilities and log evidences.
#' @param logBF,BF01 Bayes factor scale and direction flags.
#' @param only_present Restrict rows to alternatives with positive prior mass.
#' @return One row per selected hypothesis.
#' @noRd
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

# Singleton comparisons use `.bayes_factor()` as described at `.inclusion_table()`.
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

# Prior projections of `.plan()` use `.inclusion_table()` and `.model_table()`.
#' Inspect the models implied by the priors
#'
#' Check the hypotheses and prior model probabilities before fitting
#' [RoBTT()]. A positive truncation distance selects the truncated defaults
#' without computing sample-specific limits. A finite endpoint has the same
#' effect. Two unrestricted windows use the ordinary defaults.
#'
#' @inheritParams RoBTT
#' @param models Include a table of individual models with their likelihood families,
#'   priors and prior probabilities. The null precedes the alternative, with
#'   `nu` varying fastest, then `rho`, then `delta`. Student prior labels
#'   refer to degrees of freedom minus two.
#' @param silent Suppress printing the tables. Prior warnings still apply.
#' @details Each model receives a prior probability proportional to the
#' product of its three hypothesis weights. Use `NULL` to omit a hypothesis,
#' keeping at least one per parameter. The check uses no observations and
#' cannot assess exclusions, repeated values or compatibility with supplied
#' summary statistics.
#' @return A `summary.RoBTT` table set, invisibly. Its `components` table
#'   reports `parameter`, `hypothesis`, the number of models declaring the
#'   alternative (`n_models`) and their total prior probability (`prior_prob`).
#'   All three rows appear, including zero counts. With `models = TRUE`,
#'   `models` gives the model ID in `parameter`, the `family`, `prior_prob`
#'   and prior labels for `mu`, `sigma2`, `delta`, `rho` and `nu`.
#'   Labels are rounded and can coincide for distinct priors.
#' @seealso [prior()], [prior_none()], [summary.RoBTT()].
#' @examples
#' check_setup(models = TRUE)
#' check_setup(prior_nu = NULL, prior_rho = NULL)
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Weighted posterior moments and quantiles
#'
#' `summary.RoBTT()` uses the same estimators for all population selections.
#'
#' @section Model and estimand of posterior estimates:
#' For any reported coordinate with values \eqn{x_i} and normalized
#' row masses \eqn{a_i} from `tt_samples()`, the empirical posterior gives
#' \deqn{\bar x=\sum_i a_i x_i,\quad s=\sqrt{\sum_i a_i(x_i-\bar x)^2},\quad F(t)=\sum_{i:x_i\le t}a_i.}
#' For \eqn{0<p\le1} report \eqn{Q(p)=\inf\{t:F(t)\ge p\}},
#' with \eqn{Q(0)} the smallest supported value. Positive Normal
#' mass gives an infinite mean of \eqn{\nu} and an undefined SD.
#'
#' @section Derivation:
#' 1. Prepend the median probability to `probs` and remove duplicates.
#'    Pass `samples` and `requested` to `BayesTools::bt_summary()`
#'    for population moments and inverse empirical CDF values.
#' 2. Take the first quantile as `Median`. Match each requested
#'    probability numerically to restore its original position.
#'
#' @section What must not change:
#' Use the complete weighted sample, including atoms. Quantiles of a
#' mixture generally differ from averages of component quantiles.
#'
#' @section Decisions:
#' None recorded
#' @section Checks:
#' `tests/testthat/test-review.R` and `tests/testthat/test-ensemble.R`
#' @param samples Weighted posterior projection.
#' @param probs Quantile probabilities.
#' @param component Row label.
#' @return Means, SDs, medians and requested quantiles.
#' @noRd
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
  components="Components summary", models="Models overview", diagnostics="Diagnostics overview",
  estimates="Model-averaged estimates", estimates_group="Group estimates",
  estimates_conditional="Conditional estimates")

.summary_record <- function(tables, problems=NULL, removed=NULL, call=NULL, title="Robust Bayesian t-test") {
  bt_tbls <- list()
  for (id in names(tables)) {
    ttl <- if (id %in% names(.summary_titles)) .summary_titles[[id]] else paste0("Model ", id)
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Select populations for posterior inference
#'
#' Supply model, hypothesis, parameter or diagnostic tables.
#'
#' @section Model and estimand of conditional summaries:
#' For the joint two-group ensemble write \eqn{F_m} for the posterior
#' CDF of a quantity in model \eqn{m}. On the selected models \eqn{E}
#' the posterior CDF is
#' \deqn{F_E(t)=\frac{\sum_{m\in E}p_m F_m(t)}{\sum_{m\in E}p_m}.}
#' The ensemble uses all models, including nulls. A conditional row
#' uses the alternative of that parameter. Individual summaries
#' describe a component fit in isolation, even if later given zero weight.
#'
#' @section Derivation:
#' 1. `.inclusion_table()` identifies the present alternatives. For
#'    these coordinates and optional group means and SDs, pass the
#'    full population to `BayesTools::bt_samples()`.
#' 2. For a conditional row pass `id` as both quantity and event.
#'    For an individual model pass its own `source` and requested
#'    coordinates. Send each projection and `probs` to `.estimates()`.
#' 3. Model comparisons use `.bayes_factor()`. Diagnostic tables
#'    reproduce stored parameter and bridge diagnostics.
#'
#' @section What must not change:
#' Group estimates use the untruncated means and SDs inferred from
#' the retained data. Conditional estimates leave group rows unchanged.
#'
#' @section Decisions:
#' None recorded
#' @section Checks:
#' `tests/testthat/test-ensemble.R` and `tests/testthat/test-compatibility.R`
#' @param object Current fit.
#' @param type Table selection.
#' @param conditional,group_estimates Include alternative or group summaries.
#' @param probs Quantile probabilities.
#' @param logBF,BF01 Bayes factor scale and direction flags.
#' @param short_name,remove_spike_0 Label options.
#' @param ... Unused.
#' @return A set of summary tables.
#' @name summary.RoBTT
#' @noRd
NULL

#' Summarize a fitted RoBTT ensemble
#'
#' Summarize evidence and posterior estimates across the ensemble or
#' inspect individual models and their sampling diagnostics.
#'
#' @method summary RoBTT
#' @order 1
#' @param object A current [RoBTT()] fit.
#' @param type Summary to produce. Unique prefixes are accepted.
#'
#'   * `"ensemble"` gives inclusion probabilities, inclusion Bayes factors
#'     and model-averaged estimates for parameters whose alternative has
#'     positive prior probability.
#'   * `"models"` gives each model's family, priors, prior and posterior
#'     probabilities, log marginal likelihood and Bayes factor. Student
#'     prior labels describe `nu - 2`. Estimates and draws report `nu`.
#'   * `"individual"` gives estimates of `delta`, `rho`, `nu`, `mu`, `sigma2`
#'     and `pooled_sigma` within each model, including fixed values and
#'     models assigned zero weight by [update.RoBTT()].
#'   * `"diagnostics"` reports bulk and tail effective sample sizes, R-hat,
#'     Monte Carlo standard error of the mean and sample SD by model and
#'     nonfixed parameter, including derived quantities.
#'     Each row also reports divergences, transitions at the tree depth
#'     limit, log marginal likelihood, maximum bridge Monte Carlo standard
#'     error, minimum overlap and warnings for that model.
#'
#' @param conditional For `"ensemble"` only, add estimates for each parameter
#'   conditional on its own alternative, even if the alternative fixes it.
#' @param group_estimates Include both population means and SDs before
#'   truncation, in observation units. The `"ensemble"` table averages
#'   across the full ensemble even with `conditional = TRUE`. For
#'   `"individual"` the estimates belong to the respective model.
#' @param probs Quantile probabilities from 0 to 1 with distinct labels
#'   when formatted to 15 significant digits. The default gives a central
#'   95% credible interval. Set to `NULL` to report only the mean, SD and
#'   median in estimate tables.
#' @param logBF Report natural logarithms of Bayes factors.
#' @param BF01 Reverse the comparison to favor the null or the remaining
#'   models, respectively.
#' @param short_name Use family labels for priors in the `"models"` table.
#' @param remove_spike_0 Leave labels for point priors at zero blank in
#'   the `"models"` table. This does not remove any models.
#' @param x A `summary.RoBTT` object.
#' @param name,i Exact field or table name. A numeric index in `[[` selects
#'   a table by position. Use `call`, `problems` or `removed` for the
#'   original fitting call, issues by model or exclusion counts by group.
#'   These fields are `NULL` for [check_setup()].
#' @param row.names Optional row names for the combined data frame.
#' @param optional Accepted for compatibility with `as.data.frame()`.
#' @param ... `summary()` accepts no extra arguments. Use `[[` with a single
#'   index to extract a table or field. The data frame method also accepts
#'   `stringsAsFactors` for compatibility. Character columns remain character.
#'
#' @details Ensemble estimates use all retained draws, with each model's
#' posterior probability divided equally among its draws. Conditional
#' estimates renormalize these probabilities separately for each alternative.
#' The estimates include point masses. Positive Normal model mass implies
#' an infinite posterior mean and undefined SD (`NaN`) for `nu`. Quantiles
#' can also be infinite. Without truncation the default hypotheses give a
#' Student-only estimate of `nu` with `conditional = TRUE`. With truncation
#' the default ensemble contains only Normal models, and the row of `nu` is
#' omitted. See [tt_samples()] for the scales of all ten quantities.
#'
#' An inclusion Bayes factor compares the declared alternative with the
#' declared null. A model Bayes factor compares one model with all the
#' others, preserving their relative prior weights. A comparison with
#' zero prior probability on either side gives `NA`. In both comparisons
#' `BF10` is the posterior odds divided by the prior odds for the first
#' side against the second. The other possible column names are `BF01`,
#' `log_BF10` and `log_BF01`.
#'
#' @section Table columns:
#' * `components` gives `parameter`, `hypothesis`, `n_models`, `prior_prob`,
#'   `post_prob` and the Bayes factor. The count includes all fitted models
#'   declaring the alternative, even those subsequently given zero weight.
#'   The probabilities sum the corresponding model probabilities.
#' * `models` adds `post_prob`, the natural log marginal likelihood (`logml`)
#'   and the model Bayes factor to the model columns of [check_setup()].
#'   The prior labels are rounded. Inspect `object$plan` for exact values.
#' * Estimate tables give `parameter`, `Mean`, `SD`, `Median` and one
#'   quantile column per requested probability in the supplied order,
#'   for example `CI_0.025`. `SD` describes posterior uncertainty in
#'   that parameter. A row for `sigma[1]` thus summarizes the population
#'   SD of group one.
#' * `diagnostics` gives `parameter`, `ESS`, `tail_ESS`, `R_hat`, `MCSE`
#'   and `SD`. The model totals `divergences` and `at_max_depth`, `logml`,
#'   the largest log marginal likelihood standard error (`max_mcse_logml`)
#'   and smallest overlap (`min_overlap`) across bridge repetitions, and
#'   `warnings` repeat on every row of that model.
#' * Conditional, individual and diagnostic tables include `component`
#'   to identify the alternative or model, for example `conditional/rho`,
#'   `model/M1` or `diagnostics/M1`.
#'
#' @return `summary()` returns a `summary.RoBTT` object inheriting from
#'   `bt_table_set`. Its `tables` list contains `bt_table` objects with
#'   full-precision numeric results. Depending on `type`, extract `components`
#'   and `estimates`, `models`, individual tables (`M1`, `M2`, etc.) or `diagnostics`.
#'   The optional ensemble tables are `estimates_group` and
#'   `estimates_conditional`. If no alternative has positive prior probability,
#'   `components` and `estimates` have no rows and there is no conditional
#'   table. The extraction methods return the selected field. `as.data.frame()`
#'   stacks the tables, with `component` and `parameter` first and `NA` for
#'   columns absent from a row's table.
#' @seealso [print.summary.RoBTT()], [check_RoBTT()], [interpret()],
#'   [tt_samples()], [diagnostics()].
#' @examples
#' \dontrun{
#' # A short illustrative fit treating the two columns as independent groups
#' data("fertilization", package = "RoBTT")
#' fit <- RoBTT(
#'   x1 = fertilization$Self,
#'   x2 = fertilization$Crossed,
#'   prior_delta = prior("cauchy", list(0, 1 / sqrt(2))),
#'   prior_rho = prior("beta", list(3, 3)),
#'   seed = 1, chains = 1, warmup = 1000, iter = 2000,
#'   control = set_control(adapt_delta = 0.95)
#' )
#' summary(fit)
#' summary(fit, conditional = TRUE)
#' summary(fit, group_estimates = TRUE)
#' summary(fit, type = "models")
#' summary(fit, type = "diagnostics")
#' summary(fit, type = "individual")
#' }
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

#' @rdname summary.RoBTT
#' @method $ summary.RoBTT
#' @order 2
`$.summary.RoBTT` <- function(x, name) {
  if (identical(name, "call")) {
    txt <- .subset2(x, "metadata")$call_text
    return(if (is.character(txt) && length(txt) == 1L && nzchar(txt)) tryCatch(str2lang(txt), error = function(e) NULL) else NULL)
  }
  if (name %in% c("problems", "removed")) return(.subset2(x, "metadata")[[name]])
  NextMethod("$")
}

#' @rdname summary.RoBTT
#' @method [[ summary.RoBTT
#' @order 3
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

#' @rdname summary.RoBTT
#' @method as.data.frame summary.RoBTT
#' @order 4
as.data.frame.summary.RoBTT <- function(x, row.names=NULL, optional=FALSE, ...) {
  NextMethod("as.data.frame")
}

#' Print a RoBTT summary
#'
#' Print the original fitting call when available, the summary tables
#' and any notes about exclusions or sampling warnings. Missing values
#' print as dashes. A table with no rows or notes is skipped.
#'
#' @method print summary.RoBTT
#' @param x A result of [summary.RoBTT()] or [check_setup()].
#' @param digits Nonnegative integer passed to the table printer or
#'   `NULL` to use its defaults.
#' @param ... No extra arguments are accepted.
#' @return `x`, invisibly.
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
  printer(x, digits = digits, na.print = "-")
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

#' Inspect sampling warnings in a RoBTT fit
#'
#' Issue each recorded message as a `RoBTT_check_warning` with the model
#' number. Use `summary(fit, type = "diagnostics")` for the full table of
#' parameter diagnostics. This function reads the messages stored in
#' the fit. Use [update.RoBTT()] to change the convergence checks.
#'
#' @param fit A current [RoBTT()] fit.
#' @return A character vector of messages or `NULL` when there are none,
#'   returned invisibly.
#' @seealso [diagnostics()], [set_convergence_checks()], [update.RoBTT()].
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

# MODEL AND ESTIMAND: ask the maintainer before changing them.
# Record the decision in BayesToolsVerse (.agents/decisions/).
#' Interpret inclusion evidence and posterior estimates
#'
#' Summarize the comparisons returned by `summary.RoBTT()`.
#'
#' @section Model and estimand of the reported comparison:
#' For each alternative with positive prior mass, interpret the inclusion
#' log Bayes factor \eqn{b=\log B_{10}} and report a posterior mean and
#' central 95% credible interval when available.
#'
#' @section Derivation:
#' 1. Among positive-weight models, `.is_standard_comparison()` uses
#'    the usual labels only if every null and no alternative has the
#'    reference law (a point at \eqn{\delta=0} or \eqn{\rho=1/2}, or
#'    Normal errors). Otherwise name the declared roles.
#' 2. Without a competing null, report no test. For finite \eqn{b},
#'    `.interpret_bf_phrase()` treats numerical zero as no evidence.
#'    The sign gives direction. Evidence is strong for \eqn{|b|>\log 10},
#'    moderate for \eqn{\log 3<|b|\le\log 10} and weak otherwise.
#' 3. Use the ensemble mean and quantiles at 0.025 and 0.975. If the
#'    mean of \eqn{\nu} is unavailable or infinite, use its alternative
#'    row instead. Omit estimates whose selected mean is nonfinite.
#'
#' @section What must not change:
#' Select the mean and both interval limits from the same population.
#'
#' @section Decisions:
#' None recorded
#' @section Checks:
#' `tests/testthat/test-compatibility.R` and `tests/testthat/test-ensemble.R`
#' @name interpret.RoBTT
#' @noRd
NULL

#' Interpret the results of a RoBTT ensemble
#'
#' Describe the evidence and estimates for the alternatives with positive
#' prior probability. For nonstandard comparisons the text refers to the
#' declared hypotheses. A missing competing null is identified explicitly.
#'
#' @name interpret
#' @aliases interpret
#' @method interpret RoBTT
#' @param object A current [RoBTT()] fit.
#' @param ... No extra arguments are accepted.
#' @details The text reports inclusion Bayes factors and model-averaged
#' posterior means with central 95% credible intervals. When the mean of
#' `nu` is infinite, the text uses the estimate conditional on the declared
#' `nu` alternative. It omits the estimate if that mean is also nonfinite.
#' Without truncation the default comparison for outliers is Student versus
#' Normal. With truncation there is no default comparison for outliers. The
#' text does not identify individual outliers.
#'
#' The larger of the Bayes factor and its reciprocal determines the
#' description of the evidence. Values above 10 give strong evidence,
#' those above 3 through 10 give moderate evidence and smaller departures
#' from one give weak evidence. A log Bayes factor numerically equal to
#' zero gives no evidence in either direction.
#' @return One character string. If the ensemble has no tested alternatives,
#'   the string says so.
#' @seealso [summary.RoBTT()].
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
