# Every plot is a BayesTools plot specification, or a collection with one per
# panel. Both hold plain data, so drawing needs neither the fit nor a sampler.
.axis_titles <- c(delta="delta", rho="rho", nu="nu", mu="mu", sigma2="sigma^2", pooled_sigma="sigma")

.axis_title <- function(id) {
  text <- if (id %in% names(.axis_titles)) .axis_titles[[id]] else id
  list(text=text, format="plotmath")
}

# The prior of the degrees of freedom applies to nu - 2.
# Shift from the prior scale as derived at `.prior_density()`.
.law_shift <- function(id) if (id=="nu") 2 else 0

# Supply reflection limits for `.parameter_panel()` and `.diagnostic_panels()`.
.quantity_support <- function(id, law) {
  if (id %in% names(.components)) return(c(law$lower,law$upper) + .law_shift(id))
  if (id %in% c("pooled_sigma","sigma2","sigma[1]","sigma[2]")) c(0,Inf) else c(-Inf,Inf)
}

# Continuous component estimate defined at `.parameter_panel()`.
.kernel_density <- function(x, grid, support) {
  if (length(x)<2L || !is.finite(stats::sd(x)) || stats::sd(x)==0) {
    .tt_error("A continuous posterior density is unavailable for a constant chain.", "RoBTT_diagnostic_error")
  }
  BayesTools::bt_reflect_kde(x, grid, support)
}

# Sum coincident atoms as defined at `.parameter_panel()`.
.point_masses <- function(x, mass) {
  at <- unique(x)
  data.frame(x=at, mass=vapply(at,function(v) sum(mass[x==v]),0))
}

# A display window for the draws and a grid that also covers a wider axis.
# Continuous display range and grid used by `.parameter_panel()` and `.diagnostic_panels()`.
.display_grid <- function(x, weights, support) {
  window <- BayesTools::bt_distribution_range(draws=x, weights=weights, support=support)
  pad <- diff(window$limits)*c(-.5,.5)
  ends <- pmin(pmax(window$limits+pad, support[1L]), support[2L])
  list(window=window$limits, quantiles=unname(window$quantiles), x=seq(ends[1L],ends[2L],length.out=512L))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Mixtures of densities and point masses
#'
#' `prepare_tt_plot()` requests the posterior and optionally the prior
#' of a reported quantity on the selected scale.
#'
#' @section Model and estimand of a distribution panel:
#' For the full ensemble or the alternative of `id`, let \eqn{E}
#' be the selected models. Write \eqn{b_m} for the model probabilities
#' under the prior or posterior, \eqn{C} for models with a continuous
#' quantity and \eqn{x_m} for the fixed values in other models.
#' The displayed density and atom probabilities are
#' \deqn{a_m=\frac{b_m}{\sum_{k\in E}b_k},\quad f(x)=\sum_{m\in E\cap C}a_m f_m(x),\quad P(X=x)=\sum_{m\in E\setminus C}a_m\mathbf{1}_{x_m=x}.}
#' For the log SD ratio apply the transformation in `rho2logsdr`
#' to the random variable before estimating the density.
#'
#' @section Derivation:
#' 1. `tt_samples()` selects the rows. `BayesTools::bt_sample_info()`
#'    supplies their model indices and conditional log model masses.
#'    Exponentiate these for `mass` under the posterior. Normalize
#'    `prior_weight` separately over the same models for the prior.
#' 2. `BayesTools::bt_sample_masks()` identifies atoms. For continuous
#'    rows send values, posterior model mass divided by row count
#'    and overall support to `BayesTools::bt_distribution_range()`.
#'    `.display_grid()` extends its window half a width on each side,
#'    clips to support and uses 512 equally spaced points.
#' 3. For each continuous model `.kernel_density()` passes its draws,
#'    grid and reflection limits to `BayesTools::bt_reflect_kde()`.
#'    `.quantity_support()` uses shifted law limits for tested
#'    parameters, nonnegative ranges for SDs and variance, and the
#'    real line for locations and log ratios. `.prior_density()`
#'    evaluates the analytical overlay. Multiply each curve by
#'    its corresponding mass and sum pointwise.
#' 4. `.point_masses()` sums weights at equal positions. Normal
#'    models have \eqn{\nu=\infty}, represented by a separate tick.
#'    Send the lines and spikes to `BayesTools::bt_plot_spec()`.
#'
#' @section What must not change:
#' Keep the continuous mass on its original probability scale.
#' Do not smooth atoms or use the display position of infinity in
#' posterior calculations.
#'
#' @section Decisions:
#' None recorded
#' @section Checks:
#' `tests/testthat/test-plots.R` and `tests/testthat/test-review.R`
#' @param object Current fit.
#' @param id Quantity to display.
#' @param transform Display the log SD ratio.
#' @param conditional Restrict to the declared alternative.
#' @param prior Include the corresponding prior.
#' @return A detached distribution panel.
#' @noRd
.parameter_panel <- function(object, id, transform, conditional, prior) {
  .choice(id, .quantities, "parameter")
  if (transform && id!="rho") .tt_error("Use 'transform_rho' only with 'rho'.")
  if (conditional && !id %in% names(.components)) .tt_error("Only tested parameters have inclusion events.")
  if (prior && !id %in% names(.components)) .tt_error("Prior overlays are available for 'delta', 'rho' and 'nu'.")
  population <- tt_samples(object,id,event=if (conditional) id)
  info <- BayesTools::bt_sample_info(population)
  log_mass <- attr(info,"log_model_mass")
  values <- as.matrix(population)[,1L]
  if (transform) values <- rho2logsdr$fun(values)
  fixed <- BayesTools::bt_sample_masks(population)$atom[,1L]
  models <- which(is.finite(log_mass))
  mass <- list(posterior=exp(log_mass[models]), prior=object$prior_weight[models]/sum(object$prior_weight[models]))
  rows <- lapply(models, function(m) which(info$model==m))
  laws <- lapply(object$plan[models], function(m) m$laws[[id]])
  point <- vapply(rows, function(i) all(fixed[i]), NA)
  location <- vapply(rows[point], function(i) {
    if (any(values[i]!=values[i[1L]])) .tt_error("The declared point has inconsistent values.", "RoBTT_draw_error")
    values[i[1L]]
  }, 0)
  roles <- c(if (prior) "prior", "posterior")
  axis <- list(title=if (transform) "log(Standard deviation ratio)" else .axis_title(id))
  layers <- list()
  if (any(!point)) {
    supports <- lapply(laws[!point], function(law) if (transform) c(-Inf,Inf) else .quantity_support(id,law))
    support <- c(min(vapply(supports,"[[",0,1L)), max(vapply(supports,"[[",0,2L)))
    free <- unlist(rows[!point])
    grid <- .display_grid(values[free], rep(mass$posterior[!point]/lengths(rows[!point]),lengths(rows[!point])), support)
    curves <- list(
      posterior=Map(function(i, bounds) .kernel_density(values[i],grid$x,bounds), rows[!point], supports),
      prior=if (prior) lapply(laws[!point], .prior_density, id=id, x=grid$x, transform=transform))
    layers <- lapply(roles, function(role) {
      y <- Reduce(`+`, Map(`*`, curves[[role]], mass[[role]][!point]))
      list(type="line", role=role, group=id, data=data.frame(x=grid$x,y=y), support=support,
           quantiles=if (role=="posterior") grid$quantiles)
    })
  }
  if (any(point)) {
    at <- location
    if (any(is.infinite(at))) {
      # The Normal limit is an infinite nu. Draw it beyond the finite axis.
      finite <- if (length(layers)) pretty(grid$window,n=4L) else c(2,10)
      edge <- max(finite)
      layers <- lapply(layers, function(layer) {
        layer$data <- layer$data[layer$data$x<=edge,]
        layer
      })
      at[is.infinite(at)] <- edge + .12*diff(range(finite))
      axis <- c(axis, list(limits=c(min(finite),max(at)), fixed_ticks=c(finite,max(at)),
                           fixed_labels=c(format(finite,trim=TRUE),"Inf")))
    }
    layers <- c(layers, lapply(roles, function(role) {
      list(type="spike", role=role, group=id, data=.point_masses(at,mass[[role]][point]))
    }))
  }
  colours <- c(prior="grey55", posterior="black")
  layers <- lapply(layers, function(layer) c(layer, list(style=list(col=colours[[layer$role]]))))
  BayesTools::bt_plot_spec("distribution", layers, id=paste0("RoBTT:posterior:",id),
    axes=list(x=axis, y=list(title="Density")),
    metadata=list(fixed_x_ticks=!is.null(axis$fixed_ticks)))
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Prior density on the reporting scale
#'
#' `.parameter_panel()` calls this for each continuous prior curve.
#'
#' @section Model and estimand of a transformed prior:
#' If a parameter \eqn{Z} has normalized prior density \eqn{f} and
#' \eqn{X=T(Z)} for increasing \eqn{T}, the display density is
#' \eqn{dP(X\le x)/dx}.
#'
#' @section Derivation:
#' 1. Differentiate \eqn{P(Z\le T^{-1}(x))}. With `z` equal to
#'    \eqn{T^{-1}(x)}, this gives \eqn{f(z)/T'(z)}.
#' 2. For Student degrees of freedom subtract two to recover the
#'    excess. This translation and the identity have unit derivative.
#'    For the log SD ratio, `rho2logsdr` gives
#'    \deqn{z=(1+\exp(-2x))^{-1},\qquad f_X(x)=2z(1-z)f(z).}
#' 3. Exponentiate `BayesTools::bt_log_density()` of `law` at valid
#'    `z`, dividing by `jac` for the log ratio. The curve is zero
#'    outside the open interval used for evaluation.
#'
#' @section What must not change:
#' Transform the prior density with the inverse Jacobian. Point
#' probabilities are unchanged by a one-to-one transformation.
#'
#' @section Decisions:
#' None recorded
#' @section Checks:
#' `maths/checks/paired.wl` and `tests/testthat/test-plots.R`
#' @param law Continuous prior.
#' @param id Tested parameter.
#' @param x Grid on the displayed scale.
#' @param transform Whether to use the log SD ratio.
#' @return Prior density values before model weighting.
#' @noRd
.prior_density <- function(law, id, x, transform) {
  z <- if (transform) rho2logsdr$inv(x) else x-.law_shift(id)
  valid <- z>law$lower & z<law$upper
  density <- numeric(length(x))
  density[valid] <- exp(BayesTools::bt_log_density(law,z[valid]))
  if (transform) density[valid] <- density[valid]/rho2logsdr$jac(z[valid])
  density
}

# MODEL AND ESTIMAND: ask the maintainer before changing them, and record the decision in
# BayesToolsVerse (.agents/decisions/). The computation may change if it still returns the
# same quantities.
#' Within-chain distributions and autocorrelations
#'
#' `prepare_tt_plot()` separates the sampled coordinates by model
#' and chain before preparing diagnostic curves.
#'
#' @section Model and estimand of a chain diagnostic:
#' For a stationary retained chain \eqn{X_1,\ldots,X_n} of one model,
#' the trace shows the reported parameter at each saved iteration.
#' The density estimates its marginal law. The lag \eqn{k}
#' autocorrelation estimates \eqn{\mathrm{Corr}(X_t,X_{t+k})}.
#'
#' @section Derivation:
#' 1. Skip coordinates flagged as atoms by `BayesTools::bt_sample_masks()`.
#'    Split rows by the chain from `BayesTools::bt_sample_info()`.
#'    Use its iteration index for the trace.
#' 2. For density use `.display_grid()` and `.kernel_density()` as
#'    in `.parameter_panel()`, with equal weights within each chain.
#' 3. For autocorrelation center `x` at the chain mean. Dividing the
#'    empirical lag covariance by the lag-zero covariance cancels
#'    their common divisor \eqn{n}. `stats::acf()` returns
#'    \deqn{\hat r_k=\frac{\sum_{t=1}^{n-k}(x_t-\bar x)(x_{t+k}-\bar x)}{\sum_{t=1}^n(x_t-\bar x)^2},\qquad 0\le k\le\min(\mathrm{lags},n-1).}
#'
#' @section What must not change:
#' Lags count retained draws. Never pair observations across chains
#' or apply posterior model probabilities to the diagnostics.
#'
#' @section Decisions:
#' None recorded
#' @section Checks:
#' `tests/testthat/test-plots.R`
#' @param object Current fit.
#' @param id Quantity on its reporting scale.
#' @param kind Trace, density or autocorrelation.
#' @param show_models Selected model indices.
#' @param lags Maximum requested lag.
#' @param title Include model titles.
#' @return One diagnostic panel or a collection.
#' @noRd
.diagnostic_panels <- function(object, id, kind, show_models, lags, title) {
  if (is.null(id)) id <- "mu"
  if (identical(id,"sigma")) id <- "pooled_sigma"
  .choice(id, .quantities, "parameter")
  if (kind=="autocorrelation") lags <- .number(lags,"lags",1,integer=TRUE)
  .flag(title,"title")
  results <- .results(object)
  if (is.null(show_models)) show_models <- seq_along(results)
  if (!is.numeric(show_models) || !is.null(dim(show_models)) || anyDuplicated(show_models) ||
      !all(show_models %in% seq_along(results))) .tt_error("Select distinct model numbers for 'show_models'.")
  panels <- list()
  for (i in show_models) {
    source <- results[[i]]$source
    if (BayesTools::bt_sample_masks(source)$atom[1L,id]) next
    info <- BayesTools::bt_sample_info(source)
    draws <- as.matrix(source)[,id]
    chains <- split(seq_along(draws),info$chain)
    support <- .quantity_support(id,object$plan[[i]]$laws[[id]])
    layers <- Map(function(rows, chain, colour) {
      x <- draws[rows]
      curve <- switch(kind,
        trace=list(data=data.frame(x=info$iteration[rows],y=x)),
        density={
          grid <- .display_grid(x,NULL,support)
          list(data=data.frame(x=grid$x,y=.kernel_density(x,grid$x,support)), support=support, quantiles=grid$quantiles)
        },
        autocorrelation={
          if (stats::sd(x)==0) {
            .tt_error("Autocorrelation is unavailable for a constant chain.", "RoBTT_diagnostic_error")
          }
          a <- stats::acf(x,plot=FALSE,lag.max=lags)
          list(data=data.frame(x=as.numeric(a$lag),y=as.numeric(a$acf)))
        })
      c(list(type="line", role=if (kind=="density") "posterior" else "series", group=paste("Chain",chain),
             style=list(col=colour)), curve)
    }, chains, names(chains), BayesTools::bt_palette(length(chains)))
    name <- paste("Model",i)
    label <- .axis_title(id)
    panels[[name]] <- BayesTools::bt_plot_spec(if (kind=="density") "distribution" else "series", unname(layers),
      id=paste("RoBTT",kind,name,sep=":"), title=if (title) name,
      axes=switch(kind,
        trace=list(x=list(title="Iteration"), y=list(title=label)),
        density=list(x=list(title=label), y=list(title="Density")),
        autocorrelation=list(x=list(title="Lag"), y=list(title="Autocorrelation"))))
  }
  if (!length(panels)) .tt_error("No selected model sampled this parameter.", "RoBTT_diagnostic_error")
  if (length(panels)==1L) panels[[1L]] else BayesTools::bt_plot_collection(panels)
}

#' Prepare and draw RoBTT plots
#'
#' Create a serializable plot specification for a posterior distribution
#' or chain diagnostics. A second R process can draw it without the fit,
#' the original data or the sampling engine. [BayesTools::bt_prepare_plot()]
#' accepts the fit and [BayesTools::bt_draw_plot()] accepts the specification.
#'
#' @param object A current [RoBTT()] fit.
#' @param parameter One quantity from [tt_samples()]. For diagnostics,
#'   `"sigma"` also denotes `"pooled_sigma"` and `NULL` selects `"mu"`.
#' @param kind Use `"posterior"` for the ensemble or `"trace"`, `"density"`
#'   or `"autocorrelation"` for diagnostics of individual models. Supply the
#'   full name. Diagnostic panels require `transform_rho`, `conditional`
#'   and `prior` to be `FALSE`.
#' @param transform_rho For a posterior plot of `"rho"`, show the log ratio
#'   of the SD in group two to that in group one. See [rho2logsdr].
#' @param conditional For a posterior plot of `"delta"`, `"rho"` or `"nu"`,
#'   select models with the corresponding alternative hypothesis, including
#'   fixed alternatives. An alternative with zero mass raises `bt_empty_event`.
#' @param prior Overlay the prior distribution for `"delta"`, `"rho"` or
#'   `"nu"` on the posterior plot. Each selected model contributes according
#'   to its prior probability, renormalized over the selection.
#' @param show_models Distinct model numbers from
#'   `summary(object, type = "models")` in the desired display order.
#'   The default considers all models, even those assigned zero weight.
#'   Use only for diagnostics. Models with a fixed value of the parameter
#'   are skipped. At least one selected model must sample the parameter.
#' @param lags Positive integer maximum lag in retained draws. The plot
#'   starts at lag zero and stops at most one short of the chain length.
#' @param title Include the model number as a diagnostic panel title.
#' @param data A specification or collection from `prepare_tt_plot()`.
#' @param plot_type Use `"base"` for base graphics, `"ggplot"` for ggplot2
#'   or `"data"` to return the specification without drawing it. Graphical
#'   overrides are applied only when drawing.
#' @param dots_prior Named list of graphical settings for the prior.
#'   Use `col` for line color, `lty` for line type and `lwd` for line width.
#'   The fill color setting `col.fill` is accepted, but these lines and
#'   spikes have no filled area.
#' @param ... In `bt_prepare_plot()`, arguments to `prepare_tt_plot()`.
#'   In `draw_tt_plot()`, settings for [BayesTools::bt_draw_plot()] such as
#'   `main`, `xlab`, `ylab`, `xlim`, `ylim`, `col`, `lty`, `lwd`, `col.fill`
#'   and `legend`.
#' @return Preparation returns a `bt_plot_spec` or, for several diagnostic
#'   panels, a named `bt_plot_collection`. Drawing with base graphics returns
#'   the drawn specification or a list of specifications invisibly.
#'   With `"ggplot"` the result is a ggplot object or a `bt_plot_collection`
#'   of them. With `add = TRUE` each ggplot panel is a `bt_gg_overlay`.
#'   With `"data"` the result is the supplied specification or collection.
#' @details A posterior panel uses the model probabilities and parameter
#' scales described in [plot.RoBTT()]. Its `layers` contain the grid
#' coordinates `x` and densities `y` for curves, and the display positions
#' `x` and probabilities `mass` for spikes. Diagnostic panels contain one
#' line per chain of the selected model. See [diagnostics()].
#' @inheritSection plot.RoBTT Density limits
#' @inheritSection plot.RoBTT Fixed degrees of freedom
#' @seealso [plot.RoBTT()], [diagnostics()].
prepare_tt_plot <- function(object, parameter="delta", kind="posterior",
                            transform_rho=FALSE, conditional=FALSE, prior=FALSE,
                            show_models=NULL, lags=30L, title=TRUE) {
  .require_fit(object)
  .choice(kind,c("posterior","trace","density","autocorrelation"),"kind")
  .flag(transform_rho,"transform_rho")
  .flag(conditional,"conditional")
  .flag(prior,"prior")
  if (kind=="posterior") {
    if (!is.null(show_models)) .tt_error("Posterior panels use the ensemble. Omit 'show_models'.")
    return(.parameter_panel(object,parameter,transform_rho,conditional,prior))
  }
  if (transform_rho || conditional || prior) .tt_error("Diagnostic panels use the untransformed chains of each model.")
  .diagnostic_panels(object,parameter,kind,show_models,lags,title)
}

#' @rdname prepare_tt_plot
#' @method bt_prepare_plot RoBTT
bt_prepare_plot.RoBTT <- function(object, ...) prepare_tt_plot(object, ...)

#' @rdname prepare_tt_plot
draw_tt_plot <- function(data, plot_type="base", dots_prior=NULL, ...) {
  if (!inherits(data,c("bt_plot_spec","bt_plot_collection"))) .tt_error("Supply a panel from 'prepare_tt_plot()'.")
  if (!is.null(dots_prior) && (!is.list(dots_prior) ||
      (length(dots_prior) && (is.null(names(dots_prior)) || anyDuplicated(names(dots_prior)) ||
       !all(names(dots_prior) %in% c("col","lty","lwd","col.fill")))))) {
    .tt_error("Specify prior settings with 'col', 'lty', 'lwd' and 'col.fill'.")
  }
  if (identical(plot_type,"data")) return(data)
  tryCatch(BayesTools::bt_draw_plot(data,plot_type=plot_type,dots_prior=dots_prior,...),
           BayesTools_plot_input=function(e) .tt_error(conditionMessage(e)))
}

#' Plot a RoBTT posterior distribution
#'
#' Display the model-averaged posterior or condition on an alternative.
#' The default plot shows the standardized mean difference `delta`.
#'
#' @method plot RoBTT
#' @param x A current [RoBTT()] fit.
#' @param parameter One quantity from [tt_samples()], for example `"delta"`
#'   for effect size, `"rho"` for precision allocation or `"nu"` for
#'   degrees of freedom.
#' @inheritParams prepare_tt_plot
#' @param ... Graphical settings passed to [BayesTools::bt_draw_plot()].
#'   Use `lwd`, `lty` and `col` for line width, line type and line color,
#'   `xlab`, `ylab` and `main` for labels and title, and `xlim` and `ylim`
#'   for axis ranges. As with `dots_prior`, `col.fill` has no visible effect.
#'
#' @details Continuous curves are kernel density estimates for display.
#' Each model contributes in proportion to its posterior probability
#' within the selection. The curves show only the continuous part of the
#' distribution. Spikes use the probability axis and sum the weights of
#' models fixing the parameter at the same value. For `nu`, the Normal
#' limit is represented by a spike. Student values include the shift of
#' two. Prior curves use analytical densities with the inverse Jacobian
#' on the log SD-ratio scale.
#'
#' @section Density limits:
#' The posterior density estimate for `mu` uses the real line and that
#' for `sigma2` uses the positive half-line. The transformed `rho` density
#' estimate uses the real line. If a prior restricts these ranges further,
#' smoothing can show density outside the permitted range. Use [tt_samples()]
#' for the underlying draws and weights.
#'
#' @section Fixed degrees of freedom:
#' When Normal and continuous Student components are both present, the
#' `Inf` tick marks the Normal spike. With Normal and fixed Student components
#' the plot positions the Normal spike at 10.96 and labels the rightmost
#' spike `Inf`. It therefore mislabels a fixed Student value above 10.96
#' and merges the two spikes at exactly 10.96 degrees of freedom.
#' Use `summary(fit, type = "models")` for the model probabilities and
#' `tt_samples(fit, "nu")` for the degrees of freedom in this case.
#' @return The drawn specification invisibly for `"base"`, a ggplot object
#'   for `"ggplot"` (a `bt_gg_overlay` with `add = TRUE`) or the prepared
#'   `bt_plot_spec` for `"data"`.
#' @seealso [prepare_tt_plot()], [diagnostics()].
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
#' # Model-averaged effect
#' plot(fit, parameter = "delta")
#' # Prior and posterior given the effect alternative
#' plot(fit, parameter = "delta", conditional = TRUE, prior = TRUE)
#' }
plot.RoBTT <- function(x, parameter="delta", transform_rho=FALSE, conditional=FALSE,
                       plot_type="base", prior=FALSE, dots_prior=NULL, ...) {
  panel <- prepare_tt_plot(x,parameter,transform_rho=transform_rho,conditional=conditional,prior=prior)
  draw_tt_plot(panel,plot_type,dots_prior=dots_prior,...)
}

#' Check the chains of individual RoBTT models
#'
#' Inspect trace plots, overlaid chain densities or autocorrelations.
#' Use `summary(fit, type = "diagnostics")` for numerical diagnostics.
#'
#' @name diagnostics
#' @method diagnostics RoBTT
#' @aliases diagnostics diagnostics_trace diagnostics_density diagnostics_autocorrelation
#' @param fit A current [RoBTT()] fit.
#' @param parameter One quantity from [tt_samples()]. Use `"sigma"` for
#'   `"pooled_sigma"`. The three shortcuts default to `NULL`, selecting
#'   the midpoint `"mu"`.
#' @param type Use `"trace"` or `"chains"` for traces, `"density"` or
#'   `"densities"` for chain densities and `"autocorrelation"` for
#'   autocorrelations. Unique prefixes of `"trace"`, `"chains"`, `"density"`
#'   and `"autocorrelation"` are accepted.
#' @param show_models Distinct model numbers from `summary(fit, type = "models")`
#'   in the desired display order. The default considers all models,
#'   including those assigned zero weight.
#'   Models with fixed values are skipped. Selecting only fixed values
#'   raises `RoBTT_diagnostic_error`.
#' @param title Show model numbers in titles. By default titles are shown
#'   unless a single model number is supplied.
#' @inheritParams prepare_tt_plot
#' @param ... Graphical settings passed to [BayesTools::bt_draw_plot()].
#'   The shortcuts also accept `plot_type` through `...`.
#' @details Each panel shows the retained chains of one model without
#' model averaging. Trace plots use iteration numbers after warm-up and
#' account for thinning. Density plots estimate each chain's density
#' separately. For `mu` and `sigma2` these estimates may extend beyond
#' narrower prior bounds. A constant chain gives `RoBTT_diagnostic_error`
#' for density and autocorrelation plots. The `nu` chains show Student
#' degrees of freedom, including the shift of two.
#' @return With `"data"`, a `bt_plot_spec` for one panel or a named
#'   `bt_plot_collection` for several. With `"ggplot"`, a ggplot object
#'   or a `bt_plot_collection` of them. With `add = TRUE` each ggplot panel
#'   is a `bt_gg_overlay`. Base graphics return the drawn specification or
#'   a list of specifications invisibly.
#' @seealso [summary.RoBTT()], [check_RoBTT()], [prepare_tt_plot()].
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
#' diagnostics(fit, parameter = "delta", type = "chain")
#' # Model 5 is the first model with a free effect in this ensemble.
#' diagnostics(fit, parameter = "delta", type = "chain", show_models = 5)
#' # Use plot_type = "ggplot" to obtain a ggplot object
#' diagnostics_trace(fit, "delta", show_models = 5, plot_type = "ggplot")
#' diagnostics(fit, parameter = "delta", type = "autocorrelation")
#' diagnostics(fit, parameter = "delta", type = "densities")
#' }
diagnostics.RoBTT <- function(fit, parameter, type, show_models=NULL, lags=30L,
                        title=is.null(show_models) || length(show_models)>1L, plot_type="base", ...) {
  if (!is.character(type) || length(type)!=1L || is.na(type) || !nzchar(type)) {
    .tt_error("Use 'trace', 'density' or 'autocorrelation' for 'type'.")
  }
  if (identical(type, "densities")) type <- "density"
  hit <- pmatch(type, c("trace", "chains", "density", "autocorrelation"))
  if (is.na(hit)) .tt_error("Use 'trace', 'density' or 'autocorrelation' for 'type'.")
  type <- c("trace", "trace", "density", "autocorrelation")[hit]
  data <- prepare_tt_plot(fit,parameter,type,show_models=show_models,lags=lags,title=title)
  draw_tt_plot(data,plot_type,...)
}

#' @rdname diagnostics
#' @method diagnostics_trace RoBTT
diagnostics_trace.RoBTT <- function(fit,parameter=NULL,show_models=NULL,
                              title=is.null(show_models) || length(show_models)>1L, ...) {
  diagnostics(fit,parameter,"trace",show_models,title=title,...)
}

#' @rdname diagnostics
#' @method diagnostics_density RoBTT
diagnostics_density.RoBTT <- function(fit,parameter=NULL,show_models=NULL,
                                title=is.null(show_models) || length(show_models)>1L, ...) {
  diagnostics(fit,parameter,"density",show_models,title=title,...)
}

#' @rdname diagnostics
#' @method diagnostics_autocorrelation RoBTT
diagnostics_autocorrelation.RoBTT <- function(fit,parameter=NULL,show_models=NULL,lags=30L,
                                        title=is.null(show_models) || length(show_models)>1L, ...) {
  diagnostics(fit,parameter,"autocorrelation",show_models,lags,title,...)
}
