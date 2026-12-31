test_that("summary, interpret, check_RoBTT and is_JASP follow the restored public contract", {
  # Fit with prior_nu = NULL (only Effect and Heterogeneity present).
  fit_norm <- .quiet_fit(RoBTT(
    mean1 = 0, mean2 = 0.4, sd1 = 1, sd2 = 1.1, N1 = 20, N2 = 20,
    prior_nu = NULL, chains = 2L, iter = 400L, warmup = 200L, seed = 31L,
    is_JASP = TRUE
  ))
  s <- summary(fit_norm, conditional = TRUE)
  expect_identical(s$components$parameter, c("delta", "rho"))
  expect_identical(s$components$hypothesis, c("Effect", "Heterogeneity"))
  expect_identical(s$estimates$parameter, c("delta", "rho"))
  expect_identical(s$estimates_conditional$parameter, c("delta", "rho"))
  expect_true(is.data.frame(as.data.frame(s)))
  expect_true(is.data.frame(data.frame(s)))

  txt <- interpret(fit_norm)
  expect_true(is.character(txt) && length(txt) == 1L)
  expect_true(grepl("BF_10", txt, fixed = TRUE))
  expect_true(grepl("BF^rho", txt, fixed = TRUE))
  expect_false(grepl("BF^nu", txt, fixed = TRUE))
  expect_false(grepl("outliers", txt, fixed = TRUE))

  # check_RoBTT emits warnings and returns character vector when issues exist,
  # and returns NULL silently when there are no issues.
  clean <- .quiet_fit(update(fit_norm, refit_failed = FALSE, convergence_checks = NULL, is_JASP = FALSE))
  clean_res <- clean$storage
  for (i in seq_along(clean_res)) {
    clean_res[[i]]$messages <- character()
    clean_res[[i]]$diagnostics$divergences <- clean_res[[i]]$diagnostics$depth <- 0L
  }
  clean_fit <- .assemble(clean$call, clean$observations, clean$plan, clean$prior_weight,
                         clean_res, clean$settings)
  expect_silent(res_clean <- check_RoBTT(clean_fit))
  expect_null(res_clean)
  expect_true(inherits(summary(clean_fit, type = "diagnostics")$diagnostics, "bt_table"))

  noisy_res <- clean_res
  noisy_res[[1L]]$messages <- "Synthetic diagnostic message."
  noisy_fit <- .quiet_fit(.assemble(clean$call, clean$observations, clean$plan, clean$prior_weight,
                                    noisy_res, clean$settings))
  expect_warning(msgs <- check_RoBTT(noisy_fit), class = "RoBTT_check_warning")
  expect_identical(msgs, "Model (1): Synthetic diagnostic message.")

  # Unknown dots remain rejected.
  expect_error(RoBTT(1:4, 2:5, unknown_arg = 1), class = "RoBTT_input_error")
  expect_error(RoBTT(1:4, 2:5, is_JASP = "yes"), class = "RoBTT_input_error")
  expect_error(update(clean_fit, unknown_arg = 1), class = "RoBTT_input_error")

  # All-null ensemble still summarizes and interprets cleanly without crashing.
  null_only <- .quiet_fit(RoBTT(
    mean1 = 0, mean2 = 0.2, sd1 = 1, sd2 = 1, N1 = 10, N2 = 10,
    prior_delta = NULL, prior_rho = NULL, prior_nu = NULL,
    chains = 1L, iter = 350L, warmup = 200L, seed = 37L,
    convergence_checks = NULL
  ))
  s0 <- summary(null_only, conditional = TRUE, group_estimates = TRUE)
  expect_equal(nrow(s0$components), 0L)
  expect_equal(nrow(s0$estimates), 0L)
  expect_true(is.data.frame(as.data.frame(s0)))
  txt0 <- interpret(null_only)
  expect_true(is.character(txt0) && length(txt0) == 1L)
})

test_that("interpret does not reverse meaning under reversed or custom hypothesis roles", {
  # Reversed delta roles: alternative is zero effect, null is Cauchy.
  rev_delta <- .quiet_fit(RoBTT(
    mean1 = 0, mean2 = 0, sd1 = 1, sd2 = 1, N1 = 500, N2 = 500,
    prior_delta = prior_none(),
    prior_delta_null = prior("cauchy", list(0, 1 / sqrt(2))),
    prior_rho = NULL, prior_nu = NULL,
    chains = 2L, iter = 600L, warmup = 300L, seed = 17L,
    save = "min", convergence_checks = NULL
  ))
  txt_d <- interpret(rev_delta)
  expect_false(grepl("in favor of the effect", txt_d, fixed = TRUE))
  expect_true(grepl("declared alternative hypothesis for delta", txt_d, fixed = TRUE))

  # Reversed nu roles: alternative is Normal limit, null is fixed Student.
  rev_nu <- .quiet_fit(RoBTT(
    x1 = c(-20, 0, 0.1, 0.2, 20), x2 = c(-18, -0.1, 0.1, 0.3, 19),
    prior_delta = NULL, prior_rho = NULL,
    prior_nu = prior_none(), prior_nu_null = prior("point", list(2)),
    chains = 2L, iter = 600L, warmup = 300L, seed = 19L,
    save = "min", convergence_checks = NULL
  ))
  txt_n <- interpret(rev_nu)
  expect_false(grepl("against the outliers", txt_n, fixed = TRUE))
  expect_true(grepl("declared alternative hypothesis for nu", txt_n, fixed = TRUE))

  # Single-sided alternative (no null) uses clean non-test wording.
  one_sided <- .quiet_fit(RoBTT(
    mean1 = 0, mean2 = 0.5, sd1 = 1, sd2 = 1, N1 = 20, N2 = 20,
    prior_delta_null = NULL, prior_rho = NULL, prior_nu = NULL,
    chains = 1L, iter = 400L, warmup = 200L, seed = 23L,
    convergence_checks = NULL
  ))
  txt_s <- interpret(one_sided)
  expect_true(grepl("did not test", txt_s, fixed = TRUE))
})

test_that("zero-variation groups, heavy Student ties, and impossible truncation summaries are rejected", {
  # Truncation removing all variation emits the trimming warning and fails with RoBTT_input_error.
  expect_warning(
    expect_error(
      RoBTT(c(1, 1, 1, 1, 3), c(1, 1, 1, 1, 4), truncation = list(x = c(0, 2)),
            prior_rho = NULL, chains = 1L, iter = 300L, warmup = 150L, seed = 3L),
      class = "RoBTT_input_error"
    ),
    "Truncation removed"
  )
  # Equal observations are rejected where the posterior is improper.
  expect_error(
    RoBTT(c(0, 0, 0), c(1, 1, 1), truncation = list(x = c(-5, 5)), prior_rho = NULL),
    class = "RoBTT_input_error"
  )
  expect_error(
    RoBTT(c(1, 1, 1, 1, 1), c(0, 1, 2, 3, 4), truncation = list(x = c(-5, 5))),
    class = "RoBTT_input_error"
  )
  expect_error(
    RoBTT(rep(0.1, 6), 1:6),
    class = "RoBTT_input_error"
  )
  expect_error(
    RoBTT(c(0, 0), 1:3, truncation = list(x = c(0, Inf)), prior_delta = NULL),
    class = "RoBTT_input_error"
  )
  expect_error(
    RoBTT(rep(1, 6), c(2, 3, 1, 4, 2, 3), truncation = list(x = c(1, 7)),
          prior_sigma2 = prior("invgamma", list(2, 1)),
          prior_delta = prior("normal", list(0, 1))),
    class = "RoBTT_input_error"
  )
  expect_error(
    RoBTT(mean1 = 0.1, mean2 = 2, sd1 = 0, sd2 = 1, N1 = 6, N2 = 6, prior_nu = NULL),
    class = "RoBTT_input_error"
  )
  expect_error(
    RoBTT(mean1 = 0.1, mean2 = 2, sd1 = 1, sd2 = 1, N1 = 1, N2 = 6, prior_nu = NULL),
    class = "RoBTT_input_error"
  )
  expect_error(RoBTT(1, 2), "observations that differ", class = "RoBTT_input_error")
  expect_error(RoBTT(1, 1:5, truncation = list(x = c(1, 7))), "truncation bound", class = "RoBTT_input_error")

  # One-sided and finite-window truncation feasibility for summary statistics.
  expect_error(
    RoBTT(mean1 = 0.1, mean2 = 2, sd1 = 1, sd2 = 1, N1 = 6, N2 = 6,
          truncation = list(x = c(0, Inf)), prior_rho = NULL),
    class = "RoBTT_input_error"
  )
  expect_error(
    RoBTT(mean1 = 0, mean2 = 2, sd1 = 0.1, sd2 = 1, N1 = 6, N2 = 6,
          truncation = list(x = c(0, Inf)), prior_rho = NULL),
    class = "RoBTT_input_error"
  )
  expect_error(
    RoBTT(mean1 = 0.9, mean2 = 0.5, sd1 = 1, sd2 = 0.1, N1 = 6, N2 = 6,
          truncation = list(x = c(-Inf, 1)), prior_rho = NULL),
    class = "RoBTT_input_error"
  )
  # Exact finite-window feasibility: for N = 3 in [0, 1] with mean 0.5, max SD is 0.5 (0, 0.5, 1).
  expect_error(
    RoBTT(mean1 = 0.5, mean2 = 0.5, sd1 = 0.6, sd2 = 0.2, N1 = 3, N2 = 5,
          truncation = list(x = c(0, 1)), prior_rho = NULL),
    class = "RoBTT_input_error"
  )
  obs_exact <- .observations(NULL, NULL, 0.5, 0.5, 0.5, 0.2, 3, 5, list(x = c(0, 1)))
  expect_equal(obs_exact$ss[1L], 0.5)

  # Student heavy-tie domain limit (> 2/3 identical in either group refused; <= 2/3 accepted;
  # Normal-only prior_nu = NULL still accepts heavy ties with positive variation).
  expect_error(
    RoBTT(c(0, 0, 0, 0, 1), c(0, 0, 0, 0, 2), prior_delta = NULL, prior_rho = NULL,
          prior_sigma2 = prior("invgamma", list(2, 1))),
    class = "RoBTT_input_error"
  )
  expect_error(
    RoBTT(c(0, 0, 0, 0.2), c(1, 1, 1, 1, 1.2), prior_rho = NULL,
          prior_nu = prior("gamma", list(1.5, 1))),
    class = "RoBTT_input_error"
  )
  expect_error(
    RoBTT(c(rep(0, 7), 1), c(rep(0, 8), 2)),
    class = "RoBTT_input_error"
  )
  expect_error(
    RoBTT(c(3, 3, 3, 3, 3, 3, 4), c(2, 3, 1, 4, 2, 3, 5),
          truncation = list(x = c(1, 7)), prior_nu = prior("exponential", list(1))),
    class = "RoBTT_input_error"
  )
  # Up to 2/3 ties (9/15 = 60%, 3/5 = 60%, 2/3 = 66.7%) pass the Student tie guard.
  plan_def <- .plan(prior("cauchy", list(0, 1 / sqrt(2))), prior("beta", list(1, 1)),
                    prior("exponential", list(1)), prior("point", list(0)),
                    prior("point", list(0.5)), prior_none(), NULL, NULL, FALSE)
  obs_t60 <- .observations(c(rep(0, 9), 1:6), c(rep(0, 9), 1:6),
                           NULL, NULL, NULL, NULL, NULL, NULL, NULL)
  expect_silent(.check_student_ties(obs_t60, plan_def))
  obs_23 <- .observations(c(0, 0, 1), c(3, 3, 3, 4, 5),
                          NULL, NULL, NULL, NULL, NULL, NULL, NULL)
  expect_silent(.check_student_ties(obs_23, plan_def))
  # Normal-only fit accepts > 2/3 ties cleanly because ss > 0 guarantees a bounded Normal likelihood.
  norm_ok <- .quiet_fit(RoBTT(
    c(0, 0, 0, 0, 1), c(0, 0, 0, 0, 2), prior_delta = NULL, prior_rho = NULL, prior_nu = NULL,
    chains = 1L, iter = 350L, warmup = 200L, seed = 3L, convergence_checks = NULL
  ))
  expect_true(is.RoBTT(norm_ok))
})

test_that("character prior line types and abbreviated diagnostic types render cleanly", {
  fit <- .small_fit()
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_s3_class(plot(fit, "delta", prior = TRUE, dots_prior = list(col = "red", lty = "dashed")), "bt_plot_spec")
  gg <- plot(fit, "delta", prior = TRUE, plot_type = "ggplot",
             dots_prior = list(col = "red", lty = "dashed", lwd = 2))
  expect_s3_class(gg, "ggplot")
  expect_true(length(ggplot2::ggplot_build(gg)$data) > 0L)

  expect_s3_class(diagnostics(fit, "mu", "c", show_models = 1L, plot_type = "data"), "bt_plot_spec")
  expect_s3_class(diagnostics(fit, "mu", "t", show_models = 1L, plot_type = "data"), "bt_plot_spec")
  expect_s3_class(diagnostics(fit, "mu", "d", show_models = 1L, plot_type = "data"), "bt_plot_spec")
  expect_s3_class(diagnostics(fit, "mu", "a", show_models = 1L, plot_type = "data"), "bt_plot_spec")
  expect_error(diagnostics(fit, "mu", "cat", show_models = 1L, plot_type = "data"), class = "RoBTT_input_error")

  # Plain-data summary (no language attribute), $call works, logical columns preserved, single-line warnings
  s_tt <- summary(fit)
  expect_null(attr(s_tt, "robtt_call", exact = TRUE))
  expect_true(is.call(s_tt$call))
  s_diag <- summary(fit, type = "diagnostics")
  expect_false(any(grepl("\n", s_diag$diagnostics$warnings, fixed = TRUE)))
})

test_that("single and equal observations have the evidence of direct integration", {
  y <- c(.3, -.4, 1.1, .8, -.9, .2)
  # One seed has a standard deviation of .01, or .02 for two equal observations, whose
  # density is infinite at rho = 1; the median of nine seeds has less than half of it.
  evidence <- function(x, ...) {
    stats::median(vapply(1:9, function(seed) {
      diff(unname(.quiet_fit(RoBTT(x, y, prior_nu = NULL, chains = 2L, iter = 4000L, warmup = 1000L, seed = seed, convergence_checks = NULL, ...))$logml))
    }, 0))
  }
  # One observation with equal variances: the two-sample t test
  n <- 6 / 7
  statistic <- (1.5 - mean(y)) / stats::sd(y) * sqrt(n)
  # The Cauchy prior mixes normal ones with the variance g.
  marginal <- stats::integrate(function(g) {
    (1 + n * g)^-.5 * (1 + statistic^2 / (5 * (1 + n * g)))^-3 * exp(-1 / (4 * g)) / (2 * sqrt(pi) * g^1.5)
  }, 0, Inf)$value
  expect_lt(abs(evidence(1.5, prior_rho = NULL) - log(marginal) - 3 * log1p(statistic^2 / 5)), .02)

  # The evidence of unequal variances after integrating the mean and the variance
  ratio <- function(x) {
    f <- function(rho) {
      a <- rho * length(x)
      b <- (1 - rho) * length(y)
      Q <- (1 - rho) * sum((y - mean(y))^2) + a * b / (a + b) * (x[1L] - mean(y))^2
      rho^(length(x) / 2) * (1 - rho)^(length(y) / 2) / sqrt(a + b) * Q^(-(length(x) + length(y) - 1) / 2)
    }
    log(stats::integrate(f, 0, 1, rel.tol = 1e-8)$value / f(.5))
  }
  expect_lt(abs(evidence(1.5, prior_delta = NULL) - ratio(1.5)), .03)
  expect_lt(abs(evidence(c(1.5, 1.5), prior_delta = NULL) - ratio(c(1.5, 1.5))), .05)
  expect_equal(.observations(NULL, NULL, 1.5, mean(y), NA, stats::sd(y), 1, 6, NULL)$ss, c(0, 5 * stats::var(y)))
  expect_error(.observations(NULL, NULL, 1.5, 0, 1, 1, 1, 6, NULL), "single observation", class = "RoBTT_input_error")

  # The prior of rho decides about more equal observations.
  plan <- function(rho) .plan(NULL, rho, NULL, prior("point", list(0)), prior("point", list(.5)), prior_none(), NULL, NULL, FALSE)
  three <- .observations(y, rep(2, 3), NULL, NULL, NULL, NULL, NULL, NULL, NULL)
  expect_error(.check_equal_groups(three, plan(prior("beta", list(1, 1)))), "3 retained observations in group 2 are equal",
               class = "RoBTT_input_error")
  expect_silent(.check_equal_groups(three, plan(prior("beta", list(1.5, 1)))))
  expect_silent(.check_equal_groups(three, plan(prior("beta", list(1, 1), list(.1, 1)))))
  expect_silent(.check_equal_groups(three, plan(NULL)))

  # A prior of the variance that keeps it from zero, or falls fast enough, also
  # makes the posterior proper. Beta(1, 1) and an exponential add up to 2 > (n - 1) / 2.
  priors <- function(rho, mu = NULL, sigma2 = NULL) .plan(NULL, rho, NULL, prior("point", list(0)), prior("point", list(.5)), prior_none(), mu, sigma2, FALSE)
  equal <- function(n, value = 2) .observations(y, rep(value, n), NULL, NULL, NULL, NULL, NULL, NULL, NULL)
  uniform <- prior("beta", list(1, 1))
  expect_silent(.check_equal_groups(equal(4), priors(uniform, sigma2 = prior("exponential", list(1)))))
  expect_error(.check_equal_groups(equal(5), priors(uniform, sigma2 = prior("exponential", list(1)))), "5 retained", class = "RoBTT_input_error")
  expect_silent(.check_equal_groups(equal(9), priors(uniform, sigma2 = prior("uniform", list(.1, 2)))))
  # The evidence, integrated over the mean and the variance, as rho approaches zero
  evidence <- function(rho, law) {
    stats::integrate(function(log_v) vapply(exp(log_v), function(v) {
      a <- 2 * rho * length(y) / v
      b <- 2 * (1 - rho) * 3 / v
      exp(BayesTools::bt_log_density(law, v)) * v * (rho / v)^(length(y) / 2) * v^(-3 / 2) *
        exp(-rho * sum((y - mean(y))^2) / v - a * b / (a + b) * (2 - mean(y))^2 / 2) / sqrt(a + b)
    }, 0), log(rho) - 8, log(rho) + 25, rel.tol = 1e-8, subdivisions = 1000L)$value
  }
  ratio <- vapply(c(1e-5, 1e-6), evidence, 0, law = prior("exponential", list(1)))
  expect_equal(ratio[1L], ratio[2L], tolerance = .01)

  # An unbounded density of the mean at the equal value can add to the likelihood.
  root <- prior("gamma", list(.5, 1))
  expect_error(.check_equal_groups(equal(2, 0), priors(prior("beta", list(.6, 1)), mu = root)), "end of 'prior_mu'", class = "RoBTT_input_error")
  expect_error(.check_equal_groups(equal(1, 0), priors(prior("beta", list(.2, .2)), mu = root)), "end of 'prior_mu'", class = "RoBTT_input_error")
  expect_silent(.check_equal_groups(equal(2, 1), priors(prior("beta", list(.6, 1)), mu = root)))
  expect_silent(.check_equal_groups(equal(1, 1), priors(prior("beta", list(.2, .2)), mu = root)))
  student <- .plan(NULL, NULL, prior("gamma", list(.1, 1)), prior("point", list(0)), prior("point", list(.5)), prior_none(), root, NULL, FALSE)
  expect_error(.check_equal_groups(equal(1, 0), student), "end of 'prior_mu'", class = "RoBTT_input_error")

  # A single observation joins two thirds of equal ones.
  student <- .plan(NULL, NULL, prior("exponential", list(1)), prior("point", list(0)), prior("point", list(.5)), prior_none(), NULL, NULL, FALSE)
  single <- function(x) .check_student_ties(.observations(x, c(5, 5, 7), NULL, NULL, NULL, NULL, NULL, NULL, NULL), student)
  expect_silent(single(4))
  expect_error(single(5), "2 of 3) equal the single observation in group 1", fixed = TRUE, class = "RoBTT_input_error")
})

test_that("priors that extend beyond the valid range are truncated with a warning", {
  wide <- prior("normal", list(.5, 1), prior_weights = 2)
  expect_warning(law <- .check_law(wide, "rho"), "'rho' was truncated to \\(0, 1\\)", class = "RoBTT_truncated_prior")
  expect_equal(law, prior("normal", list(.5, 1), list(0, 1), prior_weights = 2))
  expect_warning(law <- .check_law(prior("uniform", list(-1, 4)), "nu"), "\\(0, 4\\)", class = "RoBTT_truncated_prior")
  expect_equal(BayesTools::bt_log_density(law, 1), -log(4))
  expect_warning(.check_law(prior("normal", list(0, 1)), "sigma2"), "\\(0, Inf\\)", class = "RoBTT_truncated_prior")
  expect_silent(.check_law(prior("beta", list(1, 1)), "rho"))
  expect_error(.check_law(prior("uniform", list(1, 2)), "rho"), "no mass", class = "RoBTT_input_error")
  expect_error(.check_law(prior("point", list(1)), "rho"), class = "RoBTT_input_error")
})
