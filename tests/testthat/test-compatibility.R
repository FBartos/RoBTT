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
  expect_true(is.data.frame(summary(clean_fit, type = "diagnostics")$diagnostics))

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

test_that("improper zero-variation posteriors and impossible one-sided summary stats are rejected", {
  # Truncation removes all variation under default exponential(1) prior_sigma2 -> improper posterior.
  expect_warning(
    expect_error(
      RoBTT(c(1, 1, 1, 1, 3), c(1, 1, 1, 1, 4), truncation = list(x = c(0, 2)),
            prior_rho = NULL, chains = 1L, iter = 300L, warmup = 150L, seed = 3L),
      class = "RoBTT_input_error"
    ),
    "Truncation removed"
  )
  # Different group means with Cauchy delta and zero within-group variation -> improper posterior.
  expect_error(
    RoBTT(c(0, 0, 0), c(1, 1, 1), truncation = list(x = c(-5, 5)),
          prior_rho = NULL, chains = 1L, iter = 300L, warmup = 150L, seed = 3L),
    class = "RoBTT_input_error"
  )
  # Single group with 5 identical values under free Beta(1,1) rho and exponential(1) sigma2 -> improper.
  expect_error(
    RoBTT(c(1, 1, 1, 1, 1), c(0, 1, 2, 3, 4), truncation = list(x = c(-5, 5)),
          chains = 1L, iter = 300L, warmup = 150L, seed = 3L),
    class = "RoBTT_input_error"
  )
  # An invgamma variance prior vanishes fast enough at zero to keep the posterior proper.
  expect_warning(
    ok_ig <- .quiet_fit(RoBTT(
      c(1, 1, 1, 1, 3), c(1, 1, 1, 1, 4), truncation = list(x = c(0, 2)),
      prior_rho = NULL, prior_sigma2 = prior("invgamma", list(2, 1)),
      chains = 1L, iter = 350L, warmup = 200L, seed = 3L, convergence_checks = NULL
    )),
    "Truncation removed"
  )
  expect_true(is.RoBTT(ok_ig))

  # One-sided truncation feasibility: max SD for N = 6 nonnegative values with mean 0.1 is sqrt(6)*0.1 = 0.24495.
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
  # Singleton group with valid mean inside one-sided window is accepted by .observations(),
  # while a positive SD for a singleton is rejected.
  obs1 <- .observations(NULL, NULL, 0.1, 2, 0, 1, 1, 6, list(x = c(0, Inf)))
  expect_identical(obs1$N, c(1L, 6L))
  expect_error(
    RoBTT(mean1 = 0, mean2 = 2, sd1 = 10, sd2 = 1, N1 = 1, N2 = 6,
          truncation = list(x = c(0, Inf)), prior_rho = NULL),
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

  # Constant raw vectors with non-dyadic floats still yield exact zero ss and exact mean.
  obs_const <- .observations(rep(0.1, 6), 1:6, NULL, NULL, NULL, NULL, NULL, NULL, NULL)
  expect_identical(obs_const$ss[1L], 0)
  expect_identical(obs_const$average[1L], 0.1)

  # Student posterior propriety: nu -> 2 collapse, fixed-nu variance collapse, free-rho nu -> 2, heavy ties.
  expect_error(
    RoBTT(c(0, 0, 0, 0, 1), c(0, 0, 0, 0, 2), prior_delta = NULL, prior_rho = NULL,
          prior_sigma2 = prior("invgamma", list(2, 1))),
    class = "RoBTT_input_error"
  )
  expect_error(
    RoBTT(rep(0, 5), c(0, 0, 1), prior_delta = NULL, prior_rho = NULL,
          prior_nu = prior("point", list(1)), prior_sigma2 = prior("exponential", list(1))),
    class = "RoBTT_input_error"
  )
  expect_error(
    RoBTT(rep(5, 6), c(3.1, 4.2, 5.5, 6.3, 4.8, 5.9, 7.1, 3.9),
          prior_sigma2 = prior("invgamma", list(2, 1))),
    class = "RoBTT_input_error"
  )
  expect_error(
    RoBTT(c(rep(0, 7), 1), c(rep(0, 8), 2)),
    class = "RoBTT_input_error"
  )
  # Below the tie threshold (18 of 30 tied), default Student ensemble is proper.
  obs_t60 <- .observations(c(rep(0, 9), 1:6), c(rep(0, 9), 1:6),
                           NULL, NULL, NULL, NULL, NULL, NULL, NULL)
  plan_def <- .plan(prior("cauchy", list(0, 1 / sqrt(2))), prior("beta", list(1, 1)),
                    prior("exponential", list(1)), prior("point", list(0)),
                    prior("point", list(0.5)), prior_none(), NULL, NULL, FALSE)
  expect_silent(.check_posterior_propriety(obs_t60, plan_def))

  # Truncation boundary degeneracy: variance collapse (N = 2), location escape (N = 3 + invgamma),
  # and free-rho bounded-window escape (N = 6 + invgamma + Normal delta).
  expect_error(
    RoBTT(c(0, 0), 1:3, truncation = list(x = c(0, Inf)), prior_delta = NULL),
    class = "RoBTT_input_error"
  )
  expect_error(
    RoBTT(rep(0, 3), 1:3, truncation = list(x = c(0, Inf)), prior_rho = NULL,
          prior_sigma2 = prior("invgamma", list(2, 1))),
    class = "RoBTT_input_error"
  )
  expect_error(
    RoBTT(rep(1, 6), c(2, 3, 1, 4, 2, 3), truncation = list(x = c(1, 7)),
          prior_sigma2 = prior("invgamma", list(2, 1)),
          prior_delta = prior("normal", list(0, 1))),
    class = "RoBTT_input_error"
  )

  # Midpoint prior support and local density behavior: singular gamma(0.5,1) rejected,
  # vanishing gamma(4,1) and disjoint uniform(0,0.5) accepted as proper.
  expect_error(
    RoBTT(c(0, 0), c(0, 0), prior_rho = NULL, prior_nu = NULL,
          prior_mu = prior("gamma", list(0.5, 1)),
          prior_sigma2 = prior("gamma", list(1.75, 1))),
    class = "RoBTT_input_error"
  )
  obs_zero <- .observations(c(0, 0), c(0, 0), NULL, NULL, NULL, NULL, NULL, NULL, NULL)
  plan_g4 <- .plan(NULL, NULL, NULL, prior("point", list(0)), prior("point", list(0.5)),
                   prior_none(), prior("gamma", list(4, 1)), prior("exponential", list(1)), FALSE)
  expect_silent(.check_posterior_propriety(obs_zero, plan_g4))
  obs_one <- .observations(c(1, 1), c(1, 1), NULL, NULL, NULL, NULL, NULL, NULL, NULL)
  plan_u <- .plan(NULL, NULL, NULL, prior("point", list(0)), prior("point", list(0.5)),
                  prior_none(), prior("uniform", list(0, 0.5)), prior("exponential", list(1)), FALSE)
  expect_silent(.check_posterior_propriety(obs_one, plan_u))
})

test_that("character prior line types and abbreviated diagnostic types render cleanly", {
  fit <- .small_fit()
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_s3_class(plot(fit, "delta", prior = TRUE, dots_prior = list(col = "red", lty = "dashed")), "RoBTT_plot")
  expect_s3_class(plot(fit, "delta", prior = TRUE, lty = "44", dots_prior = list(lty = "22")), "RoBTT_plot")
  expect_s3_class(plot(fit, "delta", prior = TRUE, lty = 7, dots_prior = list(lty = 8)), "RoBTT_plot")
  gg <- plot(fit, "delta", prior = TRUE, plot_type = "ggplot",
             dots_prior = list(col = "red", lty = "dashed", lwd = 2))
  expect_s3_class(gg, "ggplot")
  expect_true(length(ggplot2::ggplot_build(gg)$data) > 0L)
  gg_hex <- plot(fit, "delta", prior = TRUE, plot_type = "ggplot",
                 lty = "44", dots_prior = list(lty = "22", lwd = 2))
  expect_s3_class(gg_hex, "ggplot")
  expect_silent(print(gg_hex))
  expect_error(plot(fit, "delta", prior = TRUE, dots_prior = list(lty = "invalid")), class = "RoBTT_input_error")

  expect_s3_class(diagnostics(fit, "mu", "c", show_models = 1L, plot_type = "data"), "RoBTT_plot")
  expect_s3_class(diagnostics(fit, "mu", "t", show_models = 1L, plot_type = "data"), "RoBTT_plot")
  expect_s3_class(diagnostics(fit, "mu", "d", show_models = 1L, plot_type = "data"), "RoBTT_plot")
  expect_s3_class(diagnostics(fit, "mu", "a", show_models = 1L, plot_type = "data"), "RoBTT_plot")
  expect_error(diagnostics(fit, "mu", "cat", show_models = 1L, plot_type = "data"), class = "RoBTT_input_error")
})
