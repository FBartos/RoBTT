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
