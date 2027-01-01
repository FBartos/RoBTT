test_that("quantile requests survive scientific formatting and keep their numeric order", {
  fit <- .small_fit()
  x <- as.matrix(tt_samples(fit, "delta"))[,1]
  w <- exp(BayesTools::bt_sample_info(tt_samples(fit,"delta"))$log_weight)
  index <- order(x)
  cdf <- cumsum(w[index] / sum(w))
  for (scientific in c(0L,-5L,9L)) {
    old <- options(scipen=scientific)
    on.exit(options(old), add=TRUE)
    probs <- c(1e-4,.9999,.5,.025,.975)
    table <- summary(fit,probs=probs,conditional=TRUE,group_estimates=TRUE)
    keys <- c("CI_1e-04","CI_0.9999","CI_0.5","CI_0.025","CI_0.975")
    for (out in list(table$estimates,table$estimates_group,table$estimates_conditional)) {
      expect_true(all(keys %in% colnames(out)))
      expect_equal(out$Median,out[[keys[3L]]])
    }
    delta <- table$estimates[table$estimates$parameter=="delta", keys]
    expected <- vapply(probs,function(p) x[index[which(cdf>=p)[1L]]],0)
    expect_equal(unname(unlist(delta)),expected)
    options(old)
  }
  expect_identical(colnames(as.matrix(tt_samples(fit,quantities=NULL))), .quantities)
})

test_that("a retry has new reproducible streams while metadata updates preserve fit settings", {
  # Require more effective samples than available so component retries
  # are deterministic, regardless of the Stan platform diagnostics.
  invisible(utils::capture.output({
    f <- .quiet_fit(RoBTT(c(-.3,.1,.4,.7), c(.1,.45,.6,.7,.95),
      prior_delta=NULL, prior_rho=NULL, prior_nu=NULL,
      chains=2L, iter=350L, warmup=200L, seed=17L, silent=FALSE,
      convergence_checks=set_convergence_checks(min_ESS=1e6)))
  }))
  expect_true(all(lengths(f$problems)>0))
  keep <- .quiet_fit(update(f, prior_weights=1))
  expect_false(keep$settings$silent)
  expect_identical(keep$storage,f$storage)
  check <- .quiet_fit(update(f,refit_failed=FALSE,convergence_checks=NULL))
  expect_null(check$settings$convergence_checks)
  expect_identical(check$storage,f$storage)
  retry <- .quiet_fit(update(f, refit_failed=TRUE,silent=TRUE))
  repeat_retry <- .quiet_fit(update(f, refit_failed=TRUE,silent=TRUE))
  next_retry <- .quiet_fit(update(retry))
  expect_equal(retry$storage[[1L]]$seed,19L)
  expect_equal(next_retry$storage[[1L]]$seed,21L)
  expect_false(identical(as.matrix(tt_samples(f)),as.matrix(tt_samples(retry))))
  expect_identical(as.matrix(tt_samples(retry)),as.matrix(tt_samples(repeat_retry)))
  compact <- .quiet_fit(update(f,refit_failed=FALSE,save="min",silent=TRUE))
  expect_error(update(compact,save="all",refit_failed=FALSE),class="RoBTT_storage_error")
  full <- .quiet_fit(update(compact,save="all",iter=400L,warmup=200L))
  expect_identical(full$settings$save,"all")
  expect_true(full$storage[[1L]]$bridge$converged)
  expect_s3_class(full$storage[[1L]]$coordinates,"bt_draws")
  expect_equal(nrow(as.matrix(tt_samples(full))),400L)
  set.seed(81L)
  unseeded <- .quiet_fit(update(full,seed=NULL))
  expect_null(unseeded$settings$seed)
  expect_false(identical(as.matrix(tt_samples(full)),as.matrix(tt_samples(unseeded))))
})

test_that("selective retry keeps untouched components and assigns a disjoint stream", {
  fit <- .small_fit()
  settings <- .quiet_fit(update(fit, convergence_checks=NULL, refit_failed=FALSE))$settings
  results <- fit$storage
  for (i in seq_along(results)) {
    results[[i]]$messages <- character()
    results[[i]]$diagnostics$divergences <- results[[i]]$diagnostics$depth <- 0L
  }
  results[[2L]]$messages <- "Test retry"
  original <- .quiet_fit(.assemble(fit$call,fit$observations,fit$plan,fit$prior_weight,results,settings))
  next_fit <- .quiet_fit(update(original))
  expect_identical(next_fit$storage[-2L],original$storage[-2L])
  expect_equal(next_fit$storage[[2L]]$seed, results[[2L]]$seed + 2*length(results))
  expect_false(identical(next_fit$storage[[2L]]$logml, results[[2L]]$logml))
  compact <- .quiet_fit(update(original, save="min", refit_failed=FALSE))
  expect_error(update(compact, save="all", refit_failed=TRUE), class="RoBTT_storage_error")
})

test_that("decisive fits retain log weights and can generate a joint predictive sample", {
  fit <- .quiet_fit(RoBTT(mean1=0, mean2=4, sd1=1, sd2=1, N1=500, N2=500,
                          prior_nu=NULL, prior_rho=NULL, chains=2L, iter=400L,
                          warmup=200L, seed=1L))
  expect_equal(unname(fit$posterior_weight), c(0,1))
  full <- BayesTools::bt_sample_info(tt_samples(fit))
  expect_true(all(is.finite(full$log_weight)))
  expect_warning(display <- tt_samples(fit, n=50L, seed=1L), class="BayesTools_sampling_resolution")
  expect_warning(prediction <- predict(fit, n=50L, seed=1L), class="BayesTools_sampling_resolution")
  expect_equal(dim(prediction), c(50L,2L))
  expect_true(all(is.finite(prediction)))
  expect_true(all(BayesTools::bt_sample_info(display)$model==2L))
  expect_true(all(attr(prediction,"source")$model==2L))
})

test_that("only finite window limits change defaults and setup validates the same specification", {
  unrestricted <- list(x=c(-Inf,Inf))
  setup <- check_setup(models=TRUE,silent=TRUE)
  test <- check_setup(truncation=unrestricted,models=TRUE,silent=TRUE)
  expect_identical(test,setup)
  expect_equal(nrow(check_setup(truncation=list(sigma=2),models=TRUE,silent=TRUE)$models),4L)
  for (bad in list(FALSE,"nonsense",list(x=c(1,1)),list(x1=c(-1,1)),
                   list(sigma=0),list(sigma1=1,sigma2=NA_real_))) {
    expect_error(check_setup(truncation=bad,silent=TRUE),class="RoBTT_input_error")
  }
  expect_error(RoBTT(c(1,1),c(2,3),truncation=unrestricted),class="RoBTT_input_error")
  ordinary <- function(window) .quiet_fit(RoBTT(c(-.3,.1,.4,.7),c(.1,.45,.6,.7,.95),
    prior_delta=NULL,prior_rho=NULL,truncation=window,
    chains=1L,iter=400L,warmup=200L,seed=13L))
  previous <- ordinary(NULL)
  current <- ordinary(unrestricted)
  expect_identical(current$plan,previous$plan)
  expect_identical(current$logml,previous$logml)
  expect_identical(as.matrix(tt_samples(current)),as.matrix(tt_samples(previous)))
})

test_that("both precision tails retain the same normalized target under group reflection", {
  # The groups and the midpoint are equal, and the continuous symmetric
  # Beta prior is non-flat. Test the likelihood and both sides of the Jacobian.
  obs <- .observations(c(-1,0,1),c(-1,0,1),NULL,NULL,NULL,NULL,NULL,NULL,NULL)
  model <- .plan(NULL,prior("beta",list(2,2)),prior("point",list(3)),
                 prior_none(),NULL,NULL,NULL,NULL,FALSE)[[1L]]
  data <- .stan_data(obs,model)
  settings <- .settings(1,150,100,1,FALSE,set_control(),NULL,"all",123,TRUE)
  fit <- .quiet_stan(.stan_sample(data,model,settings,123))
  score <- .stan_target(fit)
  for (x in c(37,50)) {
    z <- .initial_z(data,model)$z
    z[data$index==4] <- x
    upper <- score(z)
    expect_true(is.finite(upper))
    expect_true(all(is.finite(rstan::grad_log_prob(fit,z,adjust_transform=FALSE))))
    z[data$index==4] <- -x
    expect_equal(upper,score(z),tolerance=1e-9)
  }
})

test_that("joint plot dispatch does not require the originating fit", {
  panel <- BayesTools::bt_prepare_plot(.small_fit(),parameter="delta",prior=TRUE)
  expect_s3_class(panel, "bt_plot_spec")
  restored <- unserialize(serialize(panel,NULL))
  graph <- BayesTools::bt_draw_plot(restored,plot_type="ggplot")
  expect_s3_class(graph,"ggplot")
  expect_error(draw_tt_plot(restored, "ggplot", dots_prior=list("red")), class="RoBTT_input_error")
  expect_error(draw_tt_plot(restored, "ggplot", dots_prior=list(col="red",col="blue")),
               class="RoBTT_input_error")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_s3_class(BayesTools::bt_draw_plot(restored),"bt_plot_spec")
})
