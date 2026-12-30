test_that("the model space separates roles from parameter values", {
  setup <- check_setup(models=TRUE,silent=TRUE,
                       prior_delta=prior("point", list(0), prior_weights=3),
                       prior_delta_null=prior("normal", list(0,.1)))
  expect_equal(setup$components$prior_prob, c(.75,.5,.5))
  expect_equal(nrow(setup$models),8L)
  expect_equal(setup$models$family,rep(c("normal","student"),4L))
  expect_equal(sum(setup$models$prior_prob),1)
  expect_equal(names(as.data.frame(setup))[1:2],c("component","parameter"))
  expect_error(check_setup(prior_rho=prior("point",list(0))),class="RoBTT_input_error")
  expect_warning(check_setup(prior_sigma2=prior("normal",list(0,1)),silent=TRUE),class="RoBTT_truncated_prior")
  expect_error(check_setup(prior_delta=NULL,prior_delta_null=NULL),class="RoBTT_input_error")
})

test_that("each occurrence has the same joint model, iteration, means, SDs and effect", {
  fit <- .small_fit()
  expect_true(is.RoBTT(fit))
  all <- tt_samples(fit)
  x <- as.matrix(all)
  info <- BayesTools::bt_sample_info(all)
  expect_equal(nrow(x), 8L*2L*150L)
  expect_equal(info$iteration[1:4], c(301,303,305,307))
  expect_equal(sum(exp(info$log_weight)),1,tolerance=1e-10)
  expect_equal(x[,"mu[2]"]-x[,"mu[1]"], x[,"delta"]*x[,"pooled_sigma"],tolerance=1e-10)
  expect_equal(x[,"mu[2]"]+x[,"mu[1]"], 2*x[,"mu"],tolerance=1e-10)
  expect_equal(x[,"sigma[2]"]/x[,"sigma[1]"],exp(rho2logsdr$fun(x[,"rho"])),tolerance=1e-10)
  expect_equal(x[,"pooled_sigma"]^2, (x[,"sigma[1]"]^2+x[,"sigma[2]"]^2)/2)
  normal <- vapply(fit$plan,function(m) m$family=="normal",TRUE)
  expect_equal(sum(exp(info$log_weight)[is.infinite(x[,"nu"])]),sum(fit$posterior_weight[normal]))
  expect_true(all(BayesTools::bt_sample_masks(all)$atom[,"nu"]==is.infinite(x[,"nu"])))
  student <- tt_samples(fit,"nu",event="student")
  expect_true(all(is.finite(as.matrix(student)) & as.matrix(student)>2))
  expect_true(all(is.infinite(as.matrix(tt_samples(fit,"nu",event="normal")))))

  display <- tt_samples(fit,n=300L,seed=852L)
  origin <- BayesTools::bt_sample_info(display)
  for (m in unique(origin$model)) {
    rows <- which(origin$model==m)
    model <- as.matrix(.results(fit)[[m]]$source)
    expect_equal(as.matrix(display)[rows,,drop=FALSE],
                 model[origin$source[rows],colnames(x),drop=FALSE])
  }
  expect_error(BayesTools::bt_join_samples(BayesTools::bt_samples(all,"delta",event="delta"),
                                          BayesTools::bt_samples(all,"rho",event="rho")),
               class="bt_incompatible_samples")
})

test_that("ensemble and conditional summaries use exact posterior model masses", {
  fit <- .small_fit()
  result <- summary(fit,group_estimates=TRUE,conditional=TRUE)
  table <- as.data.frame(result)
  expect_equal(table, data.frame(result))
  expect_identical(names(table)[1:2],c("component","parameter"))
  expect_true(all(c("CI_0.025","CI_0.975","Median","Mean","BF10") %in% names(table)))
  expect_true(is.infinite(result$estimates$Mean[3L]))
  expect_true(is.finite(result$estimates_conditional$Mean[3L]))
  for (j in 1:3) {
    id <- names(.components)[j]
    active <- vapply(fit$plan, function(m) m$active[[id]], TRUE)
    probabilities <- fit$posterior_weight
    expected <- sum(probabilities[active])/sum(probabilities[!active])
    expect_equal(result$components$BF10[j],expected)
    expect_equal(summary(fit,logBF=TRUE,BF01=TRUE)$components$log_BF01[j],-log(expected))
  }
  expect_equal(nrow(summary(fit,type="models")$models),8L)
  expect_equal(nrow(as.data.frame(summary(fit,type="individual"))),8L*6L)
  expect_true(inherits(summary(fit,type="d")$diagnostics, "bt_table"))
  expect_true(all(c("component","parameter","R_hat","ESS","divergences") %in%
                    colnames(summary(fit,type="d")$diagnostics)))
  msgs <- suppressWarnings(check_RoBTT(fit))
  expect_true(is.null(msgs) || is.character(msgs))
  txt <- interpret(fit)
  expect_true(is.character(txt) && length(txt) == 1L)
  expect_true(grepl("BF_10", txt, fixed = TRUE))
  expect_true(grepl("BF^rho", txt, fixed = TRUE))
  expect_true(grepl("BF^nu", txt, fixed = TRUE))
  expect_equal(unname(stats::coef(fit)),result$estimates$Mean[1:2])
})

test_that("reweighting, compact storage, prediction and refits preserve declared roles", {
  fit <- .small_fit()
  weights <- rep(c(0,1),4L)
  alternative <- .quiet_fit(update(fit,prior_weights=weights,save="min"))
  expect_identical(fit$logml,alternative$logml)
  expect_null(.results(alternative)[[1L]]$coordinates)
  expect_s3_class(.results(fit)[[1L]]$coordinates, "bt_draws")
  restored <- unserialize(serialize(alternative,NULL))
  expect_equal(as.matrix(tt_samples(restored)),as.matrix(tt_samples(fit,event="student")))
  expect_equal(as.data.frame(summary(restored)),as.data.frame(summary(alternative)))
  expect_true(all(is.finite(as.matrix(tt_samples(restored,"nu")))))
  joined <- BayesTools::bt_join_samples(tt_samples(restored,"mu[1]"),tt_samples(restored,"mu[2]"))
  expect_equal(as.matrix(joined),as.matrix(tt_samples(restored,c("mu[1]","mu[2]"))))
  expect_true(is.na(summary(restored)$components$BF10[3L]))
  expect_error(update(restored,save="all"),class="RoBTT_storage_error")
  expect_error(update(fit,prior_weights=rep(0,8L)),class="RoBTT_input_error")
  expect_error(update(fit,prior_weights=-weights),class="RoBTT_input_error")
  legacy <- structure(list(),class="RoBTT")
  expect_false(is.RoBTT(legacy))
  expect_error(summary(legacy), class="RoBTT_refit_required")
  expect_error(predict(legacy), class="RoBTT_refit_required")
  set.seed(91)
  old <- .Random.seed
  pred <- predict(restored,n=80L,seed=2L)
  expect_identical(.Random.seed,old)
  expect_equal(dim(pred),c(80L,2L))
  paired <- predict(restored,n=80L,seed=2L,type="parameters")
  expect_identical(attr(pred,"source"),BayesTools::bt_sample_info(paired))
})

test_that("window exclusions retain the observed sample size and sufficient statistics", {
  expect_warning(kept <- .observations(c(-5,.3,.4),c(-2,.4,.7),NULL,NULL,NULL,NULL,NULL,NULL,
                                     list(x=c(0,1))),class="RoBTT_trimmed")
  expect_identical(kept$removed,c(1L,1L))
  expect_equal(kept$average,c(.35,.55))
  expect_equal(kept$ss,c(.005,.045))
  expect_equal(.window(list(sigma=1), list(-1:0,1:2))[1,],.5+c(-1,1)*stats::sd(-1:2))
  expect_error(.window(list(sigma1=1,x=c(-2,2))),class="RoBTT_input_error")
  expect_error(RoBTT(mean1=1,mean2=2,sd1=1,sd2=1,N1=10,N2=12),class="RoBTT_input_error")
  expect_error(RoBTT(1:3,2:4,mean1=1),class="RoBTT_input_error")
  expect_error(RoBTT(1:3,2:4,iter=100,warmup=100),class="RoBTT_input_error")
  expect_error(RoBTT(1:3,2:4,prior_nu=prior("point",list(0))),class="RoBTT_input_error")
  expect_error(set_control(adapt_delta=1),class="RoBTT_input_error")
  expect_error(set_convergence_checks(max_Rhat=.5),class="RoBTT_input_error")
})
