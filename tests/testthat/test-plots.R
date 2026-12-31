test_that("panels replay without sampling or consulting a live fit", {
  fit <- .small_fit()
  panels <- list(
    plot(fit,"rho",transform_rho=TRUE,prior=TRUE,plot_type="data"),
    plot(fit,"nu",prior=TRUE,plot_type="data"),
    prepare_tt_plot(fit,"delta",conditional=TRUE),
    diagnostics_trace(fit,"mu",show_models=2,plot_type="data"),
    diagnostics_autocorrelation(fit,"delta",show_models=7,plot_type="data"),
    diagnostics_density(fit,"sigma",show_models=1,plot_type="data")
  )
  layer <- function(panel, type, role) {
    hit <- Filter(function(z) z$type==type && z$role==role, panel$layers)
    if (length(hit)) hit[[1L]]$data
  }
  expect_equal(layer(panels[[1]],"spike","posterior")$x,0)
  # The Normal limit is the last tick, beyond every finite nu on display.
  axis <- panels[[2]]$axes$x
  spike <- layer(panels[[2]],"spike","posterior")
  expect_equal(spike$x,max(axis$fixed_ticks))
  expect_identical(tail(axis$fixed_labels,1),"Inf")
  expect_lt(max(layer(panels[[2]],"line","posterior")$x),spike$x)
  expect_equal(spike$mass,1-summary(fit)$components$post_prob[3])
  expect_equal(layer(panels[[2]],"spike","prior")$mass,.5)
  expect_null(layer(panels[[3]],"spike","posterior"))
  line <- layer(panels[[1]],"line","prior")
  rho <- stats::plogis(2*line$x)
  expect_equal(line$y,rho*(1-rho),tolerance=1e-8)
  expect_error(diagnostics_trace(fit,"nu",show_models=1),class="RoBTT_diagnostic_error")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  for (data in unserialize(serialize(panels,NULL))) {
    expect_s3_class(draw_tt_plot(data),"bt_plot_spec")
    expect_true(inherits(draw_tt_plot(data,"ggplot"),"ggplot"))
  }
})

test_that("densities end at the limits of the priors", {
  fit <- .quiet_fit(RoBTT(c(1,.5,-3,2,5), c(0,.6,9,4,2), chains=1, iter=1000, warmup=500, seed=1L, prior_delta=NULL, prior_nu=NULL,
    prior_mu=prior("normal", list(0,5), list(0,3)), prior_sigma2=prior("uniform", list(4,16)),
    prior_rho=prior("beta", list(1,1), list(.4,.8)), prior_rho_null=NULL))
  limits <- function(id, ...) range(prepare_tt_plot(fit, id, ...)$layers[[1L]]$data$x)
  expect_equal(limits("mu"), c(0,3), tolerance=1e-8)
  expect_equal(limits("sigma2"), c(4,16), tolerance=1e-8)
  expect_equal(limits("rho", transform_rho=TRUE), rho2logsdr$fun(c(.4,.8)), tolerance=1e-8)
  expect_equal(range(diagnostics_density(fit, "sigma2", plot_type="data")$layers[[1L]]$data$x), c(4,16), tolerance=1e-8)
})

test_that("the Inf tick marks the Normal spike beside fixed degrees of freedom", {
  # The prior is that of the degrees of freedom above two.
  for (df in c(3, 8.96, 30)) {
    fit <- .quiet_fit(RoBTT(c(1,.5,-3,2,5),c(0,.6,9,4,2),chains=1,iter=300,warmup=200,seed=1L,
      prior_delta=prior("normal",list(0,1)),prior_rho=NULL,prior_nu=prior("point",list(df))))
    location <- df+2
    panel <- plot(fit,"nu",prior=TRUE,plot_type="data")
    prior <- Filter(function(z) z$type=="spike" && z$role=="prior", panel$layers)[[1L]]$data
    axis <- panel$axes$x
    expect_length(prior$x,2L)
    posterior <- Filter(function(z) z$type=="spike" && z$role=="posterior", panel$layers)[[1L]]$data
    expect_equal(posterior$mass[which.max(posterior$x)],1-tail(summary(fit)$components$post_prob,1))
    expect_equal(min(prior$x),location)
    expect_equal(axis$fixed_ticks[axis$fixed_labels=="Inf"],max(prior$x))
    expect_gt(max(prior$x),max(as.numeric(head(axis$fixed_labels,-1L))))
    expect_gte(max(as.numeric(head(axis$fixed_labels,-1L))),location)
    expect_equal(axis$gap,tail(axis$fixed_ticks,2L))
  }
})
