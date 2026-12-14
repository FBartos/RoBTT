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
  expect_equal(panels[[1]]$atoms$x,0)
  expect_true(is.infinite(panels[[2]]$atoms$x))
  expect_equal(panels[[2]]$atoms$posterior,1-summary(fit)$components$post_prob[3])
  expect_equal(panels[[2]]$atoms$prior,.5)
  expect_null(panels[[3]]$atoms)
  line <- panels[[1]]$curves
  x <- line$axis_x[line$curve=="prior"]
  rho <- stats::plogis(2*x)
  expect_equal(line$ordinate[line$curve=="prior"],rho*(1-rho),tolerance=1e-8)
  expect_error(diagnostics_trace(fit,"nu",show_models=1),class="RoBTT_diagnostic_error")
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  for (data in unserialize(serialize(panels,NULL))) {
    expect_identical(draw_tt_plot(data),data)
    expect_true(inherits(draw_tt_plot(data,"ggplot"),"ggplot"))
  }
})
