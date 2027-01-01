test_that("autocorrelations use centered lag products within each chain", {
  fit <- .small_fit()
  panel <- diagnostics_autocorrelation(fit, "delta", show_models=7, lags=30, plot_type="data")
  source <- fit$storage[[7L]]$source
  chains <- split(as.matrix(source)[,"delta"], BayesTools::bt_sample_info(source)$chain)
  expect_length(panel$layers, length(chains))
  for (i in seq_along(chains)) {
    z <- chains[[i]] - mean(chains[[i]])
    expected <- vapply(0:30, function(k) {
      j <- seq_len(length(z) - k)
      sum(z[j] * z[j + k]) / sum(z^2)
    }, 0)
    data <- panel$layers[[i]]$data
    expect_equal(data$x, 0:30)
    expect_equal(data$y, expected, tolerance=1e-12)
  }
})
