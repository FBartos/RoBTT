# Cross-check the Stan target including all constants and support
# Jacobians against independent scalar probability calculations.
.reference_target <- function(data, model, z) {
  x <- stats::setNames(data$reference,names(model$laws))
  joint <- 0
  for (j in seq_along(z)) {
    k <- data$index[j]
    law <- model$laws[[k]]
    lo <- law$lower
    hi <- law$upper
    jac <- 0
    if (is.finite(lo) && is.finite(hi)) {
      p <- stats::plogis(z[j])
      x[k] <- lo + (hi-lo)*p
      jac <- log((hi-lo)*p*(1-p))
    } else if (is.finite(lo)) {
      x[k] <- lo + exp(z[j])
      jac <- z[j]
    } else if (is.finite(hi)) {
      x[k] <- hi - exp(z[j])
      jac <- z[j]
    } else x[k] <- z[j]
    lp <- switch(law$distribution, flat=0, inverse_variance=-log(x[k]),
                 BayesTools::bt_log_density(law,x[k]))
    joint <- joint + lp + jac
  }
  df <- if (model$family=="student") 2+x[["nu"]] else Inf
  sd <- sqrt(x[["sigma2"]]/(2*c(x[["rho"]],1-x[["rho"]])))
  pooled <- sqrt(stats::weighted.mean(sd^2, data$N))
  mean <- x[["mu"]] + c(-1,1)*x[["delta"]]*pooled/2
  scale <- if (is.finite(df)) sd * sqrt((df-2)/df) else sd
  for (j in 1:2) {
    y <- if (j==1L) c(-.3,.1,.4,.7) else c(.1,.45,.6,.7,.95)
    limits <- data$window[j,]
    if (!data$bounded[j,1]) limits[1] <- -Inf
    if (!data$bounded[j,2]) limits[2] <- Inf
    kept <- diff(stats::pt((limits-mean[j])/scale[j],df))
    joint <- joint + sum(stats::dt((y-mean[j])/scale[j],df,log=TRUE)) -
      length(y)*log(scale[j]*kept)
  }
  unname(joint)
}

test_that("compiled Normal and Student targets include interval, prior and chart constants", {
  models <- .plan(
    prior("t",list(.1,.6,3),list(-.5,1.3)),prior("beta",list(2,3)),
    prior("exponential",list(1.3)), prior("point", list(.05)), prior("point", list(.4)),
    prior_none(), prior("normal",list(.2,.6),list(-Inf,1.5)), prior("invgamma",list(4,3)),TRUE)
  fixed <- .plan(prior("uniform",list(-.4,.9),list(-.1,.8)),prior("gamma",list(1,1),list(0,1)),
                 prior("point",list(3)),NULL,NULL,NULL,prior("cauchy",list(0,1)),
                 prior("lognormal",list(0,.5)),TRUE)
  trunc <- list(x1=c(-.6,.9),x2=c(0,Inf))
  obs <- .observations(c(-.3,.1,.4,.7),c(.1,.45,.6,.7,.95),NULL,NULL,NULL,NULL,NULL,NULL,trunc)
  settings <- .settings(1,150,100,1,FALSE,set_control(),NULL,"all",123,TRUE)
  previous <- NULL
  for (m in c(models[c(1,7,8)],fixed)) {
    data <- .stan_data(obs,m)
    fit <- .quiet_stan(.stan_sample(data,m,settings,123))
    score <- .stan_target(fit)
    points <- list(.initial_z(data,m)$z, seq(-.7,.4,length.out=data$P))
    for (z in points) {
      expect_equal(score(z),.reference_target(data,m,z),tolerance=1e-7)
    }
    batch <- attr(score, "bt_batch", exact=TRUE)
    if (is.null(batch)) {
      expect_false(is.function(tryCatch(fit@.MISC$stan_fit_instance$log_prob, error=function(e) NULL)))
      next
    }
    rows <- do.call(rbind, points)
    colnames(rows) <- sprintf("z[%d]", seq_len(data$P))
    expect_identical(batch(rows), vapply(points, score, 0))
    expect_identical(batch(rows[2, , drop=FALSE]), score(points[[2]]))
    invalid <- rows[1, -1, drop=FALSE]
    expect_error(score(invalid[1, ]))
    expect_error(batch(invalid))

    # A new fit must not take over a previous fit's scoring method.
    if (!is.null(previous)) {
      expect_identical(previous$batch(previous$rows), previous$values)
    }
    previous <- list(batch=batch, rows=rows, values=vapply(points, score, 0))

    # Hide the instance during lookup only. The public method still needs
    # the live fit when evaluating a draw.
    copy <- fit
    copy@.MISC <- new.env(parent=emptyenv())
    fallback <- .stan_target(copy)
    expect_null(attr(fallback, "bt_batch", exact=TRUE))
    copy@.MISC$stan_fit_instance <- fit@.MISC$stan_fit_instance
    expect_identical(fallback(points[[1]]), score(points[[1]]))
  }
})

test_that("summary likelihood and raw Normal records share the same target", {
  x <- c(1,2,-1,.5)
  y <- c(-.5,0,.7,1.6,.8)
  a <- .observations(x,y,NULL,NULL,NULL,NULL,NULL,NULL,NULL)
  b <- .observations(NULL,NULL,mean(x),mean(y),stats::sd(x),stats::sd(y),4,5,NULL)
  m <- .plan(NULL,NULL,NULL,prior_none(),prior_none(),prior_none(),NULL,NULL,FALSE)[[1L]]
  expect_equal(.stan_data(a,m),.stan_data(b,m),tolerance=1e-12)

  # Integrate flat mu then 1 / sigma^2 analytically for the no-effect
  # equal-variance model. The same common prior constants apply.
  n <- length(c(x,y))
  shape <- (n-1)/2
  rss <- (n-1)*stats::var(c(x,y))
  exact <- -.5*log(n) + lgamma(shape) - shape*log(pi*rss)
  f <- .quiet_fit(RoBTT(x,y,prior_delta=NULL,prior_rho=NULL,prior_nu=NULL,seed=93,
                        chains=2,iter=1600,warmup=500,control=set_control(method="warp3",repetitions=2)))
  expect_lt(abs(f$logml[[1]]-exact),.07)
  expect_true(all(.results(f)[[1]]$bridge$converged))
  expect_true(all(is.finite(.results(f)[[1]]$bridge$mcse_logml)))
})

test_that("a fixed excess degree is transformed once under truncated prediction", {
  fit <- .quiet_fit(RoBTT(c(-.3,.1,.4,.7),c(.1,.45,.6,.7,.95),
                    truncation=list(x1=c(-.6,.9),x2=c(0,Inf)),prior_delta=NULL,prior_rho=NULL,
                    prior_nu=prior("point",list(3)),prior_nu_null=NULL,
                    chains=1,iter=500,warmup=250,seed=48))
  expect_true(all(as.matrix(tt_samples(fit,"nu"))==5))
  pred <- predict(fit,n=150,seed=16)
  expect_true(all(pred[,1]>=-.6 & pred[,1]<=.9 & pred[,2]>=0))
  expect_identical(pred,predict(fit,n=150,seed=16))
})
