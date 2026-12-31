test_that("a retained Student sample has the joint density from quadrature", {
  y <- list(c(-.9, -.1, .2), c(.1, .4, .9, 1.1, 1.3, 1.8))
  limits <- list(x1=c(-1, .3), x2=c(0, 2))
  obs <- .observations(y[[1]], y[[2]], NULL, NULL, NULL, NULL, NULL, NULL, limits)
  # Variances 1 and 3 give precision share 3/4, harmonic mean 3/2
  # and pooled variance (3 * 1 + 6 * 3) / 9. The mean difference is one.
  model <- .plan(prior("point", list(sqrt(3/7))),
                 prior("beta", list(3, 2), list(.25, .875)),
                 prior("point", list(3)), NULL, NULL, NULL,
                 prior("uniform", list(-2, 2)), prior("exponential", list(2)), TRUE)[[1]]
  settings <- .settings(1, 150, 100, 1, FALSE, set_control(), NULL, "all", 28, TRUE)
  fit <- .quiet_stan(.stan_sample(.stan_data(obs, model), model, settings, 28))
  # Only mu, v and rho are free. The two logistic fractions are 1/2 and 4/5.
  z <- c(0, log(1.5), log(4))
  jacobian <- 1 * 1.5 * .1
  beta_mass <- stats::integrate(function(r) stats::dbeta(r, 3, 2), .25, .875)$value
  density <- .25 * stats::dexp(1.5, 2) * stats::dbeta(.75, 3, 2) / beta_mass
  for (g in 1:2) {
    location <- c(-.5, .5)[g]
    scale <- c(sqrt(3/5), sqrt(9/5))[g]
    f <- function(x) stats::dt((x - location)/scale, 5)/scale
    kept <- stats::integrate(f, limits[[g]][1], limits[[g]][2], rel.tol=1e-12)$value
    density <- density * prod(f(y[[g]]) / kept)
  }
  expect_equal(.stan_target(fit)(z), log(density * jacobian), tolerance=1e-8)
})

test_that("predictive draws invert the integrated retained density in both tails", {
  # Compare probabilities at the generated values, without a Monte Carlo tolerance.
  set.seed(351)
  u <- stats::runif(2)
  set.seed(351)
  x <- .predict_group(c(-1, 2), c(2, 1), c(6, Inf), c(0, 1))
  retained_cdf <- function(f, at) {
    area <- function(b) stats::integrate(f, 0, b, rel.tol=1e-12)$value
    area(at) / area(1)
  }
  student <- function(y) stats::dt((y+1)/sqrt(8/3), 6)/sqrt(8/3)
  normal <- function(y) stats::dnorm(y, 2, 1)
  # The first window is reflected, reversing the uniform rank.
  expect_equal(c(retained_cdf(student, x[1]), retained_cdf(normal, x[2])),
               c(1-u[1], u[2]), tolerance=1e-10)
})

test_that("inclusion evidence is the change in odds under unequal model weights", {
  w <- c(1, 3, 2, 4)/10
  evidence <- c(5, 1, 7, 3)
  active <- c(TRUE, FALSE, TRUE, FALSE)
  # Prior odds 3:7, posterior odds (5+14):(3+12).
  change <- (19/15) / (3/7)
  expect_equal(.bayes_factor(active, w, log(evidence), FALSE, FALSE), change)
})
