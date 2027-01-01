# Keep individual evidence and posterior source rows unchanged across
# model-level PSOCK dispatch. The small test budget is for reproducibility.
library(RoBTT)
compare_dispatch <- function() {
  old <- RoBTT.options(max_cores=2L)
  on.exit(do.call(RoBTT.options,old))
  run <- function(parallel) {
    RoBTT(x1=c(.1,.2,.3,.4,.5), x2=c(.3,.4,.5,.4,.6),
          prior_delta=NULL, prior_rho=NULL, chains=1L, iter=600L,
          warmup=300L, seed=220L, parallel=parallel)
  }
  serial <- run(FALSE)
  workers <- run(TRUE)
  print(data.frame(serial=serial$logml, parallel=workers$logml))
  stopifnot(identical(serial$logml, workers$logml),
            identical(as.matrix(tt_samples(serial)), as.matrix(tt_samples(workers))))
  invisible(workers)
}
compare_dispatch()
