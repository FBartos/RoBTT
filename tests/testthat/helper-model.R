# Very short Stan probes are used to access the compiled target. They
# are not posterior references. Check the warning provenance explicitly.
.quiet_stan <- function(expr) {
  withCallingHandlers(expr,warning=function(w) {
    if (grepl("ESS|R-hat|divergent|treedepth|E-BFMI|pairs\\(", conditionMessage(w), ignore.case=TRUE)) {
      invokeRestart("muffleWarning")
    }
  })
}

.quiet_fit <- function(expr) {
  withCallingHandlers(expr,RoBTT_diagnostic=function(w) {
    expect_true(any(lengths(w$issues)>0))
    invokeRestart("muffleWarning")
  })
}

.small_fit <- local({
  stored <- NULL
  function() {
    if (is.null(stored)) {
      stored <<- .quiet_fit(RoBTT(c(1,.5,-3,2,5),c(0,.6,9,4,2),chains=2,iter=600,warmup=300,
                                 thin=2,seed=1L))
    }
    stored
  }
})
