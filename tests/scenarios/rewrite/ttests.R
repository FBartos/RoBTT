# Port of the four historical t-test analyses. The recorded log
# marginal likelihoods and probabilities were printed to two and three
# decimal places in tests/results/summary.models. No legacy fit is read.
library(RoBTT)

x1 <- c(1,.5,-3,2,5)
x2 <- c(0,.6,9,4,2)
cases <- list(
  default=list(x1=x1,x2=x2),
  summary=list(mean1=3,mean2=2.5,sd1=1.7,sd2=2.2,N1=10,N2=15,prior_nu=NULL),
  directional=list(x1=x1,x2=x2,
    prior_delta=prior("cauchy",list(0,1/sqrt(2)),list(0,Inf)),
    prior_rho=prior("beta",list(3,3)),
    prior_nu=prior("exponential",list(1)),
    prior_delta_null=prior("normal",list(0,.15),list(0,Inf))),
  truncated=list(x1=x1,x2=x2,truncation=list(x1=c(-4,6),x2=c(-1,10)))
)

baseline <- list(
  default=c(-24.39,-24.07,-24.97,-24.54,-24.82,-25.01,-25.43,-25.50),
  summary=c(-52.52,-53.26,-53.38,-54.13),
  directional=c(-24.24,-24.01,-24.48,-24.18,-24.40,-24.69,-24.66,-24.87),
  truncated=c(-31.39,-30.77,-31.77,-31.29)
)
probabilities <- list(
  default=c(.175,.244,.099,.152,.115,.094,.062,.058),
  summary=c(.474,.228,.202,.096),
  directional=c(.147,.186,.116,.157,.125,.094,.097,.078),
  truncated=c(.216,.400,.147,.237)
)

# Rounded component references from tests/results/summary and interpret.
inclusion <- list(default=c(.493,.591,1.212), summary=c(.424,.479),
                  directional=c(.651,.811,1.059), truncated=c(.624,1.758))
estimates <- list(default=c(.092,.517,3.055), summary=c(-.052,.530),
                  directional=c(.255,.516,3.084), truncated=c(.048,.664))

for (case in names(cases)) {
  cat("Checking",case,"\n")
  fit <- do.call(RoBTT,c(cases[[case]],list(chains=4L,iter=10000L,warmup=5000L,
                                            thin=1L,seed=1L,parallel=FALSE)))
  models <- summary(fit,type="models")$models
  print(models[c("parameter","family","logml","post_prob","BF10")])
  overall <- summary(fit,conditional=TRUE,group_estimates=TRUE)
  print(overall)
  diagnostics <- summary(fit,type="diagnostics")$diagnostics
  print(unique(diagnostics[c("component","divergences","max_mcse_logml")]))
  bf <- inclusion[[case]]
  means <- estimates[[case]]
  observed <- c(overall$estimates$Mean[1:2],
                overall$estimates_conditional$Mean[overall$estimates_conditional$parameter=="nu"])
  changes <- c(log_BF=max(abs(log(overall$components$BF10[seq_along(bf)])-log(bf))),
               mean=max(abs(observed[1:2]-means[1:2])),
               nu_mean=if (length(means)==3L) abs(observed[3L]-means[3L]) else 0,
               logml=max(abs(models$logml-baseline[[case]])),
               posterior_mass=max(abs(models$post_prob-probabilities[[case]])))
  print(changes)
  # Original bounds across 48 seeds, plus the rounding units of the
  # retained tables. Each model gets its own fresh bridge proposals.
  stopifnot(changes["logml"] < .085, changes["posterior_mass"] < .0115,
            changes["log_BF"] < .042, changes["mean"] < .0405, changes["nu_mean"] < .1105)
  if (case=="summary") {
    changed <- update(fit,prior_weights=c(2,1,2,2))
    stopifnot(identical(fit$logml,changed$logml))
  }
  panels <- lapply(c("delta","rho","nu"),function(key) prepare_tt_plot(fit,key,prior=TRUE))
  plots <- unserialize(serialize(panels,NULL))
  for (p in plots) {
    draw_tt_plot(p)
    print(draw_tt_plot(p,"ggplot"))
  }
}
