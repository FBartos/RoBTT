\name{prepare_tt_plot}
\alias{plot.RoBTT}
\alias{prepare_tt_plot}
\alias{draw_tt_plot}
\alias{diagnostics}
\alias{diagnostics.RoBTT}
\alias{diagnostics_trace}
\alias{diagnostics_trace.RoBTT}
\alias{diagnostics_autocorrelation}
\alias{diagnostics_autocorrelation.RoBTT}
\alias{diagnostics_density}
\alias{diagnostics_density.RoBTT}
\title{Prepare and display t-test posterior and diagnostic plots}
\description{
Construct a serializable BayesTools plot specification.
A second R process can draw it without the original fit, data or sampling engine.
}
\usage{
prepare_tt_plot(object, parameter = "delta", kind = "posterior",
  transform_rho = FALSE, conditional = FALSE, prior = FALSE,
  show_models = NULL, lags = 30L, title = TRUE)
draw_tt_plot(data, plot_type = "base", dots_prior = NULL, ...)

\method{plot}{RoBTT}(x, parameter = "delta", transform_rho = FALSE,
  conditional = FALSE, plot_type = "base", prior = FALSE, dots_prior = NULL, ...)

\method{diagnostics}{RoBTT}(fit, parameter, type, show_models = NULL, lags = 30L,
  title = is.null(show_models) || length(show_models) > 1L, plot_type = "base", ...)
\method{diagnostics_trace}{RoBTT}(fit, parameter = NULL, show_models = NULL,
  title = is.null(show_models) || length(show_models) > 1L, ...)
\method{diagnostics_density}{RoBTT}(fit, parameter = NULL, show_models = NULL,
  title = is.null(show_models) || length(show_models) > 1L, ...)
\method{diagnostics_autocorrelation}{RoBTT}(fit, parameter = NULL, show_models = NULL, lags = 30L,
  title = is.null(show_models) || length(show_models) > 1L, ...)
}
\arguments{
\item{x,object,fit}{Current \code{\link{RoBTT}} fit.}
\item{parameter}{One quantity from \code{\link{tt_samples}}.
Diagnostic functions accept \code{"sigma"} for \code{"pooled_sigma"}.}
\item{data}{A result of \code{prepare_tt_plot()}.}
\item{type,kind}{Diagnostic \code{"trace"}, \code{"density"} or
\code{"autocorrelation"}. The preparation function also supports \code{"posterior"}.}
\item{transform_rho}{Display log group-two to group-one SD ratio.}
\item{conditional}{Select the corresponding alternative hypothesis.}
\item{prior}{Overlay the proper prior for delta, rho or nu.}
\item{show_models}{Distinct component indices to display. Fixed coordinates
have no diagnostic curve.}
\item{lags}{Maximum autocorrelation lag.}
\item{title}{Include a panel title.}
\item{plot_type}{Use \code{"base"} or \code{"ggplot"}. Plot and diagnostic
functions also accept \code{"data"} to return the prepared panel.}
\item{dots_prior}{Named list of prior settings (\code{col}, \code{lty},
\code{lwd}, \code{col.fill}).}
\item{...}{Plot settings of \code{BayesTools::bt_draw_plot()}, such as
\code{main}, \code{xlab}, \code{ylab}, \code{xlim}, \code{ylim}, \code{col},
\code{lty}, \code{lwd} and \code{legend}.}
}
\value{
Preparation returns a \code{bt_plot_spec}, or a named
\code{bt_plot_collection} for diagnostics of several models. Drawing returns a
ggplot object, or a collection of them, and invisibly returns the drawn
specification for base graphics.
}
\details{
\code{BayesTools::bt_prepare_plot()} and \code{BayesTools::bt_draw_plot()}
accept the fit and the specification.

Continuous posterior densities are kernel estimates for visual use only.
Their component contributions are multiplied by posterior model probabilities.
Structural masses are derived from the declared laws and use the probability
axis. The Normal models have an infinite nu, drawn at the axis label \code{Inf}. The prior overlay uses the law's analytical density, including the
inverse Jacobian on the log SD-ratio scale.
}
