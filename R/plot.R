# Continuous curves and structural point masses have different units.
# A drawing process needs only these numerical tables and labels.
.plot_record <- function(kind, parameter, curves, atoms=NULL, title=TRUE) {
  structure(list(kind=kind, parameter=parameter, curves=curves, atoms=atoms, title=title),
            class="RoBTT_plot")
}

.density_curve <- function(x, from, to) {
  if (length(x)<2L || !is.finite(stats::sd(x)) || stats::sd(x)==0) {
    .tt_error("A continuous posterior density is unavailable for a constant chain.", "RoBTT_diagnostic_error")
  }
  stats::density(x,from=from,to=to,n=512L)
}

.parameter_panel <- function(object, id, transform, conditional, prior) {
  .choice(id, .quantities, "parameter")
  if (transform && id!="rho") .tt_error("Use 'transform_rho' only with 'rho'.")
  if (conditional && !id %in% names(.components)) .tt_error("Only tested parameters have inclusion events.")
  if (prior && !id %in% names(.components)) .tt_error("Prior overlays are available for 'delta', 'rho' and 'nu'.")
  population <- tt_samples(object,id,event=if (conditional) id)
  info <- BayesTools::bt_sample_info(population)
  log_mass <- attr(info,"log_model_mass")
  values <- as.matrix(population)[,1L]
  fixed <- BayesTools::bt_sample_masks(population)$atom[,1L]
  if (transform) values <- rho2logsdr$fun(values)
  models <- which(is.finite(log_mass))
  prior_mass <- object$prior_weight[models] / sum(object$prior_weight[models])
  role <- if (transform) "log(sigma[2]/sigma[1])" else id
  limits <- if (transform) c(-Inf, Inf) else switch(id, rho=c(0,1), nu=c(2,Inf),
    if (id %in% c("pooled_sigma","sigma2","sigma[1]","sigma[2]")) c(0,Inf) else c(-Inf,Inf))
  finite <- values[is.finite(values)]
  range <- if (length(finite)) range(finite) else c(0,1)
  width <- diff(range)
  if (width==0) width <- max(1,abs(range[1L]))*.25
  from <- max(limits[1L], range[1L]-.15*width)
  to <- min(limits[2L], range[2L]+.15*width)
  if (from>=to) {
    from <- if (id=="nu") 2 else 0
    to <- from+1
  }
  grid <- seq(from,to,length.out=512L)
  curves <- list(posterior=numeric(length(grid)))
  if (prior) curves$prior <- numeric(length(grid))
  atoms <- list()
  for (j in seq_along(models)) {
    m <- models[j]
    rows <- info$model == m
    mass <- exp(log_mass[m])
    x <- values[rows]
    if (all(fixed[rows])) {
      if (any(x!=x[1L])) .tt_error("The declared point has inconsistent values.", "RoBTT_draw_error")
      atoms[[j]] <- data.frame(x=x[1L], posterior=mass, prior=if (prior) prior_mass[j] else NA_real_)
      next
    }
    curve <- .density_curve(x,from,to)
    curves$posterior <- curves$posterior + mass*curve$y
    if (prior) {
      law <- object$plan[[m]]$laws[[id]]
      z <- if (transform) rho2logsdr$inv(grid) else if (id=="nu") grid-2 else grid
      valid <- z>law$lower & z<law$upper
      density <- numeric(length(grid))
      density[valid] <- exp(BayesTools::bt_log_density(law,z[valid]))
      if (transform) density[valid] <- density[valid]/rho2logsdr$jac(z[valid])
      curves$prior <- curves$prior + prior_mass[j]*density
    }
  }
  atom <- NULL
  if (length(atoms)) {
    all <- do.call(rbind,atoms)
    atom <- do.call(rbind,lapply(unique(all$x),function(z) {
      i <- all$x==z
      data.frame(x=z,posterior=sum(all$posterior[i]),prior=sum(all$prior[i]))
    }))
  }
  lines <- do.call(rbind, lapply(names(curves), function(key) {
    data.frame(panel=role, curve=key, axis_x=grid, ordinate=curves[[key]])
  }))
  .plot_record("posterior",role,lines,atom)
}

.diagnostic_panel <- function(object, id, kind, show_models, lags, title) {
  if (is.null(id)) id <- "mu"
  if (identical(id,"sigma")) id <- "pooled_sigma"
  .choice(id, .quantities, "parameter")
  if (kind=="autocorrelation") lags <- .number(lags,"lags",1,integer=TRUE)
  .flag(title,"title")
  results <- .results(object)
  if (is.null(show_models)) show_models <- seq_along(results)
  if (!is.numeric(show_models) || !is.null(dim(show_models)) || anyDuplicated(show_models) ||
      !all(show_models %in% seq_along(results))) .tt_error("Select distinct model numbers for 'show_models'.")
  curves <- list()
  for (i in show_models) {
    source <- results[[i]]$source
    if (BayesTools::bt_sample_masks(source)$atom[1L,id]) next
    info <- BayesTools::bt_sample_info(source)
    draws <- as.matrix(source)[,id]
    for (j in unique(info$chain)) {
      rows <- info$chain==j
      x <- draws[rows]
      if (kind=="trace") {
        axis_x <- info$iteration[rows]
        ordinate <- x
      } else if (kind=="density") {
        curve <- .density_curve(x,min(draws),max(draws))
        axis_x <- curve$x
        ordinate <- curve$y
      } else {
        if (stats::sd(x)==0) {
          .tt_error("Autocorrelation is unavailable for a constant chain.", "RoBTT_diagnostic_error")
        }
        values <- stats::acf(x,plot=FALSE,lag.max=lags)
        axis_x <- as.numeric(values$lag)
        ordinate <- as.numeric(values$acf)
      }
      curves[[length(curves)+1L]] <- data.frame(panel=names(results)[i], curve=paste("Chain",j),
                                               axis_x=axis_x, ordinate=ordinate)
    }
  }
  if (!length(curves)) .tt_error("No selected model sampled this parameter.", "RoBTT_diagnostic_error")
  .plot_record(kind,id,do.call(rbind,curves),title=title)
}

prepare_tt_plot <- function(object, parameter="delta", kind="posterior",
                            transform_rho=FALSE, conditional=FALSE, prior=FALSE,
                            show_models=NULL, lags=30L, title=TRUE) {
  .require_fit(object)
  .choice(kind,c("posterior","trace","density","autocorrelation"),"kind")
  .flag(transform_rho,"transform_rho")
  .flag(conditional,"conditional")
  .flag(prior,"prior")
  if (kind=="posterior") {
    if (!is.null(show_models)) .tt_error("Posterior panels use the ensemble. Omit 'show_models'.")
    return(.parameter_panel(object,parameter,transform_rho,conditional,prior))
  }
  if (transform_rho || conditional || prior) .tt_error("Diagnostic panels use the untransformed chains of each model.")
  .diagnostic_panel(object,parameter,kind,show_models,lags,title)
}

.mass_message <- function(atoms) {
  if (is.null(atoms)) return(NULL)
  prior <- if (all(is.na(atoms$prior))) "" else sprintf(" (prior %.3f)",atoms$prior)
  paste(sprintf("P(%s) = %.3f%s",format(atoms$x,digits=4,trim=TRUE),atoms$posterior,prior),collapse=", ")
}

.normalize_lty <- function(x) {
  valid <- c("blank","solid","dashed","dotted","dotdash","longdash","twodash")
  convert <- function(el) {
    if (is.numeric(el) && is.finite(el) && el == floor(el) && el >= 0 && el <= .Machine$integer.max) {
      k <- as.integer(el)
      return(if (k == 0L) "blank" else valid[((k - 1L) %% 6L) + 2L])
    }
    if (is.character(el) && !is.na(el) &&
        (el %in% valid || grepl("^[1-9A-Fa-f]{2}([1-9A-Fa-f]{2}){0,3}$", el))) {
      return(el)
    }
    .tt_error("Use valid line types (nonnegative integers, named line types, or 2-8 digit hex dash patterns).")
  }
  if (!length(x) || (!is.numeric(x) && !is.character(x))) {
    .tt_error("Use valid line types (nonnegative integers, named line types, or 2-8 digit hex dash patterns).")
  }
  vapply(as.list(x), convert, "")
}

utils::globalVariables(c("axis_x","ordinate","curve","panel"))
draw_tt_plot <- function(data, plot_type="base", ..., main=NULL, xlab=NULL, ylab=NULL,
                         col=NULL, lty=1, lwd=1, dots_prior=NULL) {
  .choice(plot_type,c("base","ggplot","ggplot2"),"plot_type")
  if (!inherits(data,"RoBTT_plot")) .tt_error("Supply a panel from 'prepare_tt_plot()'.")
  if (!is.null(dots_prior) && (!is.list(dots_prior) ||
      (length(dots_prior) && (is.null(names(dots_prior)) || anyDuplicated(names(dots_prior)) ||
       !all(names(dots_prior) %in% c("col","lty","lwd")))))) {
    .tt_error("Specify prior line settings with 'col', 'lty' and 'lwd'.")
  }
  values <- data$curves
  labels <- unique(values$curve)
  colors <- if (is.null(col)) grDevices::hcl.colors(length(labels),"Dark 3") else rep_len(col,length(labels))
  types <- rep_len(.normalize_lty(lty), length(labels))
  widths <- rep_len(lwd,length(labels))
  if ("prior" %in% labels) {
    idx <- match("prior", labels)
    if (!is.null(dots_prior$col)) colors[idx] <- dots_prior$col
    types[idx] <- if (is.null(dots_prior$lty)) "dashed" else .normalize_lty(dots_prior$lty)[1L]
    if (!is.null(dots_prior$lwd)) widths[idx] <- dots_prior$lwd
  }
  if (is.null(xlab)) xlab <- switch(data$kind,trace="Iteration",autocorrelation="Lag",data$parameter)
  if (is.null(ylab)) ylab <- switch(data$kind,trace=data$parameter,autocorrelation="Autocorrelation","Density")
  if (is.null(main) && data$title) main <- paste(data$parameter,data$kind)
  message <- .mass_message(data$atoms)
  if (plot_type!="base") {
    .no_dots(...)
    return(ggplot2::ggplot(values,ggplot2::aes(x=axis_x,y=ordinate,colour=curve,linetype=curve,linewidth=curve)) +
      ggplot2::geom_line() + ggplot2::facet_wrap(~panel,scales="free_y") +
      ggplot2::scale_colour_manual(values=stats::setNames(colors,labels)) +
      ggplot2::scale_linetype_manual(values=stats::setNames(types,labels)) +
      ggplot2::scale_linewidth_manual(values=stats::setNames(widths,labels)) +
      ggplot2::labs(x=xlab,y=ylab,title=main,subtitle=message))
  }
  for (id in unique(values$panel)) {
    v <- values[values$panel==id,]
    title <- if (data$kind=="posterior" || is.null(main)) main else paste(main,id)
    graphics::plot(v$axis_x,v$ordinate,type="n",xlab=xlab,ylab=ylab,main=title,sub=message,...)
    for (j in seq_along(labels)) {
      line <- v[v$curve==labels[j],]
      graphics::lines(line$axis_x,line$ordinate,col=colors[j],lty=types[j],lwd=widths[j])
    }
    if (length(labels)>1L) graphics::legend("topright",legend=labels,col=colors,lty=types,lwd=widths,bty="n")
  }
  invisible(data)
}

plot.RoBTT <- function(x, parameter="delta", transform_rho=FALSE, conditional=FALSE,
                       plot_type="base", prior=FALSE, dots_prior=NULL, ...) {
  panel <- prepare_tt_plot(x,parameter,transform_rho=transform_rho,conditional=conditional,prior=prior)
  if (identical(plot_type,"data")) return(panel)
  draw_tt_plot(panel,plot_type,...,dots_prior=dots_prior)
}

diagnostics.RoBTT <- function(fit, parameter, type, show_models=NULL, lags=30L,
                        title=is.null(show_models) || length(show_models)>1L, plot_type="base", ...) {
  if (!is.character(type) || length(type)!=1L || is.na(type) || !nzchar(type)) {
    .tt_error("Use 'trace', 'density' or 'autocorrelation' for 'type'.")
  }
  if (identical(type, "densities")) type <- "density"
  hit <- pmatch(type, c("trace", "chains", "density", "autocorrelation"))
  if (is.na(hit)) .tt_error("Use 'trace', 'density' or 'autocorrelation' for 'type'.")
  type <- c("trace", "trace", "density", "autocorrelation")[hit]
  data <- prepare_tt_plot(fit,parameter,type,show_models=show_models,lags=lags,title=title)
  if (identical(plot_type,"data")) return(data)
  draw_tt_plot(data,plot_type,...)
}

diagnostics_trace.RoBTT <- function(fit,parameter=NULL,show_models=NULL,
                              title=is.null(show_models) || length(show_models)>1L, ...) {
  diagnostics(fit,parameter,"trace",show_models,title=title,...)
}

diagnostics_density.RoBTT <- function(fit,parameter=NULL,show_models=NULL,
                                title=is.null(show_models) || length(show_models)>1L, ...) {
  diagnostics(fit,parameter,"density",show_models,title=title,...)
}

diagnostics_autocorrelation.RoBTT <- function(fit,parameter=NULL,show_models=NULL,lags=30L,
                                        title=is.null(show_models) || length(show_models)>1L, ...) {
  diagnostics(fit,parameter,"autocorrelation",show_models,lags,title,...)
}
