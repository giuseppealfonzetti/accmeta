#' Summary ROC curve and inferential regions
#'
#' @param FIT A fitted object from [fit_meta_model()], [fit_tlmm()],
#'   [fit_tglmm()] or [fit_ib()]. Trivariate fits use the `eta`, `xi` block.
#' @param LEVEL Numeric in (0, 1), coverage of the regions.
#'
#' @return `sroc()`: list with `CURVE` (data frame `fpr`, `se`, conditional SROC
#'   curve), `MEAN` (named numeric `fpr`, `se`), `STUDIES` (data frame `fpr`,
#'   `se`, observed rates without continuity correction) and `REGIONS` (data
#'   frame `region`, `fpr`, `se`, or `NULL`). Regions use the matrix `Var(mu)`
#'   (`"confidence"`), `Sigma + Var(mu)` (`"prediction"`) or `Sigma`
#'   (`"random"`); those with an unavailable or singular matrix are dropped.
#'   `plot()`: `x`, invisibly.
#'
#' @examples
#' th <- c(1.2, -2.3, -0.7, 0.3, 0.2)
#' set.seed(1)
#' x <- sim_data(12, th, rep(100, 12), N1 = rep(40, 12))
#' d <- set_meta_data(x, CC = 0.5, DESIGN = rep("case-control", 12))
#' fit <- fit_meta_model(d, MODEL = "bivariate", ESTIMATOR = "lmm")
#' s <- sroc(fit)
#' s$MEAN
#' plot(fit)
#'
#' @export
sroc <- function(FIT, LEVEL = 0.95) {
  stopifnot(
    inherits(FIT, "accmeta_fit"),
    is.numeric(LEVEL),
    length(LEVEL) == 1,
    LEVEL > 0,
    LEVEL < 1
  )
  par <- coef(FIT)
  mu <- unname(par$MU[1:2])
  sigma <- unname(par$SIGMA[1:2, 1:2])
  v <- tryCatch(unname(vcov(FIT)[1:2, 1:2]), error = function(e) NULL)
  fpr <- stats::plogis(seq(-7, 7, length.out = 200))
  q <- list(
    confidence = v,
    prediction = if (!is.null(v)) sigma + v,
    random = sigma
  )
  a <- seq(0, 2 * pi, length.out = 200)
  r <- sqrt(stats::qchisq(LEVEL, 2))
  regions <- lapply(names(q), function(k) {
    Q <- q[[k]]
    if (is.null(Q) || rcond(Q) < sqrt(.Machine$double.eps)) {
      return(NULL)
    }
    b <- mu + r * t(chol(Q)) %*% rbind(cos(a), sin(a))
    data.frame(
      region = factor(k, names(q)),
      fpr = stats::plogis(b[2, ]),
      se = stats::plogis(b[1, ])
    )
  })
  tab <- FIT$DATA$tab
  list(
    CURVE = data.frame(
      fpr = fpr,
      se = stats::plogis(
        mu[1] + sigma[1, 2] / sigma[2, 2] * (stats::qlogis(fpr) - mu[2])
      )
    ),
    MEAN = c(fpr = stats::plogis(mu[2]), se = stats::plogis(mu[1])),
    STUDIES = data.frame(
      fpr = unname(tab[, "n10"] / (tab[, "n10"] + tab[, "n00"])),
      se = unname(tab[, "n11"] / (tab[, "n11"] + tab[, "n01"]))
    ),
    REGIONS = do.call(rbind, regions)
  )
}


#' @param x A fitted object.
#' @param ... Ignored.
#'
#' @rdname sroc
#' @importFrom graphics plot
#' @export
plot.accmeta_fit <- function(x, LEVEL = 0.95, ...) {
  sroc_draw(x, LEVEL)
  invisible(x)
}


sroc_draw <- function(FIT, LEVEL) {
  s <- sroc(FIT, LEVEL)
  reg <- s$REGIONS
  tinyplot::tinytheme("clean2")
  col <- unname(grDevices::palette.colors(1, tinyplot::tpar("palette.qualitative")))
  layer <- function(D, ...) {
    if (NROW(D) > 0) {
      tinyplot::tinyplot(se ~ fpr, data = D, col = col, add = TRUE, ...)
    }
  }
  tinyplot::tinyplot(
    se ~ fpr,
    data = s$CURVE,
    type = "l",
    col = col,
    lwd = 3,
    xlim = c(0, 1),
    ylim = range(s$STUDIES$se, s$MEAN["se"], reg$se, finite = TRUE),
    xlab = "1 - Specificity",
    ylab = "Sensitivity"
  )
  layer(reg[reg$region == "random", ], type = "polygon", fill = 0.15)
  layer(reg[reg$region == "prediction", ], type = "l", lty = 2)
  layer(reg[reg$region == "confidence", ], type = "l")
  layer(s$STUDIES, type = "p", pch = 21, bg = "white")
  layer(data.frame(as.list(s$MEAN)), type = "p", pch = 23, bg = col, cex = 1.5)
}
