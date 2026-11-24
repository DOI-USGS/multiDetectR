#' Rough Beta estimate of a detection chance at each level
#'
#' Turns counts of successes and trials into a Beta distribution for the
#' conditional detectability `theta` at each level of a nested survey, and
#' reports its mean, median, and a credible interval.
#' The calculation is a back-of-the-envelope estimate.
#' It treats each count at face value and does not account for imperfect
#' detection, so it can be biased; an occupancy model (for example,
#' MacKenzie et al. 2017; Dorazio and Erickson 2018) is the more careful
#' approach.
#'
#' @param successes Numeric vector with one value per level, ordered outermost
#'   (level 1) to innermost: the number of units where the target was found.
#'   Values must be `>= 0`. Non-integers are allowed, for example expected counts
#'   taken from the literature.
#' @param trials Numeric vector the same length as `successes`: the number of
#'   units checked. Values must be `> 0` and at least as large as `successes`.
#' @param prior Numeric vector of length two giving the shape parameters
#'   `(alpha, beta)` of the Beta prior. The default, `c(1, 1)`, is a flat prior
#'   that treats every chance between 0 and 1 as equally likely before the data.
#' @param level Credible level, in `(0, 1)`. The default is `0.95`.
#'
#' @return An object of class `multidetect_theta`, a data frame with one row per
#'   level and the columns `level`, `successes`, `trials`, `alpha` and `beta`
#'   (the posterior shape parameters), `mean`, `median`, `lower`, and `upper`
#'   (the ends of the equal-tailed credible interval).
#'   The credible level is stored in the `"level"` attribute.
#'
#' @details With `x` successes in `n` trials and a Beta(`a`, `b`) prior, the
#'   posterior is Beta(`a + x`, `b + n - x`).
#'   The interval runs from the `(1 - level) / 2` quantile to the
#'   `1 - (1 - level) / 2` quantile of that distribution, computed with
#'   [stats::qbeta()].
#'   Because `theta` is conditional, count the units at each level only inside
#'   the units that were successes at the level above.
#'
#' @examples
#' ## A lake with ten sites, five bottles at each positive site, and six
#' ## laboratory replicates per positive bottle.
#' est <- estimate_theta(successes = c(3, 6, 18), trials = c(10, 15, 36))
#' est
#' plot(est)
#' @export
estimate_theta <- function(successes, trials, prior = c(1, 1), level = 0.95) {
  if (!is.numeric(successes) || !is.numeric(trials)) {
    stop("`successes` and `trials` must be numeric.", call. = FALSE)
  }
  if (length(successes) == 0L || length(successes) != length(trials)) {
    stop("`successes` and `trials` must be non-empty and the same length.",
         call. = FALSE)
  }
  if (any(!is.finite(successes)) || any(!is.finite(trials))) {
    stop("`successes` and `trials` must be finite.", call. = FALSE)
  }
  if (any(successes < 0)) {
    stop("`successes` cannot be negative.", call. = FALSE)
  }
  if (any(trials <= 0)) {
    stop("`trials` must be greater than 0 at every level.", call. = FALSE)
  }
  if (any(successes > trials)) {
    stop("`successes` cannot exceed `trials`.", call. = FALSE)
  }
  if (!is.numeric(prior) || length(prior) != 2L || any(!is.finite(prior)) ||
        any(prior <= 0)) {
    stop("`prior` must be two positive numbers (alpha, beta).", call. = FALSE)
  }
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
        level <= 0 || level >= 1) {
    stop("`level` must be a single number between 0 and 1.", call. = FALSE)
  }

  alpha <- prior[1] + successes
  beta <- prior[2] + trials - successes
  tail <- (1 - level) / 2
  out <- data.frame(
    level = seq_along(successes),
    successes = successes,
    trials = trials,
    alpha = alpha,
    beta = beta,
    mean = alpha / (alpha + beta),
    median = stats::qbeta(0.5, alpha, beta),
    lower = stats::qbeta(tail, alpha, beta),
    upper = stats::qbeta(1 - tail, alpha, beta)
  )
  attr(out, "level") <- level
  class(out) <- c("multidetect_theta", "data.frame")
  out
}

#' @rdname estimate_theta
#' @param x An object returned by `estimate_theta()`.
#' @param ... Further arguments passed to the plot method (`print`) or to
#'   [graphics::plot()] (`plot`).
#' @export
print.multidetect_theta <- function(x, ...) {
  lv <- attr(x, "level")
  cat(sprintf("<multidetect_theta> Beta estimate of theta at %d level%s\n",
              nrow(x), if (nrow(x) == 1L) "" else "s"))
  cat(sprintf("  mean and %g%% credible interval\n", 100 * lv))
  tab <- data.frame(
    level = x$level,
    successes = x$successes,
    trials = x$trials,
    mean = round(x$mean, 3),
    lower = round(x$lower, 3),
    upper = round(x$upper, 3)
  )
  print(tab, row.names = FALSE)
  invisible(x)
}

#' @rdname estimate_theta
#' @param xlab,ylab Axis labels used on every panel.
#' @param main Optional panel titles, one per level (recycled). The default is
#'   "Level 1", "Level 2", and so on.
#' @param ncol Number of panel columns. The default is the number of levels, up
#'   to three.
#' @export
plot.multidetect_theta <- function(x, xlab = "Detection chance",
                                   ylab = "Density", main = NULL,
                                   ncol = NULL, ...) {
  d <- nrow(x)
  if (is.null(ncol)) ncol <- min(d, 3L)
  nr <- ceiling(d / ncol)
  op <- graphics::par(mfrow = c(nr, ncol), mar = c(4, 4, 2.5, 1))
  on.exit(graphics::par(op))
  grid <- seq(0, 1, length.out = 400)
  for (i in seq_len(d)) {
    ## Include the interval ends so the shaded area meets them exactly.
    g <- sort(unique(c(grid, x$lower[i], x$upper[i])))
    dens <- stats::dbeta(g, x$alpha[i], x$beta[i])
    ## A Beta with a shape below one is infinite at 0 or 1; cap for drawing.
    top <- max(dens[is.finite(dens)])
    dens[!is.finite(dens)] <- top
    ttl <- if (is.null(main)) {
      paste("Level", x$level[i])
    } else {
      main[(i - 1L) %% length(main) + 1L]
    }
    graphics::plot(g, dens, type = "n", xlab = xlab, ylab = ylab, main = ttl,
                   ylim = c(0, top * 1.05), ...)
    inside <- g >= x$lower[i] & g <= x$upper[i]
    graphics::polygon(c(g[inside][1], g[inside], g[inside][sum(inside)]),
                      c(0, dens[inside], 0), col = "grey85", border = NA)
    graphics::lines(g, dens, lwd = 2)
    graphics::abline(v = x$mean[i], lty = 2, lwd = 2, col = "firebrick")
  }
  invisible(x)
}
