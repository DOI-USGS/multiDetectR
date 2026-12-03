#' Zero-truncated estimate of a per-replicate detection chance
#'
#' Estimates the chance `p` that one replicate detects a target, from counts in
#' the parent units where the target was detected at least once (for example,
#' positive water samples and their PCR replicates).
#' Parents with no detection are left out, because a zero cannot separate a
#' parent without the target from one where every replicate missed it.
#' The zero truncation accounts for them.
#' Unlike the naive estimate, the total successes over the total trials of the
#' positive parents, the zero-truncated estimate is not biased upward by
#' counting only positive parents, and it moves toward the naive estimate as
#' the number of replicates per parent grows.
#'
#' @param successes Numeric vector with one value per positive parent: the
#'   number of replicates that detected the target. Each value must be a whole
#'   number of at least 1 and no more than its `trials`.
#' @param trials Numeric vector the same length as `successes`: the number of
#'   replicates run in that parent. Values may differ among parents.
#' @param known_successes,known_trials Optional numeric vectors for parents
#'   known to hold the target (for example, spiked or confirmed samples). Their
#'   counts enter as ordinary binomial terms, so zero successes are allowed.
#' @param level Confidence level of the profile-likelihood interval, in
#'   `(0, 1)`. The default is `0.95`.
#' @param min_parents The fewest positive parents without a warning. The
#'   default is 5.
#'
#' @return An object of class `multidetect_ptrunc`, a list with `estimate`
#'   (the maximum-likelihood `p`), `lower` and `upper` (the profile-likelihood
#'   interval), `naive` (total successes over total trials of the positive
#'   parents), `n_parents`, `n_known`, `level`, `boundary` (`"lower"`,
#'   `"upper"`, or `"none"`), and `warnings` (a character vector).
#'
#' @details The log-likelihood for positive parents with `k` successes in `n`
#'   trials is
#'   `sum(k log p + (n - k) log(1 - p) - log(1 - (1 - p)^n))`,
#'   the binomial log-likelihood divided by the chance that a parent with the
#'   target shows at least one detection.
#'   Known-present parents add `k log p + (n - k) log(1 - p)`.
#'   The estimate maximizes this one-parameter likelihood, and the interval
#'   holds every `p` whose likelihood-ratio statistic is below the
#'   `qchisq(level, 1)` cutoff.
#'   When every positive parent has exactly one success and there are no
#'   known-present parents, the likelihood keeps rising as `p` falls to zero,
#'   so the counts cannot estimate `p`; the function returns the lower limit
#'   with a warning.
#'   When every replicate in every positive parent detected the target, the
#'   estimate is 1, also with a warning.
#'   The model assumes one `p` shared by all parents; it does not estimate how
#'   `p` varies among parents.
#'
#' @seealso [estimate_theta()] for the rough Beta estimate at every level.
#'
#' @examples
#' ## Six positive water samples, each with six PCR replicates.
#' est <- estimate_p_truncated(successes = c(3, 2, 4, 1, 3, 2),
#'                             trials = rep(6, 6))
#' est
#' @export
estimate_p_truncated <- function(successes, trials, known_successes = NULL,
                                 known_trials = NULL, level = 0.95,
                                 min_parents = 5) {
  check_counts <- function(k, n, name, min_k) {
    if (!is.numeric(k) || !is.numeric(n)) {
      stop("`", name, "` successes and trials must be numeric.", call. = FALSE)
    }
    if (length(k) != length(n)) {
      stop("`", name, "` successes and trials must be the same length.",
           call. = FALSE)
    }
    if (any(!is.finite(k)) || any(!is.finite(n))) {
      stop("`", name, "` successes and trials must be finite.", call. = FALSE)
    }
    if (any(k != round(k)) || any(n != round(n))) {
      stop("`", name, "` successes and trials must be whole numbers.",
           call. = FALSE)
    }
    if (any(n < 1)) {
      stop("`", name, "` trials must be at least 1.", call. = FALSE)
    }
    if (any(k < min_k)) {
      stop(if (min_k == 1) {
        paste0("Each positive parent needs at least one success; leave ",
               "parents with no detection out.")
      } else {
        "`known_successes` cannot be negative."
      }, call. = FALSE)
    }
    if (any(k > n)) {
      stop("Successes cannot be more than trials.", call. = FALSE)
    }
  }
  if (length(successes) == 0L) {
    stop("Enter at least one positive parent.", call. = FALSE)
  }
  check_counts(successes, trials, "positive-parent", 1)
  if (is.null(known_successes) != is.null(known_trials)) {
    stop("Give both `known_successes` and `known_trials`, or neither.",
         call. = FALSE)
  }
  if (is.null(known_successes)) {
    known_successes <- numeric(0)
    known_trials <- numeric(0)
  } else {
    check_counts(known_successes, known_trials, "known-present", 0)
  }
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
        level <= 0 || level >= 1) {
    stop("`level` must be a single number between 0 and 1.", call. = FALSE)
  }

  k <- successes; n <- trials; kk <- known_successes; nk <- known_trials
  loglik <- function(p) {
    sum(k * log(p) + (n - k) * log1p(-p) - log(-expm1(n * log1p(-p)))) +
      sum(kk * log(p) + (nk - kk) * log1p(-p))
  }
  eps <- 1e-9
  warn <- character(0)
  all_one <- all(k == 1) && sum(kk) == 0
  all_full <- all(k == n) && all(kk == nk)
  if (all_one) {
    p_hat <- eps; boundary <- "lower"
    warn <- c(warn, paste0(
      "Every positive parent had exactly one success, so the counts cannot ",
      "estimate the detection chance: the likelihood keeps rising as it ",
      "falls toward zero. Run more replicates or add positive parents."))
  } else if (all_full) {
    p_hat <- 1 - eps; boundary <- "upper"
    warn <- c(warn, paste0(
      "Every replicate detected the target, so the estimate is 1 and the ",
      "interval has no upper limit below 1."))
  } else {
    opt <- stats::optimize(function(z) loglik(stats::plogis(z)),
                           interval = c(-25, 25), maximum = TRUE,
                           tol = 1e-10)
    p_hat <- stats::plogis(opt$maximum); boundary <- "none"
  }
  ll_hat <- loglik(p_hat)
  cut <- stats::qchisq(level, 1) / 2
  f <- function(p) ll_hat - loglik(p) - cut
  lower <- if (boundary == "lower" || f(eps) <= 0) 0 else
    stats::uniroot(f, c(eps, p_hat), tol = 1e-10)$root
  upper <- if (boundary == "upper" || f(1 - eps) <= 0) 1 else
    stats::uniroot(f, c(p_hat, 1 - eps), tol = 1e-10)$root
  if (length(k) < min_parents) {
    warn <- c(warn, sprintf(paste0(
      "Only %d positive parent%s. With fewer than %d the estimate is ",
      "unstable, so treat it as a rough guide."),
      length(k), if (length(k) == 1L) "" else "s", min_parents))
  }
  structure(
    list(estimate = if (boundary == "lower") 0 else if (boundary == "upper") 1
         else p_hat,
         lower = lower, upper = upper,
         naive = sum(k) / sum(n), n_parents = length(k),
         n_known = length(kk), level = level, boundary = boundary,
         warnings = warn),
    class = "multidetect_ptrunc")
}

#' @rdname estimate_p_truncated
#' @param x An object returned by `estimate_p_truncated()`.
#' @param ... Not used.
#' @export
print.multidetect_ptrunc <- function(x, ...) {
  cat("<multidetect_ptrunc> zero-truncated estimate of a per-replicate",
      "detection chance\n")
  cat(sprintf("  positive parents: %d%s\n", x$n_parents,
              if (x$n_known) sprintf("; known-present parents: %d", x$n_known)
              else ""))
  cat(sprintf("  estimate: %.3f (%g%% interval %.3f to %.3f)\n", x$estimate,
              100 * x$level, x$lower, x$upper))
  cat(sprintf("  naive estimate (successes / trials): %.3f\n", x$naive))
  for (w in x$warnings) cat("  Note:", w, "\n")
  invisible(x)
}
