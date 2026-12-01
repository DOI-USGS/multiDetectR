## Three-level occupancy fit of the May 2024 12S replicate experiment.
##
## Levels: sampling position (bag; site occupancy psi), filter within a bag
## (water-sample detection theta, given the position is occupied), and
## single-PCR library within a filter (replicate detection p, given the
## filter holds the taxon's DNA). Each taxon with at least one detection is
## fit on its own with an intercept-only occStan model.

## One row per taxon x filter: k_size single-PCR libraries, y of them positive.
detection_table <- function(inp) {
  k <- stats::aggregate(library_id ~ Barcode, data = inp$singles,
                        FUN = length)
  names(k)[2] <- "k_size"
  det <- unique(inp$reads[inp$reads$library_id %in% inp$singles$library_id,
                          c("Barcode", "taxon", "library_id")])
  y <- stats::aggregate(library_id ~ Barcode + taxon, data = det, FUN = length)
  names(y)[3] <- "y"
  taxa <- sort(unique(y$taxon))
  grid <- expand.grid(Barcode = k$Barcode, taxon = taxa,
                      stringsAsFactors = FALSE)
  out <- merge(grid, k, by = "Barcode")
  out <- merge(out, y, by = c("Barcode", "taxon"), all.x = TRUE)
  out$y[is.na(out$y)] <- 0L
  out <- merge(out, inp$samples, by = "Barcode")
  out$unit <- as.integer(factor(out$position))
  out$sample_occ <- as.integer(out$y > 0)
  out[order(out$taxon, out$unit, out$Barcode), ]
}

## Fit one taxon. Returns rstan summary rows for the three intercepts.
fit_one_taxon <- function(d, iter, seed) {
  d <- d[order(d$unit), ]
  d$unit_factor <- factor(d$unit)
  u <- stats::aggregate(sample_occ ~ unit, data = d, FUN = max)
  names(u)[2] <- "unit_occ"
  u <- u[order(u$unit), ]
  stan_data <- occStan::format_occ_3(
    unit_data = u, sample_data = d,
    psi_formula = ~1, theta_formula = ~1, p_formula = ~1,
    unit_name = "unit", k_size_name = "k_size",
    sample_seen_name = "sample_occ", y_name = "y")
  fit <- occStan::occ_3_stan(stan_data = stan_data, iter = iter, seed = seed,
                             refresh = 0)
  s <- rstan::summary(fit, pars = c("beta_psi", "alpha_theta", "delta_p"),
                      probs = c(0.025, 0.5, 0.975))$summary
  data.frame(parameter = sub("\\[1\\]", "", rownames(s)),
             median = stats::plogis(s[, "50%"]),
             lower95 = stats::plogis(s[, "2.5%"]),
             upper95 = stats::plogis(s[, "97.5%"]),
             n_eff = s[, "n_eff"], Rhat = s[, "Rhat"],
             row.names = NULL)
}

fit_occupancy_3 <- function(det, iter = 2000, seed = 2024) {
  options(mc.cores = min(4L, parallel::detectCores()))
  taxa <- unique(det$taxon[det$y > 0])
  out <- lapply(taxa, function(tx) {
    message("fitting ", tx)
    r <- fit_one_taxon(det[det$taxon == tx, ], iter = iter, seed = seed)
    r$taxon <- tx
    r
  })
  do.call(rbind, out)
}

## Wide table of posterior medians: one row per taxon, columns phi, theta, p.
occupancy_medians <- function(fit) {
  pick <- function(par) {
    x <- fit[fit$parameter == par, c("taxon", "median")]
    stats::setNames(x$median, x$taxon)
  }
  phi <- pick("beta_psi")
  data.frame(taxon = names(phi), phi = unname(phi),
             theta = unname(pick("alpha_theta")[names(phi)]),
             p = unname(pick("delta_p")[names(phi)]))
}

## Convergence summary across all fits.
occupancy_convergence <- function(fit) {
  data.frame(n_taxa = length(unique(fit$taxon)),
             max_Rhat = max(fit$Rhat, na.rm = TRUE),
             min_n_eff = min(fit$n_eff, na.rm = TRUE),
             n_Rhat_over_1.01 = sum(fit$Rhat > 1.01, na.rm = TRUE))
}

## Kevin Lafferty's input to replicate_cost_sensitivity.py: the earlier fit
## (retired_sandbox/occstan.R, pre-Dryad occupancy table), column `prob`.
## Kept only to check that replicate_designs() reproduces his table.
read_reference_estimates <- function(path) {
  est <- utils::read.csv(path, stringsAsFactors = FALSE)
  est <- est[!is.na(est$species) & !is.na(est$prob), ]
  pick <- function(prefix) {
    x <- est[startsWith(est$parameter, prefix), c("consensus", "prob")]
    stats::setNames(x$prob, x$consensus)
  }
  phi <- pick("beta_psi")
  data.frame(taxon = names(phi), phi = unname(phi),
             theta = unname(pick("alpha_theta")[names(phi)]),
             p = unname(pick("delta_p")[names(phi)]))
}
