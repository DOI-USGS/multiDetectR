## Pool dilution check on the May 2024 12S experiment.
##
## For each pool and taxon, the expected reads in the pool are the pool's
## depth times the taxon's mean read share across the single-PCR libraries
## from the same filter. Pool detection is then tabulated against those
## expected reads, and a logistic curve gives the 50% point. This is an
## independent check of the mechanism in K. Lafferty's email of 2026-11-23
## (his pool_dilution_test.py was not received).

pool_dilution <- function(inp) {
  depth <- stats::setNames(c(inp$singles$reads_all_esvs, inp$pools$reads_all_esvs),
                           c(inp$singles$library_id, inp$pools$library_id))
  agg <- stats::aggregate(reads ~ library_id + Barcode + taxon,
                          data = inp$reads, FUN = sum)
  agg$share <- agg$reads / depth[agg$library_id]
  rows <- list()
  for (i in seq_len(nrow(inp$pools))) {
    pl <- inp$pools[i, ]
    sg <- inp$singles$library_id[inp$singles$Barcode == pl$Barcode]
    a <- agg[agg$library_id %in% sg, ]
    if (!length(sg) || !nrow(a)) next
    ms <- tapply(a$share, a$taxon, sum) / length(sg)
    in_pool <- agg$taxon[agg$library_id == pl$library_id]
    rows[[length(rows) + 1L]] <- data.frame(
      Barcode = pl$Barcode, pool = pl$library_id, K = length(sg),
      depth = depth[[pl$library_id]], taxon = names(ms),
      expected_reads = depth[[pl$library_id]] * as.numeric(ms),
      detected = names(ms) %in% in_pool)
  }
  do.call(rbind, rows)
}

pool_dilution_summary <- function(rows) {
  br <- c(0, 2, 4, 8, 16, 32, Inf)
  rows$bin <- cut(rows$expected_reads, br, right = FALSE)
  bins <- do.call(rbind, lapply(split(rows, rows$bin), function(x) {
    data.frame(n = nrow(x), detected = if (nrow(x)) mean(x$detected) else NA)
  }))
  bins$bin <- rownames(bins)
  fit <- stats::glm(detected ~ log(expected_reads), family = stats::binomial,
                    data = rows)
  list(
    bins = bins[, c("bin", "n", "detected")],
    summary = data.frame(
      taxon_pool_pairs = nrow(rows),
      pool_detection = mean(rows$detected),
      expected_reads_50pct = unname(exp(-stats::coef(fit)[1] /
                                          stats::coef(fit)[2])),
      median_pool_depth = stats::median(unique(rows[, c("pool", "depth")])$depth),
      singles_per_pool = paste(sort(unique(rows$K)), collapse = " ")))
}

## Pooled-efficiency projection. Port of K. Lafferty's pool_dilution_test.py
## (received 2026-12-03, lafferty_updates/pool_dilution_test.txt), part 2.
## The logistic of pool detection on log expected reads (from pool_dilution())
## is used to project, for pools of K PCRs drawn at random from a tube's
## single-PCR libraries, the share of the K-library union that a pool keeps:
## for each tube, `draws` random draws of K singles (all of them if the tube
## has fewer than K); each taxon's expected pool reads are the pool depth times
## its summed read share in those singles divided by K; efficiency is the sum
## of the logistic detection probabilities over the number of taxa in the
## union, pooled over tubes and draws. As in the original, the share is divided
## by K even when a tube has fewer than K singles, and taxa found only by a
## pool are ignored.
pool_projection <- function(inp, rows, K = c(2, 3, 5, 10),
                            depths = NULL, draws = 30, seed = 1) {
  fit <- stats::glm(detected ~ log(expected_reads), family = stats::binomial,
                    data = rows)
  cf <- stats::coef(fit)
  pdet <- function(r) stats::plogis(cf[1] + cf[2] * log(pmax(r, 1e-9)))
  if (is.null(depths)) {
    depths <- c(stats::median(inp$pools$reads_all_esvs), 50000)
  }
  depth <- stats::setNames(inp$singles$reads_all_esvs, inp$singles$library_id)
  agg <- stats::aggregate(reads ~ library_id + Barcode + taxon,
                          data = inp$reads[inp$reads$library_id %in%
                                             inp$singles$library_id, ],
                          FUN = sum)
  agg$share <- agg$reads / depth[agg$library_id]
  by_tube <- split(agg, agg$Barcode)
  set.seed(seed)
  out <- list()
  for (dp in depths) {
    for (k in K) {
      num <- 0; den <- 0
      for (g in by_tube) {
        libs <- unique(g$library_id)
        for (r in seq_len(draws)) {
          pick <- if (length(libs) == 1L) libs else
            sample(libs, size = min(k, length(libs)))
          sh <- tapply(g$share[g$library_id %in% pick],
                       g$taxon[g$library_id %in% pick], sum)
          num <- num + sum(pdet(dp * sh / k))
          den <- den + length(sh)
        }
      }
      out[[length(out) + 1L]] <- data.frame(pool_depth = dp, K = k,
                                            efficiency = num / den)
    }
  }
  res <- do.call(rbind, out)
  res$reads_at_50pct <- unname(exp(-cf[1] / cf[2]))
  res
}
