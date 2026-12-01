## Locate and read the Point Conception data deposit (analysis release v8).
##
## The deposit is found, in order, from CI_DEPOSIT, from
## MULTIDETECTR_DATA/input/marine/, or by walking up from the working
## directory to the repository root that holds dryad_2026-11-18_v8/.
## Every file read is checked against the deposit's MANIFEST.csv md5.

DEPOSIT_NAME <- "dryad_2026-11-18_v8"

locate_deposit <- function() {
  env_dep <- Sys.getenv("CI_DEPOSIT", "")
  if (nzchar(env_dep) && file.exists(file.path(env_dep, "MANIFEST.csv"))) {
    return(normalizePath(env_dep))
  }
  cand <- character(0)
  md <- Sys.getenv("MULTIDETECTR_DATA", "")
  if (nzchar(md)) {
    cand <- c(file.path(md, "input", "marine", DEPOSIT_NAME),
              file.path(md, DEPOSIT_NAME))
  }
  d <- normalizePath(getwd())
  for (i in 1:6) {
    cand <- c(cand, file.path(d, DEPOSIT_NAME))
    d <- dirname(d)
  }
  hit <- cand[file.exists(file.path(cand, "MANIFEST.csv"))]
  if (!length(hit)) {
    stop("Could not find ", DEPOSIT_NAME, "/MANIFEST.csv; set CI_DEPOSIT.",
         call. = FALSE)
  }
  normalizePath(hit[1])
}

## Read one deposit file, after checking its md5 against MANIFEST.csv.
read_deposit <- function(deposit_dir, name) {
  man <- utils::read.csv(file.path(deposit_dir, "MANIFEST.csv"),
                         stringsAsFactors = FALSE)
  f <- paste0(name, ".csv")
  p <- file.path(deposit_dir, f)
  if (!f %in% man$file) stop(f, " is not in MANIFEST.csv.", call. = FALSE)
  if (unname(tools::md5sum(p)) != man$md5[man$file == f]) {
    stop(f, " does not match its MANIFEST.csv md5.", call. = FALSE)
  }
  utils::read.csv(p, stringsAsFactors = FALSE)
}

## The May 2024 12S replicate experiment, with screened calls.
##
## Returns the single-PCR libraries (one row per library), the pools, and the
## screened 12S reads for those libraries. Calls are the ones the data release
## reports: each read row is joined to screening_log.csv on (esv_id, Site),
## rows whose status is not "kept" are dropped, and the taxon is the one the
## report products show (taxon_as_shown). Tubes flagged tube_excluded are
## removed from libraries and reads alike.
may2024_inputs <- function(deposit_dir, manifest_file) {
  force(manifest_file)                   # dependency on the manifest only
  date <- "2024-05-29"
  single_type <- "separately sequenced PCR replicate"
  samples <- read_deposit(deposit_dir, "samples")
  samples <- samples[samples$Date == date, ]
  excluded <- samples$Barcode[samples$tube_excluded %in% TRUE]
  samples <- samples[!samples$Barcode %in% excluded, ]

  libs <- read_deposit(deposit_dir, "libraries")
  libs <- libs[libs$marker == "12S" & libs$Date == date &
                 libs$Barcode %in% samples$Barcode, ]
  singles <- libs[libs$library_type == single_type, ]
  pools <- libs[startsWith(libs$library_type, "pool of"), ]

  reads <- read_deposit(deposit_dir, "12S_reads")
  reads <- reads[reads$library_id %in% libs$library_id & reads$reads > 0, ]
  slog <- read_deposit(deposit_dir, "screening_log")
  slog <- slog[slog$marker == "12S",
               c("esv_id", "Site", "taxon_as_shown", "status")]
  n0 <- nrow(reads)
  reads <- merge(reads, slog, by = c("esv_id", "Site"), all.x = TRUE)
  if (nrow(reads) != n0 || anyNA(reads$status)) {
    stop("Each 12S read row must match exactly one screening_log row.",
         call. = FALSE)
  }
  reads <- reads[reads$status == "kept" & !is.na(reads$taxon_as_shown) &
                   reads$taxon_as_shown != "", ]
  reads$taxon <- reads$taxon_as_shown

  ## Sampling position (bag) is the outer unit; the two filters from a bag
  ## are its water samples.
  key <- unique(samples[, c("Barcode", "Site", "bag", "field_replicate")])
  key$position <- paste(key$Site, key$bag, sep = ": ")
  list(samples = key, singles = singles, pools = pools,
       reads = reads[, c("library_id", "Barcode", "Site", "taxon", "reads")])
}
