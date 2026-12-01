## Write the workflow's tables to outputs/ and return their paths.
write_outputs <- function(tables, dir = "outputs") {
  dir.create(dir, showWarnings = FALSE)
  paths <- file.path(dir, paste0(names(tables), ".csv"))
  for (i in seq_along(tables)) {
    utils::write.csv(tables[[i]], paths[i], row.names = FALSE)
  }
  paths
}
