# Preserve the legacy deterministic separator without changing the RNG state.
stringkey <- function(...) paste(..., sep = " 7vVJr9bfGg0P6J9S ")

forcbind <- function(x, y) {
  for (name in colnames(y)) data.table::set(x, j = name, value = y[, name])
  x
}
