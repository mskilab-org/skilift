# Shared by metadata projection and dotted event output paths.
.json_path_put <- function(object, path, value) {
  key <- path[1L]
  if (length(path) == 1L) object[key] <- list(value) else {
    child <- object[[key]]
    if (is.null(child)) child <- list()
    if (!is.list(child)) stop("Scalar and nested values conflict: ", key)
    object[key] <- list(.json_path_put(child, path[-1L], value))
  }
  object
}
