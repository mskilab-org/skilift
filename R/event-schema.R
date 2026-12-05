.event_schema_mapping <- function(schema) {
  if (is.null(schema) || !length(schema)) return(character())
  scalar <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
  if (scalar(schema) && is.null(names(schema)) &&
      (file.exists(path.expand(schema)) || grepl("^\\s*[\\[{]", schema) || grepl("\\.json$", schema, ignore.case = TRUE))) {
    schema <- jsonlite::fromJSON(schema, simplifyVector = FALSE)
    if (!is.list(schema) || (length(schema) && is.null(names(schema)))) {
      stop("JSON schema must be an object mapping input columns to output field names")
    }
    if (!length(schema)) return(character())
  }
  descriptors <- is.list(schema) && length(schema) && all(vapply(schema,
    function(x) is.list(x) && all(c("id", "title", "dataIndex") %in% names(x)), logical(1)))
  if (descriptors) {
    sources <- vapply(schema, function(x) {
      if (!scalar(x$dataIndex)) stop("Schema dataIndex must be a single input column name")
      x$dataIndex
    }, character(1))
    targets <- names(schema)
    if (is.null(targets)) targets <- rep("", length(schema))
    unnamed <- is.na(targets) | !nzchar(targets)
    targets[unnamed] <- sources[unnamed]
    mapping <- stats::setNames(gsub("[[:space:]]+", "_", targets), sources)
  } else {
    if (!(is.character(schema) || is.list(schema)) || is.null(names(schema)) ||
        !all(vapply(as.list(schema), scalar, logical(1)))) {
      stop("schema must be a named input-to-JSON mapping or a gOS descriptor list")
    }
    mapping <- stats::setNames(vapply(as.list(schema), identity, character(1)), names(schema))
  }
  if (anyNA(names(mapping)) || any(!nzchar(names(mapping))) ||
      anyDuplicated(names(mapping)) || anyDuplicated(unname(mapping))) {
    stop("Schema input and output field names must be non-empty and unique")
  }
  mapping
}
