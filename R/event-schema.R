.event_schema_mapping <- function(schema) {
  if (!is.null(attr(schema, "event_columns", exact = TRUE)) ||
      !is.null(attr(schema, "event_replay", exact = TRUE))) return(schema)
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
  if (is.list(schema) && identical(schema$format, "skilift-events-v1")) {
    return(.event_replay_schema(schema))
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
    mapping <- stats::setNames(targets, sources)
  } else {
    if (!(is.character(schema) || is.list(schema)) || is.null(names(schema)) ||
        anyNA(names(schema)) || any(!nzchar(names(schema))) || anyDuplicated(names(schema))) {
      stop("schema must be a named input-to-JSON mapping or a gOS descriptor list with unique keys")
    }
    ordinary <- vapply(as.list(schema), scalar, logical(1))
    structured <- schema[!ordinary]
    if (length(structured) && !all(vapply(structured, function(x) {
      is.list(x) && identical(x$viewType, "formatted-number") && scalar(x$column)
    }, logical(1)))) {
      stop("schema must be a named input-to-JSON mapping, numeric column descriptors, or a gOS descriptor list")
    }
    columns <- if (length(structured)) .event_columns(structured,
      vapply(structured, `[[`, character(1), "column")) else NULL
    mapping <- stats::setNames(vapply(as.list(schema[ordinary]), identity, character(1)), names(schema)[ordinary])
    if (length(columns)) {
      mapping <- c(mapping, stats::setNames(vapply(columns, `[[`, character(1), "output"),
        vapply(columns, `[[`, character(1), "column")))
      attr(mapping, "event_columns") <- columns
    }
  }
  if (anyNA(names(mapping)) || any(!nzchar(names(mapping))) ||
      (is.null(attr(mapping, "event_columns", exact = TRUE)) && anyDuplicated(names(mapping))) ||
      anyDuplicated(unname(mapping))) {
    stop("Schema input and output field names must be non-empty and unique")
  }
  .event_output_paths(unname(mapping))
  mapping
}

# Only output names are paths; source column names remain literal.
.event_validate_output_names <- function(fields) {
  paths <- strsplit(fields, ".", fixed = TRUE)
  valid <- !is.na(fields) & nzchar(fields) & vapply(paths, function(path) {
    length(path) > 0L && all(grepl("^[A-Za-z_][A-Za-z0-9_]*$", path))
  }, logical(1))
  if (any(!valid)) {
    stop("Event output path components must match ^[A-Za-z_][A-Za-z0-9_]*$: ", fields[which(!valid)[1L]])
  }
  invisible(fields)
}

.event_output_paths <- function(fields) {
  .event_validate_output_names(fields)
  dotted <- fields[grepl(".", fields, fixed = TRUE)]
  if (!length(dotted)) return(list())
  paths <- stats::setNames(strsplit(dotted, ".", fixed = TRUE), dotted)
  if (any(endsWith(dotted, ".")) || any(vapply(paths,
      function(path) any(!nzchar(path)), logical(1)))) {
    stop("Event output paths must have non-empty components")
  }
  for (path in paths) {
    parents <- vapply(seq_len(length(path) - 1L), function(i) {
      paste(path[seq_len(i)], collapse = ".")
    }, character(1))
    conflicts <- intersect(parents, fields)
    if (length(conflicts)) {
      stop("Event scalar and nested output paths conflict: ", conflicts[1L])
    }
  }
  paths
}
.event_validate_objects <- function(events) {
  if (is.data.frame(events)) {
    .event_output_paths(names(events))
    for (column in events) {
      if (is.list(column)) for (value in column) .event_validate_object_keys(value)
    }
    return(invisible(events))
  }
  .event_validate_object_keys(events)
}

.event_validate_object_keys <- function(value) {
  keys <- names(value)
  if (is.null(keys)) {
    if (is.list(value)) for (child in value) .event_validate_object_keys(child)
    return(invisible(value))
  }
  invalid <- is.na(keys) | !nzchar(keys) | !grepl("^[A-Za-z_][A-Za-z0-9_]*$", keys)
  if (any(invalid)) {
    stop("Event object keys must match ^[A-Za-z_][A-Za-z0-9_]*$: ", keys[which(invalid)[1L]])
  }
  for (child in value) .event_validate_object_keys(child)
  invisible(value)
}

# Keep joins and hooks tabular, then assemble the same objects for JSON and R callers.
.event_nest_fields <- function(events) {
  paths <- .event_output_paths(names(events))
  if (!length(paths)) return(events)
  # Hooks using base-R assignment can discard data.table's spare column slots.
  data.table::setalloccol(events)
  roots <- vapply(paths, `[[`, character(1), 1L)
  order <- unique(sub("\\..*$", "", names(events)))
  empty <- structure(list(), names = character())
  for (root in unique(roots)) {
    values <- rep(list(empty), nrow(events))
    for (column in names(paths)[roots == root]) {
      path <- paths[[column]][-1L]
      source <- events[[column]]
      missing <- if (is.list(source)) vapply(source, function(value) {
        is.null(value) || (is.atomic(value) && length(value) == 1L && is.na(value))
      }, logical(1)) else is.na(source)
      for (row in which(!missing)) {
        values[[row]] <- .json_path_put(values[[row]], path, source[[row]])
      }
    }
    data.table::set(events, j = root, value = values)
  }
  data.table::set(events, j = names(paths), value = NULL)
  data.table::setcolorder(events, order)
  events
}
