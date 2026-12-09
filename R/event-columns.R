# Normalize common-column policies for joins and CLI annotation descriptors.
.event_common_columns <- function(policy, schema = NULL) {
  choices <- c("suffix", "left", "right", "left_fill", "right_fill")
  policy <- match.arg(policy, choices)
  if (is.null(schema)) schema <- character()
  if (!(is.character(schema) || is.list(schema)) || (length(schema) &&
      (is.null(names(schema)) || anyNA(names(schema)) || any(!nzchar(names(schema))) ||
       anyDuplicated(names(schema)) || !all(vapply(as.list(schema), function(x) {
         is.character(x) && length(x) == 1L && !is.na(x) && x %in% choices
       }, logical(1)))))) {
    stop("common_columns_schema must map unique output column names to suffix, left, right, left_fill or right_fill")
  }
  schema <- stats::setNames(vapply(as.list(schema), identity, character(1)), names(schema))
  list(policy = policy, schema = schema)
}

# Normalize column selection once, before joining or forking CLI workers.
.event_columns <- function(columns, available, excluded = character(), base_dir = NULL) {
  if (inherits(columns, "skilift_event_columns")) {
    specs <- columns
  } else {
    scalar <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
    if (is.null(columns)) columns <- setdiff(available, excluded)
    if (!(is.character(columns) || is.list(columns))) stop("columns must select column names or map input columns to output names")
    keys <- names(columns)
    if (!is.null(keys) && (anyNA(keys) || any(!nzchar(keys)) || anyDuplicated(keys))) {
      stop("columns must have unique non-empty input and output names")
    }
    specs <- lapply(seq_along(columns), function(i) {
      value <- columns[[i]]
      if (scalar(value)) {
        return(list(column = if (is.null(keys)) value else keys[i], output = unname(value)))
      }
      if (!is.list(value) || is.null(keys) || is.null(names(value)) || anyDuplicated(names(value)) ||
          anyNA(names(value)) || any(!nzchar(names(value)))) stop("Structured columns must be named descriptors")
      if (identical(value$viewType, "class-icon")) {
        if (any(!names(value) %in% c("viewType", "mapping", "inputs"))) {
          stop("class-icon columns accept optional mapping and inputs")
        }
        mapping <- if (is.null(value$mapping)) keys[i] else value$mapping
        return(list(output = keys[i], viewType = "class-icon",
          mapping = .class_icon_mapping(mapping, value$inputs, base_dir, key = keys[i])))
      }
      if (any(!names(value) %in% c("column", "viewType", "missing", "default")) || !scalar(value$column) ||
          (!is.null(value$viewType) && !identical(value$viewType, "formatted-number"))) {
        stop("Ordinary column descriptors require column and optional formatted-number viewType/missing/default")
      }
      if (!is.null(value$missing)) {
        tokens <- unlist(value$missing, use.names = FALSE)
        if (!is.atomic(tokens) || anyNA(tokens)) stop("Column missing values must be scalar tokens")
        value$missing <- tokens
      }
      if (!is.null(value$default) && (!identical(value$viewType, "formatted-number") ||
          !is.numeric(value$default) || length(value$default) != 1L ||
          is.na(value$default) || !is.finite(value$default))) {
        stop("Column default requires formatted-number and a finite numeric scalar")
      }
      value$output <- keys[i]
      value
    })
    outputs <- vapply(specs, `[[`, character(1), "output")
    if (anyDuplicated(outputs)) stop("columns must have unique non-empty input and output names")
    class(specs) <- c("skilift_event_columns", "list")
  }
  required <- unique(unlist(lapply(specs, function(x) {
    if (identical(x$viewType, "class-icon")) x$mapping$columns else x$column
  }), use.names = FALSE))
  missing <- setdiff(required, available)
  if (length(missing)) stop("Right columns not found: ", paste(missing, collapse = ", "))
  specs
}

.event_column_values <- function(right, rows, spec) {
  if (identical(spec$viewType, "class-icon")) {
    # Evaluate each matched source row once, not once per expanded join row.
    ids <- unique(rows[!is.na(rows)])
    values <- .class_icon_values(right[ids, spec$mapping$columns, with = FALSE], spec$mapping)
    result <- values[match(rows, ids)]
    absent <- which(is.na(rows))
    if (length(absent)) result[absent] <- rep(list(structure(list(), names = character())), length(absent))
    return(result)
  }
  value <- right[[spec$column]][rows]
  if (!is.null(spec$missing)) value[value %in% spec$missing] <- NA
  if (identical(spec$viewType, "formatted-number")) {
    number <- if (is.numeric(value)) value else suppressWarnings(as.numeric(as.character(value)))
    if (any(!is.na(value) & (is.na(number) | !is.finite(number)))) {
      stop("Non-numeric annotation values in ", spec$column)
    }
    value <- number
    if (!is.null(spec$default)) value[is.na(value)] <- spec$default
  }
  value
}
