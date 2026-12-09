.metadata_schema <- function(schema = NULL) {
  if (inherits(schema, "skilift_metadata_schema")) return(schema)
  scalar <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
  if (scalar(schema) && is.null(names(schema))) {
    schema <- jsonlite::fromJSON(path.expand(schema), simplifyVector = FALSE)
  }
  if (is.null(schema)) schema <- list(columns = list())
  if (!(is.list(schema) || is.character(schema)) || (length(schema) &&
      (is.null(names(schema)) || anyNA(names(schema)) || any(!nzchar(names(schema))) || anyDuplicated(names(schema))))) {
    stop("Metadata schema must be a named mapping or an object with columns")
  }
  wrapper <- "columns" %in% names(schema)
  config <- if (wrapper) schema else list(columns = schema)
  allowed <- c("columns", "sample_column", "common_columns", "common_columns_schema", "suffix", "qc_flags")
  if (any(!names(config) %in% allowed)) stop("Unknown metadata schema options: ", paste(setdiff(names(config), allowed), collapse = ", "))
  specs <- list()
  add <- function(column, output, descriptor = list()) {
    if (!scalar(column) || !scalar(output) || any(!nzchar(strsplit(output, ".", fixed = TRUE)[[1L]])) || endsWith(output, ".")) {
      stop("Metadata columns and output paths must be non-empty")
    }
    if (strsplit(output, ".", fixed = TRUE)[[1L]][1L] %in% c("pair", "sample", "patient", "sample_alias", "patient_alias")) {
      stop("Metadata schema cannot overwrite cohort identity: ", output)
    }
    if (any(!names(descriptor) %in% c("column", "type", "viewType", "missing", "default"))) stop("Unknown metadata column descriptor options")
    type <- descriptor$type
    if (is.null(type)) type <- if (identical(descriptor$viewType, "formatted-number")) "number" else "auto"
    if (!scalar(type) || !type %in% c("auto", "character", "number", "integer", "percentage", "logical", "json")) stop("Unsupported metadata column type")
    if (!is.null(descriptor$viewType) && !identical(descriptor$viewType, "formatted-number")) stop("Unsupported metadata viewType")
    if (!is.null(descriptor$missing)) {
      descriptor$missing <- unlist(descriptor$missing, use.names = FALSE)
      if (!is.atomic(descriptor$missing) || anyNA(descriptor$missing)) stop("Metadata missing tokens must be scalar values")
    }
    specs[[length(specs) + 1L]] <<- list(column = column, output = output, type = type,
      missing = descriptor$missing, default = descriptor$default)
  }
  walk <- function(columns, prefix = "") {
    if (!(is.list(columns) || is.character(columns)) || (length(columns) &&
        (is.null(names(columns)) || anyNA(names(columns)) || any(!nzchar(names(columns))) || anyDuplicated(names(columns))))) {
      stop("Metadata columns must be a named input-to-output mapping or nested output descriptors")
    }
    for (key in names(columns)) {
      value <- columns[[key]]
      output <- if (nzchar(prefix)) paste(prefix, key, sep = ".") else key
      if (scalar(value)) {
        if (nzchar(prefix)) add(value, output) else add(key, value)
      } else if (is.list(value) && "column" %in% names(value)) {
        add(value$column, output, value)
      } else if (is.list(value)) {
        walk(value, output)
      } else stop("Invalid metadata column mapping: ", key)
    }
  }
  walk(config$columns)
  outputs <- vapply(specs, `[[`, character(1), "output")
  if (anyDuplicated(outputs)) stop("Metadata output paths must be unique")
  for (output in outputs) {
    if (any(startsWith(outputs, paste0(output, ".")))) stop("Metadata scalar and nested output paths conflict: ", output)
  }
  policy <- .event_common_columns(if (is.null(config[["common_columns"]])) "left_fill" else config[["common_columns"]],
    config[["common_columns_schema"]])
  suffix <- if (is.null(config$suffix)) c(".x", ".y") else unlist(config$suffix, use.names = FALSE)
  if (!is.character(suffix) || length(suffix) != 2L || anyNA(suffix)) stop("Metadata suffix must contain two strings")
  if (!is.null(config$sample_column) && !scalar(config$sample_column)) stop("Metadata sample_column must name one column")
  rules <- config$qc_flags
  if (is.null(rules)) rules <- list()
  if (!is.list(rules)) stop("qc_flags must be a list of threshold rules")
  for (rule in rules) {
    if (!is.list(rule) || any(!names(rule) %in% c("field", "operator", "threshold", "title", "label", "code")) ||
        !scalar(rule$field) || !scalar(rule$title) || !scalar(rule$operator) ||
        !rule$operator %in% c(">=", "<=", ">", "<", "==", "!=") ||
        !is.numeric(rule$threshold) || length(rule$threshold) != 1L || is.na(rule$threshold) || !is.finite(rule$threshold) ||
        (!is.null(rule$label) && !scalar(rule$label)) || (!is.null(rule$code) && !scalar(rule$code))) {
      stop("qc_flags rules require field, operator, numeric threshold and title")
    }
  }
  structure(list(columns = specs, sample_column = config$sample_column, common_columns = policy$policy,
    common_columns_schema = policy$schema, suffix = suffix, qc_flags = rules), class = "skilift_metadata_schema")
}

.metadata_values <- function(input, spec) {
  if (!spec$column %in% names(input)) stop("Metadata column not found: ", spec$column)
  value <- input[[spec$column]]
  if (!is.null(spec$missing)) {
    missing <- value %in% spec$missing
    value[missing] <- if (is.list(value)) rep(list(NULL), sum(missing)) else NA
  }
  if (spec$type %in% c("number", "integer", "percentage")) {
    text <- as.character(value)
    if (spec$type == "percentage") text <- sub("%$", "", trimws(text))
    number <- suppressWarnings(as.numeric(text))
    if (any(!is.na(value) & (is.na(number) | !is.finite(number)))) stop("Non-numeric metadata values in ", spec$column)
    if (spec$type == "integer" && any(!is.na(number) & (number != trunc(number) | abs(number) > .Machine$integer.max))) {
      stop("Non-integer metadata values in ", spec$column)
    }
    value <- if (spec$type == "integer") as.integer(number) else number
    if (spec$type == "percentage") value <- value / 100
  } else if (spec$type == "logical") {
    text <- tolower(as.character(value))
    if (any(!is.na(value) & !text %in% c("true", "false", "1", "0"))) stop("Non-logical metadata values in ", spec$column)
    value <- ifelse(is.na(value), NA, text %in% c("true", "1"))
  } else if (spec$type == "json") {
    if (!is.list(value)) value <- lapply(value, function(x) {
      if (is.na(x) || identical(x, "null")) return(NULL)
      jsonlite::fromJSON(x, simplifyVector = FALSE)
    })
  } else if (spec$type == "character") value <- as.character(value)
  if (!is.null(spec$default)) {
    missing <- if (is.list(value)) vapply(value, is.null, logical(1)) else is.na(value)
    value[missing] <- if (is.list(value)) rep(list(spec$default), sum(missing)) else spec$default
  }
  value
}

.metadata_put <- function(object, path, value) {
  key <- path[1L]
  if (length(path) == 1L) object[key] <- list(value) else {
    child <- object[[key]]
    if (is.null(child)) child <- list()
    if (!is.list(child)) stop("Metadata scalar and nested values conflict: ", key)
    object[key] <- list(.metadata_put(child, path[-1L], value))
  }
  object
}

.metadata_project <- function(input, schema = NULL) {
  schema <- .metadata_schema(schema)
  if (is.data.frame(input) && nrow(input) != 1L) stop("Direct metadata input must have exactly one row")
  if (!is.list(input)) stop("Direct metadata input must be a one-row table or named list")
  result <- list()
  for (spec in schema$columns) {
    value <- .metadata_values(input, spec)
    if (length(value) != 1L) stop("Direct metadata columns must contain one value")
    result <- .metadata_put(result, strsplit(spec$output, ".", fixed = TRUE)[[1L]], value[[1L]])
  }
  result
}

.metadata_schema_json <- function(schema) {
  schema <- .metadata_schema(schema)
  columns <- lapply(schema$columns, function(spec) {
    spec$output <- NULL
    spec[!vapply(spec, is.null, logical(1))]
  })
  names(columns) <- vapply(schema$columns, `[[`, character(1), "output")
  schema$columns <- columns
  class(schema) <- NULL
  schema
}

.metadata_read_table <- function(input) {
  if (is.character(input) && length(input) == 1L) {
    identities <- intersect(c("sample", "patient", "sample_alias", "patient_alias"),
      names(data.table::fread(file = path.expand(input), nrows = 0L, check.names = FALSE)))
    input <- data.table::fread(file = path.expand(input), keepLeadingZeros = TRUE,
      colClasses = list(character = identities), check.names = FALSE)
  } else if (is.data.frame(input)) input <- data.table::copy(data.table::as.data.table(input)) else {
    stop("Metadata input must be a CSV/TSV path or data.frame")
  }
  if (anyDuplicated(names(input))) stop("Metadata input column names must be unique")
  input
}

.prepare_cohort_metadata <- function(cohort, sources = list(), direct_schema = NULL) {
  if (!is.list(sources)) stop("cohort_metadata must be an ordered list of input/schema sources")
  cohort <- data.table::copy(cohort)
  final <- .metadata_schema(direct_schema)
  final_columns <- list()
  replay_spec <- function(spec, value) {
    spec$column <- spec$output
    if (spec$type == "percentage") spec$type <- "number"
    if (spec$type == "auto") spec$type <- if (is.integer(value)) "integer" else if (is.numeric(value)) "number" else
      if (is.logical(value)) "logical" else if (is.list(value)) "json" else "character"
    spec$missing <- "\\N"
    spec$default <- NULL
    spec
  }
  values <- lapply(final$columns, function(spec) .metadata_values(cohort, spec))
  for (i in seq_along(final$columns)) {
    spec <- final$columns[[i]]
    data.table::set(cohort, j = spec$output, value = values[[i]])
    final_columns[[spec$output]] <- replay_spec(spec, values[[i]])
  }
  identity <- .cli_identity_map(cohort, "sample")
  for (source in sources) {
    if (!is.list(source) || is.null(source$input) || any(!names(source) %in% c("input", "schema"))) {
      stop("Each cohort metadata source requires input and optional schema")
    }
    right <- .metadata_read_table(source$input)
    schema <- .metadata_schema(source$schema)
    key <- schema$sample_column
    if (is.null(key)) key <- intersect(c("sample", "sample_alias"), names(right))[1L]
    if (length(key) != 1L || is.na(key) || !key %in% names(right)) stop("Metadata input requires sample_column or sample/sample_alias")
    ids <- as.character(right[[key]])
    index <- match(ids, identity$id)
    index[is.na(ids) | !nzchar(trimws(ids)) | ids == "."] <- NA_integer_
    canonical <- identity$canonical[index]
    present <- !is.na(canonical)
    if (anyDuplicated(canonical[present])) stop("Metadata input has multiple rows for the same cohort sample")
    rows <- match(cohort$sample, canonical)
    specs <- schema$columns
    if (!length(specs)) {
      specs <- lapply(setdiff(names(right), c(key, "sample", "sample_alias", "patient", "patient_alias", "pair")), function(column) {
        list(column = column, output = column, type = "auto")
      })
    }
    for (spec in specs) {
      name <- spec$output
      value <- .metadata_values(right, spec)[rows]
      policy <- schema$common_columns
      if (name %in% names(schema$common_columns_schema)) policy <- schema$common_columns_schema[[name]]
      if (name %in% names(cohort)) {
        if (policy == "left") {
          if (is.null(final_columns[[name]])) final_columns[[name]] <- replay_spec(spec, cohort[[name]])
          next
        }
        if (policy == "left_fill") value <- dplyr::coalesce(cohort[[name]], value)
        if (policy == "right_fill") value <- dplyr::coalesce(value, cohort[[name]])
        if (policy == "suffix") {
          old <- paste0(name, schema$suffix[1L])
          new <- paste0(name, schema$suffix[2L])
          if (any(c(old, new) %in% names(cohort)) || old == new) stop("Metadata output column names collide; choose columns or suffix")
          data.table::setnames(cohort, name, old)
          if (!is.null(final_columns[[name]])) {
            previous <- final_columns[[name]]
            previous$output <- previous$column <- old
            final_columns[[old]] <- previous
            final_columns[[name]] <- NULL
          } else {
            previous <- replay_spec(spec, cohort[[old]])
            previous$output <- previous$column <- old
            final_columns[[old]] <- previous
          }
          spec$output <- name <- new
        }
      }
      data.table::set(cohort, j = name, value = value)
      final_columns[[name]] <- replay_spec(spec, value)
    }
    # Later sources can replace a rule for a field without duplicating flags.
    for (rule in schema$qc_flags) {
      fields <- vapply(final$qc_flags, `[[`, character(1), "field")
      index <- match(rule$field, fields)
      if (is.na(index)) final$qc_flags[[length(final$qc_flags) + 1L]] <- rule else final$qc_flags[[index]] <- rule
    }
  }
  final$columns <- unname(final_columns)
  final$sample_column <- "sample"
  # Revalidate paths after merging sources and suffix policies.
  final <- .metadata_schema(.metadata_schema_json(final))
  list(cohort = cohort, schema = final)
}

.write_cohort_metadata <- function(prepared, output_data_dir) {
  cohort <- prepared$cohort
  list_columns <- names(cohort)[vapply(cohort, is.list, logical(1))]
  if (length(list_columns)) {
    cohort <- data.table::copy(cohort)
    for (column in list_columns) {
      value <- vapply(cohort[[column]], function(x) as.character(jsonlite::toJSON(x,
        auto_unbox = TRUE, null = "null", na = "null")), character(1))
      data.table::set(cohort, j = column, value = value)
    }
  }
  data.table::fwrite(cohort, file.path(output_data_dir, "output_cohort.tsv"), sep = "\t", quote = TRUE, na = "\\N")
  jsonlite::write_json(.metadata_schema_json(prepared$schema), file.path(output_data_dir, "output.schema.json"),
    auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")
}
