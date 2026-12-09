.metadata_existing_object <- function(input, pair = NULL) {
  if (is.null(input)) return(list())
  if (is.character(input) && length(input) == 1L && !is.na(input)) {
    if (!file.exists(input)) stop("Existing metadata file does not exist: ", input)
    input <- jsonlite::fromJSON(input, simplifyVector = FALSE)
    if (is.list(input) && is.null(names(input))) {
      if (length(input) != 1L || !is.list(input[[1L]]) || is.null(names(input[[1L]]))) {
        stop("Existing metadata JSON must contain exactly one record")
      }
      input <- input[[1L]]
    }
  } else if (is.data.frame(input)) {
    input <- .metadata_table_object(input)
  }

  if (!is.list(input) || is.null(names(input)) || anyNA(names(input)) ||
      any(!nzchar(names(input))) || anyDuplicated(names(input))) {
    stop("Existing metadata must be a named object, a one-row table, or a JSON path")
  }
  if (!is.null(pair) && "pair" %in% names(input) &&
      !identical(as.character(input$pair), as.character(pair))) {
    stop("Existing metadata pair does not match requested pair")
  }
  input
}

.metadata_object_table <- function(object) {
  if (!is.list(object) || is.null(names(object)) || anyNA(names(object)) ||
      any(!nzchar(names(object))) || anyDuplicated(names(object))) {
    stop("Metadata output must be a named object")
  }
  pair <- object$pair
  if (is.null(pair) || length(pair) != 1L || is.na(pair)) {
    stop("Metadata output requires one non-missing pair")
  }
  result <- data.table::data.table(pair = as.character(pair))
  for (name in setdiff(names(object), "pair")) {
    value <- object[[name]]
    cell <- if (is.null(value) || is.list(value) || length(value) != 1L) list(list(value)) else value
    data.table::set(result, j = name, value = cell)
  }
  result
}

.metadata_table_object <- function(table) {
  if (!is.data.frame(table) || nrow(table) != 1L) {
    stop("Metadata output table must have exactly one row")
  }
  serialized <- jsonlite::toJSON(table, auto_unbox = TRUE, digits = NA, null = "null")
  records <- jsonlite::fromJSON(serialized, simplifyVector = FALSE)
  if (is.list(records) && is.null(names(records)) && length(records) == 1L) records[[1L]] else records
}

.metadata_policy <- function(policy = "right_fill", schema = NULL) {
  choices <- c("left", "right", "left_fill", "right_fill")
  if (!is.character(policy) || length(policy) != 1L || is.na(policy) ||
      !policy %in% c(choices, "scratch")) {
    stop("metadata_policy must be left, right, left_fill, right_fill or scratch")
  }
  if (is.null(schema)) schema <- character()
  if (!(is.character(schema) || is.list(schema)) || (length(schema) &&
      (is.null(names(schema)) || anyNA(names(schema)) || any(!nzchar(names(schema))) ||
       anyDuplicated(names(schema)) || !all(vapply(as.list(schema), function(value) {
         is.character(value) && length(value) == 1L && !is.na(value) && value %in% choices
       }, logical(1)))))) {
    stop("metadata_policy_schema must map unique dotted paths to left, right, left_fill or right_fill")
  }
  schema <- stats::setNames(vapply(as.list(schema), identity, character(1)), names(schema))
  if (length(schema) && any(vapply(strsplit(names(schema), ".", fixed = TRUE), function(path) {
    any(!nzchar(path))
  }, logical(1)))) stop("metadata_policy_schema paths must not contain empty components")
  list(policy = policy, schema = schema)
}

.metadata_missing_value <- function(value) {
  is.null(value) || (is.atomic(value) && length(value) == 1L && is.na(value))
}

.metadata_is_object <- function(value) {
  is.list(value) && !is.null(names(value)) && !anyNA(names(value)) &&
    all(nzchar(names(value))) && !anyDuplicated(names(value))
}

.metadata_merge_objects <- function(existing, incoming, policy = "right_fill", schema = NULL) {
  config <- .metadata_policy(policy, schema)
  if (!.metadata_is_object(existing)) existing <- list()
  if (!.metadata_is_object(incoming)) incoming <- list()

  merge <- function(left, right, path = character()) {
    result <- list()
    keys <- union(names(left), names(right))
    for (key in keys) {
      left_present <- key %in% names(left)
      right_present <- key %in% names(right)
      left_value <- if (left_present) left[[key]] else NULL
      right_value <- if (right_present) right[[key]] else NULL
      field_path <- c(path, key)
      path_name <- paste(field_path, collapse = ".")
      selected_policy <- unname(config$schema[path_name])
      if (!length(selected_policy) || is.na(selected_policy)) selected_policy <- NULL
      if (is.null(selected_policy)) selected_policy <- config$policy

      if (!left_present) {
        value <- right_value
      } else if (!right_present) {
        value <- left_value
      } else if (.metadata_is_object(left_value) && .metadata_is_object(right_value)) {
        value <- merge(left_value, right_value, field_path)
      } else if (selected_policy == "left" ||
                 (selected_policy == "left_fill" && !.metadata_missing_value(left_value))) {
        value <- left_value
      } else if (selected_policy == "right" ||
                 (selected_policy == "right_fill" && !.metadata_missing_value(right_value))) {
        value <- right_value
      } else if (selected_policy == "left_fill") {
        value <- right_value
      } else {
        value <- left_value
      }
      result[key] <- list(value)
    }
    result
  }

  if (identical(config$policy, "scratch")) incoming else merge(existing, incoming)
}

.metadata_schema_qc <- function(object, rules) {
  if (!length(rules)) return(object)
  get_path <- function(value, path) {
    for (part in strsplit(path, ".", fixed = TRUE)[[1L]]) {
      value <- if (is.list(value) && part %in% names(value)) value[[part]] else NULL
    }
    value
  }
  compare <- list(`>=` = `>=`, `<=` = `<=`, `>` = `>`, `<` = `<`, `==` = `==`, `!=` = `!=`)
  inverse <- c(`>=` = "<", `<=` = ">", `>` = "<=", `<` = ">=", `==` = "!=", `!=` = "==")
  flags <- lapply(rules, function(rule) {
    value <- get_path(object, rule$field)
    missing <- is.null(value) || length(value) != 1L || is.na(value)
    status <- if (missing) "UNKNOWN" else if (isTRUE(compare[[rule$operator]](value, rule$threshold))) "PASS" else "FAIL"
    label <- if (!is.null(rule$label)) rule$label else as.character(rule$threshold)
    title <- if (status == "UNKNOWN") rule$title else {
      operator <- if (status == "PASS") rule$operator else inverse[[rule$operator]]
      paste0(rule$title, " (", signif(value, 3), ") ", operator, " ", label)
    }
    code <- if (status == "FAIL") {
      if (is.null(rule$code)) "FAIL" else rule$code
    } else status
    list(title = title, code = code)
  })
  object$qcMetrics <- flags
  object
}
