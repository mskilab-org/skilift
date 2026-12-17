# Final-event CSV format: \N = null, \A = absent, {} = an object node.
# Character values beginning with a backslash gain one escaping backslash.
.event_replay_schema <- function(schema) {
  if (!identical(schema$format, "skilift-events-v1") ||
      any(!names(schema) %in% c("format", "columns")) || !is.list(schema$columns) ||
      is.null(names(schema$columns)) || anyDuplicated(names(schema$columns))) {
    stop("Invalid final-event replay schema")
  }
  fields <- names(schema$columns)
  .event_validate_output_names(fields)
  scalar <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
  for (field in fields) {
    spec <- schema$columns[[field]]
    if (!is.list(spec) || anyDuplicated(names(spec)) ||
        any(!names(spec) %in% c("column", "type")) || !scalar(spec$column) ||
        !scalar(spec$type) || !spec$type %in% c("character", "integer", "number", "logical", "object", "json")) {
      stop("Invalid replay column descriptor: ", field)
    }
    parts <- strsplit(field, ".", fixed = TRUE)[[1L]]
    for (i in seq_len(length(parts) - 1L)) {
      parent <- paste(parts[seq_len(i)], collapse = ".")
      if (!identical(schema$columns[[parent]]$type, "object")) {
        stop("Replay path requires an object parent: ", field)
      }
    }
  }
  sources <- vapply(schema$columns, `[[`, character(1), "column")
  if (anyDuplicated(sources)) stop("Replay input columns must be unique")
  inferred <- setdiff(c("seqnames", "start", "end"), fields)
  if (!"sample" %in% fields || (length(inferred) &&
      !any(c("Variant_g", "Genome_Location") %in% fields))) {
    stop("Replay schema requires sample and coordinates or Variant_g/Genome_Location")
  }
  for (field in inferred) {
    column <- paste0(".replay_", field)
    while (column %in% sources) column <- paste0(column, "_")
    schema$columns[[field]] <- list(column = column,
      type = if (field == "seqnames") "character" else "integer")
    sources <- c(sources, column)
  }
  attr(schema, "inferred_coordinates") <- inferred
  fields <- names(schema$columns)
  mapping <- stats::setNames(fields, sources)
  attr(mapping, "event_replay") <- schema
  mapping
}

.event_escape_text <- function(value) {
  escaped <- !is.na(value) & startsWith(value, "\\")
  value[escaped] <- paste0("\\", value[escaped])
  value
}

.event_decode_cells <- function(value, type, field) {
  absent <- value == "\\A"
  missing <- value == "\\N"
  if (anyNA(value)) stop("Replay cells must use explicit missing tokens: ", field)
  present <- !absent & !missing
  text <- value[present]
  if (type == "character") {
    invalid <- startsWith(text, "\\") & !startsWith(text, "\\\\")
    if (any(invalid)) stop("Invalid replay string escape: ", field)
    escaped <- startsWith(text, "\\\\")
    text[escaped] <- substring(text[escaped], 2L)
    result <- rep(NA_character_, length(value))
    result[present] <- text
  } else if (type %in% c("number", "integer")) {
    number <- suppressWarnings(as.numeric(text))
    if (anyNA(number) || any(!is.finite(number)) ||
        (type == "integer" && any(number != trunc(number) | abs(number) > .Machine$integer.max))) {
      stop("Invalid replay numeric value: ", field)
    }
    result <- if (type == "integer") rep(NA_integer_, length(value)) else rep(NA_real_, length(value))
    result[present] <- if (type == "integer") as.integer(number) else number
  } else if (type == "logical") {
    if (any(!text %in% c("TRUE", "FALSE"))) stop("Invalid replay logical value: ", field)
    result <- rep(NA, length(value))
    result[present] <- text == "TRUE"
  } else {
    result <- vector("list", length(value))
    if (type == "object") {
      if (any(text != "{}")) stop("Invalid replay object marker: ", field)
      result[present] <- rep(list(structure(list(), names = character())), sum(present))
    } else {
      result[present] <- lapply(text, jsonlite::fromJSON, simplifyVector = FALSE)
    }
  }
  list(value = result, absent = absent, present = present)
}

.event_replay_read <- function(input, mapping) {
  if (!is.null(attr(input, "event_replay_decoded", exact = TRUE))) return(input)
  if (is.character(input) && length(input) == 1L) {
    table <- data.table::as.data.table(utils::read.csv(path.expand(input),
      colClasses = "character", check.names = FALSE, na.strings = character(),
      quote = "\"", comment.char = "", stringsAsFactors = FALSE, fileEncoding = "UTF-8"))
  } else if (is.data.frame(input)) {
    table <- data.table::copy(data.table::as.data.table(input))
  } else stop("Final-event replay input must be a CSV path or table")
  if (anyDuplicated(names(table))) stop("Replay input column names must be unique")
  schema <- attr(mapping, "event_replay", exact = TRUE)
  inferred <- attr(schema, "inferred_coordinates", exact = TRUE)
  inferred_columns <- vapply(schema$columns[inferred], `[[`, character(1), "column")
  missing <- setdiff(names(mapping), c(names(table), inferred_columns))
  if (length(missing)) stop("Replay input columns not found: ", paste(missing, collapse = ", "))
  for (column in inferred_columns) {
    data.table::set(table, j = column, value = rep("\\N", nrow(table)))
  }
  # Decode only identity and location fields here. Remaining cells stay flat until
  # after CLI sample selection, so absence masks always follow the selected rows.
  decoded <- intersect(c("sample", "patient", "seqnames", "start", "end"), names(schema$columns))
  for (field in decoded) {
    spec <- schema$columns[[field]]
    cells <- .event_decode_cells(table[[spec$column]], spec$type, field)
    if (any(cells$absent)) stop("Replay identity/location cannot be absent: ", field)
    data.table::set(table, j = spec$column, value = cells$value)
  }
  coordinates <- c("seqnames", "start", "end")
  columns <- vapply(schema$columns[coordinates], `[[`, character(1), "column")
  needed <- Reduce(`|`, lapply(columns, function(column) is.na(table[[column]])))
  sources <- intersect(c("Variant_g", "Genome_Location"), names(schema$columns))
  if (any(needed) && length(sources)) {
    values <- lapply(sources, function(field) {
      spec <- schema$columns[[field]]
      if (spec$type != "character") stop("Replay coordinate source must be character: ", field)
      .event_decode_cells(table[[spec$column]], spec$type, field)$value
    })
    for (row in which(needed)) {
      recovered <- NULL
      for (value in values) {
        text <- value[row]
        if (is.na(text)) next
        # Only the first interval/breakpoint supplies scalar coordinates.
        match <- regexec("^\\s*(?:chr)?([^:[:space:],]+):([0-9]+)(?:-([0-9]+))?(?=$|[[:space:],]|-(?:chr)?[^:]+:)",
          text, perl = TRUE)
        parts <- regmatches(text, match)[[1L]]
        if (!length(parts)) next
        start <- as.numeric(parts[3L])
        end <- if (nzchar(parts[4L])) as.numeric(parts[4L]) else start
        if (!is.finite(start) || !is.finite(end) || start < 1 || end < start ||
            end > .Machine$integer.max) next
        recovered <- list(parts[2L], as.integer(start), as.integer(end))
        break
      }
      if (is.null(recovered)) stop("Cannot recover replay coordinates for row ", row)
      for (i in seq_along(columns)) {
        if (is.na(table[[columns[i]]][row])) {
          data.table::set(table, i = row, j = columns[i], value = recovered[[i]])
        }
      }
      if (table[[columns[2L]]][row] < 1L ||
          table[[columns[3L]]][row] < table[[columns[2L]]][row]) {
        stop("Invalid recovered replay interval for row ", row)
      }
    }
  }
  attr(table, "event_replay_decoded") <- decoded
  table
}

.event_replay_project <- function(table, mapping) {
  schema <- attr(mapping, "event_replay", exact = TRUE)
  specs <- schema$columns
  decoded <- attr(table, "event_replay_decoded", exact = TRUE)
  cells <- lapply(names(specs), function(field) {
    spec <- specs[[field]]
    value <- table[[spec$column]]
    if (field %in% decoded) return(list(value = value, absent = rep(FALSE, nrow(table)), present = !is.na(value)))
    .event_decode_cells(value, spec$type, field)
  })
  names(cells) <- names(specs)
  # Children are inserted into their immediate parent, deepest paths first.
  depths <- base::lengths(strsplit(names(specs), ".", fixed = TRUE))
  for (field in names(specs)[order(depths, decreasing = TRUE)]) {
    if (!grepl(".", field, fixed = TRUE)) next
    parent <- sub("\\.[^.]+$", "", field)
    key <- sub("^.*\\.", "", field)
    child <- cells[[field]]
    if (any(!child$absent & !cells[[parent]]$present)) {
      stop("Replay child supplied beneath a missing object: ", field)
    }
    for (row in which(!child$absent)) {
      cells[[parent]]$value[[row]][key] <- list(child$value[[row]])
    }
  }
  roots <- names(specs)[depths == 1L]
  events <- data.table::as.data.table(stats::setNames(lapply(cells[roots], `[[`, "value"), roots))
  absent <- lapply(cells[roots], `[[`, "absent")
  if (any(vapply(absent, any, logical(1)))) attr(events, "event_absent") <- absent
  events
}

.event_json <- function(events) {
  absent <- attr(events, "event_absent", exact = TRUE)
  if (is.null(absent)) {
    return(jsonlite::toJSON(events, dataframe = "rows", pretty = TRUE, auto_unbox = TRUE, null = "null", na = "null"))
  }
  records <- lapply(seq_len(nrow(events)), function(row) {
    fields <- names(events)[!vapply(absent, `[`, logical(1), row)]
    stats::setNames(lapply(fields, function(field) events[[field]][[row]]), fields)
  })
  jsonlite::toJSON(records, pretty = TRUE, auto_unbox = TRUE, null = "null", na = "null")
}

.event_flatten <- function(events) {
  columns <- list()
  specs <- list()
  n <- nrow(events)
  empty <- rep(FALSE, n)
  flatten <- function(values, field, absent = empty) {
    .event_validate_output_names(field)
    missing <- if (is.list(values)) vapply(values, function(x) {
      is.null(x) || (is.atomic(x) && length(x) == 1L && is.na(x))
    }, logical(1)) else is.na(values)
    live <- which(!absent & !missing)
    type <- if (!is.list(values)) {
      if (is.integer(values)) "integer" else if (is.numeric(values)) "number" else
        if (is.logical(values)) "logical" else "character"
    } else if (all(vapply(values[live], function(x) is.list(x) && !is.null(names(x)), logical(1)))) {
      "object"
    } else {
      types <- unique(vapply(values[live], function(x) {
        if (length(x) != 1L || is.list(x)) return("json")
        if (is.integer(x)) "integer" else if (is.numeric(x)) "number" else
          if (is.logical(x)) "logical" else if (is.character(x)) "character" else "json"
      }, character(1)))
      if (length(types) == 1L) types else if (all(types %in% c("integer", "number"))) "number" else "json"
    }
    text <- rep("\\N", n)
    text[absent] <- "\\A"
    if (type == "object") {
      text[live] <- "{}"
    } else if (length(live)) {
      value <- if (is.list(values) && type != "json") unlist(values[live], use.names = FALSE) else values[live]
      text[live] <- switch(type,
        character = .event_escape_text(as.character(value)),
        number = sprintf("%.17g", value), integer = as.character(value), logical = as.character(value),
        json = vapply(value, function(x) as.character(jsonlite::toJSON(x,
          auto_unbox = TRUE, null = "null", na = "null", digits = NA)), character(1)))
    }
    columns[[field]] <<- text
    specs[[field]] <<- list(column = field, type = type)
    if (type == "object") {
      children <- unique(unlist(lapply(values[live], names), use.names = FALSE))
      if (any(vapply(values[live], function(x) anyDuplicated(names(x)) > 0L, logical(1)))) {
        stop("Duplicate nested event fields: ", field)
      }
      for (key in children) {
        if (grepl(".", key, fixed = TRUE)) stop("Nested event object keys cannot contain literal dots: ", key)
        child_absent <- rep(TRUE, n)
        child_values <- vector("list", n)
        for (row in live) {
          if (key %in% names(values[[row]])) {
            child_absent[row] <- FALSE
            child_values[row] <- list(values[[row]][[key]])
          }
        }
        flatten(child_values, paste(field, key, sep = "."), child_absent)
      }
    }
  }
  absent <- attr(events, "event_absent", exact = TRUE)
  for (field in names(events)) flatten(events[[field]], field,
    if (is.null(absent)) empty else absent[[field]])
  list(table = data.table::as.data.table(columns), columns = specs)
}

.write_event_export <- function(exports, output_data_dir) {
  fields <- unique(unlist(lapply(exports, function(x) names(x$columns)), use.names = FALSE))
  specs <- stats::setNames(vector("list", length(fields)), fields)
  # Forked workers return serialized tables without spare column capacity.
  for (i in seq_along(exports)) {
    exports[[i]]$table <- data.table::setalloccol(exports[[i]]$table, n = length(fields))
  }
  for (field in fields) {
    types <- unique(unlist(lapply(exports, function(x) {
      spec <- x$columns[[field]]
      if (is.null(spec) || !any(!x$table[[field]] %in% c("\\N", "\\A"))) return(NULL)
      spec$type
    }), use.names = FALSE))
    if (!length(types)) types <- unique(unlist(lapply(exports, function(x) x$columns[[field]]$type)))
    type <- if (length(types) == 1L) types else if (all(types %in% c("integer", "number"))) "number" else "json"
    if ("object" %in% types && type != "object") stop("Incompatible object and scalar event field: ", field)
    specs[[field]] <- list(column = field, type = type)
    for (i in seq_along(exports)) {
      old <- exports[[i]]$columns[[field]]$type
      if (is.null(old)) {
        data.table::set(exports[[i]]$table, j = field, value = rep("\\A", nrow(exports[[i]]$table)))
      } else if (type == "json" && old != "json") {
        value <- exports[[i]]$table[[field]]
        cells <- .event_decode_cells(value, old, field)
        rows <- which(cells$present)
        value[rows] <- vapply(rows, function(row) as.character(jsonlite::toJSON(cells$value[[row]],
          auto_unbox = TRUE, null = "null", na = "null", digits = NA)), character(1))
        data.table::set(exports[[i]]$table, j = field, value = value)
      }
    }
  }
  schema <- list(format = "skilift-events-v1", columns = specs)
  .event_replay_schema(schema)
  table <- data.table::rbindlist(lapply(exports, `[[`, "table"), use.names = TRUE)
  data.table::setcolorder(table, fields)
  data.table::fwrite(table, file.path(output_data_dir, "output_events.csv"), quote = TRUE)
  jsonlite::write_json(schema, file.path(output_data_dir, "output_events.schema.json"),
    auto_unbox = TRUE, pretty = TRUE)
}
