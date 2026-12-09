# Class-icon mapping resolution and row-wise annotation values.

.class_icon_stop <- function(...) stop(..., call. = FALSE)

.class_icon_mapping <- function(mapping, inputs = NULL, base_dir = NULL, key = NULL) {
  if (inherits(mapping, "skilift_class_icon_mapping") && is.null(inputs)) return(mapping)
  if (inherits(mapping, "skilift_class_icon_mapping")) {
    class(mapping) <- NULL
    mapping$columns <- NULL
  }
  if (is.character(mapping) && length(mapping) == 1L && !is.na(mapping)) {
    catalog <- jsonlite::fromJSON(system.file("extdata", "class-icon-rules.json",
      package = "Skilift", mustWork = TRUE), simplifyVector = FALSE)
    if (mapping %in% names(catalog)) {
      mapping <- catalog[[mapping]]
    } else {
      path <- path.expand(mapping)
      if (!is.null(base_dir) && !grepl("^(/|[A-Za-z]:[/\\\\])", path)) path <- file.path(base_dir, path)
      if (!file.exists(path)) .class_icon_stop("Class-icon mapping key or file not found: ", mapping)
      mapping <- jsonlite::fromJSON(path, simplifyVector = FALSE)
      if (is.list(mapping) && is.null(mapping$inputs)) {
        if (is.null(key) || !key %in% names(mapping)) .class_icon_stop("Class-icon rule key not found: ", key)
        mapping <- mapping[[key]]
      }
    }
  }
  validate_names <- function(x, allowed, where) {
    if (!is.list(x) || is.null(names(x)) || anyNA(names(x)) || any(!nzchar(names(x))) || anyDuplicated(names(x)) || any(!names(x) %in% allowed))
      .class_icon_stop("Invalid keys in class-icon ", where)
  }
  valid_named <- function(x) is.list(x) && !is.null(names(x)) && !anyNA(names(x)) && all(nzchar(names(x))) && !anyDuplicated(names(x))
  validate_names(mapping, c("inputs", "require_snv", "score", "rules"), "mapping")
  if (is.null(mapping$inputs) || !valid_named(mapping$inputs) || !length(mapping$inputs) || any(!vapply(mapping$inputs, function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x), logical(1))))
    .class_icon_stop("Class-icon inputs must map logical roles to column names")
  defaults <- mapping$inputs
  if (!is.null(inputs)) {
    if (!valid_named(inputs) || any(!names(inputs) %in% names(defaults)) || any(!vapply(inputs, function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x), logical(1))))
      .class_icon_stop("Class-icon input overrides must map existing roles to column names")
    defaults[names(inputs)] <- inputs
  }
  if (!is.null(mapping$require_snv) && (!is.logical(mapping$require_snv) || length(mapping$require_snv) != 1L || is.na(mapping$require_snv))) .class_icon_stop("require_snv must be a single logical")
  mapping$require_snv <- isTRUE(mapping$require_snv)
  if (mapping$require_snv && !all(c("ref", "alt") %in% names(defaults))) .class_icon_stop("require_snv requires ref and alt inputs")
  if (!is.null(mapping$score)) {
    validate_names(mapping$score, c("input", "value"), "score")
    if (length(mapping$score) != 1L || ("input" %in% names(mapping$score) && (!is.character(mapping$score$input) || length(mapping$score$input) != 1L || is.na(mapping$score$input) || !mapping$score$input %in% names(defaults))) || ("value" %in% names(mapping$score) && (!is.numeric(mapping$score$value) || length(mapping$score$value) != 1L || is.na(mapping$score$value)))) .class_icon_stop("score must contain an input role or numeric value")
  }
  if (!is.list(mapping$rules) || !length(mapping$rules)) .class_icon_stop("Class-icon rules must be a non-empty array")
  for (r in seq_along(mapping$rules)) {
    rule <- mapping$rules[[r]]
    validate_names(rule, c("when", "class", "desc", "missing"), "rule")
    if (!is.list(rule$when) || !length(rule$when)) .class_icon_stop("Each class-icon rule needs conditions")
    for (j in seq_along(rule$when)) {
      condition <- rule$when[[j]]
      validate_names(condition, c("input", "equals", "regex", "ignore_case", "negate", "missing", "values"), "condition")
      if (length(condition$input) != 1L || !is.character(condition$input) || is.na(condition$input) || !condition$input %in% names(defaults)) .class_icon_stop("Condition refers to unknown input role")
      missing_condition <- isTRUE(condition$missing)
      has_equals <- !is.null(condition$equals)
      has_regex <- !is.null(condition$regex)
      if (missing_condition) {
        if (has_equals || has_regex) .class_icon_stop("A missing condition cannot also use equals or regex")
      } else if (has_equals == has_regex) .class_icon_stop("Each condition needs exactly one of equals or regex, or missing=true")
      if (has_equals) {
        values <- condition$equals
        if (is.list(values) && is.null(names(values))) values <- unlist(values, use.names = FALSE)
        if (!is.character(values) || !length(values) || anyNA(values)) .class_icon_stop("equals must be non-empty character values")
        condition$equals <- values
      }
      if (has_regex) {
        if (!is.character(condition$regex) || length(condition$regex) != 1L || is.na(condition$regex)) .class_icon_stop("regex must be one string")
        tryCatch(grepl(condition$regex, "", ignore.case = isTRUE(condition$ignore_case), perl = TRUE), error = function(e) .class_icon_stop("Invalid class-icon regex: ", condition$regex))
      }
      for (flag in c("ignore_case", "negate", "missing")) if (!is.null(condition[[flag]]) && (!is.logical(condition[[flag]]) || length(condition[[flag]]) != 1L || is.na(condition[[flag]]))) .class_icon_stop(flag, " must be one logical")
      if (!is.null(condition$values)) {
        values <- condition$values
        if (is.list(values) && is.null(names(values))) values <- unlist(values, use.names = FALSE)
        if (!is.character(values) || anyNA(values)) .class_icon_stop("condition values must be character")
        condition$values <- values
      }
      if (!missing_condition && !is.null(condition$values)) .class_icon_stop("values requires missing=true")
      if (isTRUE(condition$ignore_case) && !has_regex) .class_icon_stop("ignore_case requires regex")
      rule$when[[j]] <- condition
    }
    if (!is.null(rule$missing) && (!is.logical(rule$missing) || length(rule$missing) != 1L || is.na(rule$missing))) .class_icon_stop("rule missing must be logical")
    if (!isTRUE(rule$missing) && (!is.character(rule$class) || length(rule$class) != 1L || is.na(rule$class) || !rule$class %in% c("pathogenic", "benign", "na") || !is.character(rule$desc) || length(rule$desc) != 1L || is.na(rule$desc))) .class_icon_stop("Populated rules need class and desc strings")
    mapping$rules[[r]] <- rule
  }
  referenced_roles <- unique(unlist(lapply(mapping$rules, function(rule) vapply(rule$when, `[[`, character(1), "input")), use.names = FALSE))
  referenced_roles <- union(referenced_roles, if (mapping$require_snv) c("ref", "alt") else character())
  if (!is.null(mapping$score) && "input" %in% names(mapping$score)) referenced_roles <- union(referenced_roles, mapping$score$input)
  mapping$inputs <- defaults
  mapping$columns <- unique(unname(unlist(defaults[referenced_roles], use.names = FALSE)))
  class(mapping) <- c("skilift_class_icon_mapping", class(mapping))
  mapping
}

.class_icon_values <- function(table, mapping) {
  if (!inherits(mapping, "skilift_class_icon_mapping")) .class_icon_stop("Resolve class-icon mapping before evaluating values")
  missing_columns <- setdiff(mapping$columns, names(table))
  if (length(missing_columns)) .class_icon_stop("Missing class-icon input columns: ", paste(missing_columns, collapse = ", "))
  n <- nrow(table)
  empty <- structure(list(), names = character())
  out <- rep(list(empty), n)
  if (!n) return(out)
  get_role <- function(role) {
    value <- table[[mapping$inputs[[role]]]]
    if (!is.atomic(value) || !is.null(dim(value))) .class_icon_stop("Class-icon inputs must be scalar columns")
    value
  }
  matched <- rep(FALSE, n)
  snv <- rep(TRUE, n)
  if (mapping$require_snv) {
    ref <- as.character(get_role("ref")); alt <- as.character(get_role("alt"))
    snv <- !is.na(ref) & !is.na(alt) & grepl("^[ACGTNacgtn]$", ref) & grepl("^[ACGTNacgtn]$", alt)
  }
  score_values <- NULL
  if (!is.null(mapping$score) && "input" %in% names(mapping$score)) {
    raw_score <- get_role(mapping$score$input)
    score_values <- if (is.numeric(raw_score)) raw_score else suppressWarnings(as.numeric(as.character(raw_score)))
    invalid <- snv & !is.na(raw_score) & (is.na(score_values) | !is.finite(score_values))
    if (any(invalid)) .class_icon_stop("Class-icon score is not numeric")
  }
  for (rule in mapping$rules) {
    take <- snv & !matched
    for (condition in rule$when) {
      value <- get_role(condition$input)
      if (length(value) != n) .class_icon_stop("Class-icon input column length differs from table rows")
      value <- as.character(value)
      if (!is.null(condition$equals)) {
        hit <- !is.na(value) & value %in% condition$equals
      } else if (isTRUE(condition$missing)) {
        hit <- is.na(value) | (!is.null(condition$values) & value %in% condition$values)
      } else {
        hit <- !is.na(value) & grepl(condition$regex, value, ignore.case = isTRUE(condition$ignore_case), perl = TRUE)
      }
      if (isTRUE(condition$negate)) hit <- !is.na(value) & !hit
      take <- take & hit
    }
    if (!any(take)) next
    matched[take] <- TRUE
    if (isTRUE(rule$missing)) next
    for (i in which(take)) {
      item <- list(class = rule$class)
      if (!is.null(mapping$score)) {
        if ("value" %in% names(mapping$score)) item$score <- mapping$score$value else item$score <- score_values[i]
      }
      item$desc <- rule$desc
      out[[i]] <- item
    }
  }
  out
}
