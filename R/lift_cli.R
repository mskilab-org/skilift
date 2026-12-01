#' Lift direct variants sample by sample
#'
#' @param cohort A TSV/CSV path or data.frame with sample (TM number) and
#'   patient (MRN) columns. Samples must be unique; patients may repeat.
#'   Optional columns named like create_metadata() arguments supply per-sample
#'   metadata, overriding metadata_args when non-missing.
#' @param direct_input Variant input accepted by read_any_variants(). Tabular
#'   files preserve leading zeros in identifiers.
#' @param output_data_dir Output directory; each sample gets filtered.events.json
#'   and metadata.json. datafiles.json contains this run's metadata in cohort order.
#' @param mc.cores Maximum concurrent samples (default 1). Each worker runs both
#'   creation functions sequentially, without nested parallelism.
#' @param sample_column Variant column matching cohort$sample. Defaults to a
#'   schema field mapped to sample, or the literal sample column when present.
#' @param patient_column Variant column matching cohort$patient. Defaults to a
#'   schema field mapped to patient, or the literal patient column when present.
#' @param schema Input-to-event schema accepted by create_filtered_events_direct().
#' @param metadata_args Named list of common create_metadata() arguments.
#'   Defaults to tumor_only mode and no assumed genome length. pair is always
#'   the TM number; sample and patient are added to the resulting metadata.
#' @param sample_pattern Optional regular expression whose full match extracts
#'   the TM number from variant sample identifiers with specimen suffixes.
#'   Non-matching identifiers are ignored. Requires a sample column.
#' @param show_all_tags Include all events in summary tags regardless of tier.
#' @param show_all_small_muts_tags Include all small mutations in summary tags.
#' @param show_all_cna_tags Include all copy-number events in summary tags.
#' @param show_all_svs_tags Include all fusion events in summary tags.
#' @details When both identity columns are present, both must match. Patient-only
#'   inputs select the same MRN's variants for each associated TM number. An input
#'   without identity columns is accepted only for a single-sample cohort.
#'   Unmatched variants are ignored; samples without variants get an empty array.
#'   Worker failures fail the run; successfully written sample files remain.
#' @return Invisibly, a data.table of metadata in cohort order.
#' @export
lift_cli <- function(cohort, direct_input, output_data_dir, mc.cores = 1L,
                     sample_column = NULL, patient_column = NULL, schema = NULL,
                     metadata_args = list(), sample_pattern = NULL,
                     show_all_tags = FALSE, show_all_small_muts_tags = FALSE,
                     show_all_cna_tags = FALSE, show_all_svs_tags = FALSE) {
  scalar_name <- function(x) is.character(x) && length(x) == 1L &&
    !is.na(x) && nzchar(x)
  if (is.character(cohort) && scalar_name(cohort)) {
    cohort <- data.table::fread(file = path.expand(cohort), keepLeadingZeros = TRUE,
      colClasses = list(character = c("sample", "patient")), check.names = FALSE)
  } else if (data.table::is.data.table(cohort)) {
    cohort <- data.table::copy(cohort)
  } else if (is.data.frame(cohort)) {
    cohort <- data.table::as.data.table(cohort)
  } else {
    stop("cohort must be a tabular file path or data.frame")
  }
  if (anyDuplicated(names(cohort))) stop("Cohort column names must be unique")
  if (!all(c("sample", "patient") %in% names(cohort))) {
    stop("Cohort requires sample (TM number) and patient (MRN) columns")
  }
  if (!nrow(cohort)) stop("Cohort must contain at least one sample")
  for (column in c("sample", "patient")) {
    values <- as.character(cohort[[column]])
    if (anyNA(values) || any(!nzchar(trimws(values)))) {
      stop("Cohort ", column, " identifiers must not be missing or empty")
    }
  }
  for (column in c("sample", "patient")) {
    data.table::set(cohort, j = column, value = as.character(cohort[[column]]))
  }
  if (anyDuplicated(cohort$sample)) stop("Cohort sample identifiers must be unique")
  if (any(cohort$sample %in% c(".", "..")) || any(grepl("[/\\\\]", cohort$sample))) {
    stop("Cohort sample identifiers must be safe directory names")
  }
  if (!is.numeric(mc.cores) || length(mc.cores) != 1L || is.na(mc.cores) ||
      !is.finite(mc.cores) || mc.cores < 1 || mc.cores != floor(mc.cores) ||
      mc.cores > .Machine$integer.max) {
    stop("mc.cores must be a positive integer")
  }
  if (.Platform$OS.type == "windows" && mc.cores > 1L) {
    stop("Parallel sample lifting requires a fork-capable platform")
  }
  if (!scalar_name(output_data_dir)) stop("output_data_dir must be a single path")
  if (!is.list(metadata_args) || (length(metadata_args) &&
      (is.null(names(metadata_args)) || anyNA(names(metadata_args)) ||
       any(!nzchar(names(metadata_args))) || anyDuplicated(names(metadata_args))))) {
    stop("metadata_args must be a named list")
  }
  metadata_columns <- setdiff(names(formals(create_metadata)), "pair")
  unknown <- setdiff(names(metadata_args), metadata_columns)
  if (length(unknown)) stop("Unknown metadata arguments: ", paste(unknown, collapse = ", "))
  metadata_defaults <- utils::modifyList(list(cohort_type = "tumor_only",
    seqnames_genome_width_or_genome_length = NULL), metadata_args, keep.null = TRUE)
  metadata_columns <- intersect(metadata_columns, names(cohort))

  # Parse once before forking; workers inherit the table via copy-on-write.
  if (scalar_name(direct_input) &&
      grepl("\\.(tsv|csv|txt|maf)(\\.(gz|bgz))?$", direct_input, ignore.case = TRUE)) {
    direct_input <- data.table::fread(file = path.expand(direct_input),
      keepLeadingZeros = TRUE, check.names = FALSE)
  }
  variants <- read_any_variants(direct_input)
  located <- !is.na(variants$seqnames) & !is.na(variants$start) & !is.na(variants$end)
  if (any(!located)) {
    warning("Omitting ", sum(!located), " rows without genomic coordinates", call. = FALSE)
    variants <- variants[located]
  }
  if (scalar_name(schema) && is.null(names(schema))) {
    schema <- jsonlite::fromJSON(schema, simplifyVector = FALSE)
  }
  schema_sources <- function(field) {
    if (is.list(schema) && length(schema) && all(vapply(schema,
        function(x) is.list(x) && all(c("id", "title", "dataIndex") %in% names(x)), logical(1)))) {
      targets <- names(schema)
      if (is.null(targets)) targets <- rep("", length(schema))
      sources <- vapply(schema, function(x) x$dataIndex, character(1))
      unnamed <- is.na(targets) | !nzchar(targets)
      targets[unnamed] <- sources[unnamed]
      return(sources[targets == field])
    }
    if (is.character(schema) || is.list(schema)) {
      return(names(schema)[vapply(as.list(schema), function(x) identical(x, field), logical(1))])
    }
    character()
  }
  resolve_column <- function(column, field) {
    if (is.null(column)) {
      mapped <- schema_sources(field)
      if (length(mapped) > 1L) stop("Multiple schema columns map to ", field)
      column <- if (length(mapped)) mapped else if (field %in% names(variants)) field else NULL
    }
    if (!is.null(column) && (!scalar_name(column) || !column %in% names(variants))) {
      stop(field, " column not found in variants: ", paste(column, collapse = ", "))
    }
    if (is.null(column)) NULL else unname(column)
  }
  sample_column <- resolve_column(sample_column, "sample")
  patient_column <- resolve_column(patient_column, "patient")
  identity_columns <- c(sample = sample_column, patient = patient_column)
  if (!length(identity_columns) && nrow(cohort) > 1L) {
    stop("Multi-sample inputs require a sample_column or patient_column mapping")
  }
  if (anyDuplicated(unname(identity_columns))) {
    stop("sample_column and patient_column must be different columns")
  }
  for (column in unname(identity_columns)) {
    data.table::set(variants, j = column, value = as.character(variants[[column]]))
  }
  if (!is.null(sample_pattern)) {
    if (!scalar_name(sample_pattern) || is.null(sample_column)) {
      stop("sample_pattern requires a sample column and a single regex")
    }
    identifiers <- variants[[sample_column]]
    matches <- regexpr(sample_pattern, identifiers, perl = TRUE)
    matched <- !is.na(identifiers) & matches > 0L
    extracted <- rep(NA_character_, length(identifiers))
    extracted[matched] <- regmatches(identifiers, matches)
    data.table::set(variants, j = sample_column, value = extracted)
  }
  if (length(identity_columns)) data.table::setindexv(variants, unname(identity_columns))
  output_data_dir <- path.expand(output_data_dir)
  if (!dir.exists(output_data_dir) && !dir.create(output_data_dir, recursive = TRUE)) {
    stop("Cannot create output directory: ", output_data_dir)
  }

  lift_sample <- function(i) {
    sample <- cohort$sample[i]
    sample_dir <- file.path(output_data_dir, sample)
    if (!dir.exists(sample_dir) && !dir.create(sample_dir)) {
      stop("Cannot create sample directory: ", sample_dir)
    }
    selected <- variants
    if (length(identity_columns)) {
      key <- cohort[i, names(identity_columns), with = FALSE]
      data.table::setnames(key, unname(identity_columns))
      rows <- variants[key, on = unname(identity_columns), which = TRUE, nomatch = 0L]
      selected <- variants[rows]
    }
    out <- create_filtered_events_direct(selected, schema = schema, pair = sample,
      out_file = file.path(sample_dir, "filtered.events.json"), return_table = TRUE)
    args <- metadata_defaults
    for (column in metadata_columns) {
      value <- cohort[[column]][[i]]
      missing_value <- is.atomic(value) && length(value) == 1L &&
        (is.na(value) || (is.character(value) && !nzchar(value)))
      if (!is.null(value) && !missing_value) {
        args[column] <- list(value)
      }
    }
    row <- cohort[i]
    row$pair <- sample
    if (identical(args$cohort_type, "heme")) {
      create_heme_highlights(events_tbl = out, jabba_gg = args$jabba_gg,
        out_file = file.path(sample_dir, "highlights.json"),
        tumor_type = args$tumor_type, cohorttuple = row)
    }
    args$summary <- create_summary(events_tbl = out, cohort_type = args$cohort_type,
      cohorttuple = row, show_all_tags = show_all_tags,
      show_all_small_muts_tags = show_all_small_muts_tags,
      show_all_cna_tags = show_all_cna_tags, show_all_svs_tags = show_all_svs_tags)
    metadata <- do.call(create_metadata, c(list(pair = sample), args))
    data.table::set(metadata, j = "sample", value = sample)
    data.table::set(metadata, j = "patient", value = cohort$patient[i])
    jsonlite::write_json(metadata, file.path(sample_dir, "metadata.json"),
      dataframe = "rows", auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")
    metadata
  }
  metadata <- parallel::mclapply(seq_len(nrow(cohort)), lift_sample,
    mc.cores = as.integer(min(mc.cores, nrow(cohort))), mc.preschedule = FALSE,
    mc.allow.recursive = FALSE)
  failed <- vapply(metadata, inherits, logical(1), "try-error")
  if (any(failed)) {
    errors <- vapply(metadata[failed], as.character, character(1))
    stop("Sample lifting failed:\n", paste(cohort$sample[failed], errors, sep = ": ", collapse = "\n"))
  }
  metadata <- data.table::rbindlist(metadata, fill = TRUE)
  jsonlite::write_json(metadata, file.path(output_data_dir, "datafiles.json"),
    dataframe = "rows", auto_unbox = TRUE, pretty = TRUE, null = "null", na = "null")
  invisible(metadata)
}

register_direct_dataset <- function(path, cohort_name, output_data_dir) {
  path <- normalizePath(path.expand(path), mustWork = TRUE)
  # Lock outside the catalog directory: its parent may be read-only.
  lock_dir <- path.expand("~/.cache/Skilift/catalog-locks")
  if (!dir.exists(lock_dir) && !dir.create(lock_dir, recursive = TRUE)) {
    stop("Cannot create catalog lock directory: ", lock_dir)
  }
  lock_path <- file.path(lock_dir, paste0(digest::digest(path, algo = "sha256", serialize = FALSE), ".lock"))
  lock <- filelock::lock(lock_path, timeout = 0)
  if (is.null(lock)) stop("Catalog is locked: ", path)
  on.exit(filelock::unlock(lock), add = TRUE)
  handle <- file(path, open = "r+b")
  on.exit(close(handle), add = TRUE)
  original <- readBin(handle, "raw", n = file.info(path)$size)
  catalog <- jsonlite::fromJSON(rawToChar(original), simplifyVector = FALSE)
  if (!is.list(catalog) || !is.null(names(catalog)) ||
      !all(vapply(catalog, function(x) is.list(x) && is.character(x$id) &&
        length(x$id) == 1L && !is.na(x$id), logical(1)))) {
    stop("datasets.json must be an array of dataset objects with string IDs")
  }
  id <- tolower(cohort_name)
  ids <- vapply(catalog, `[[`, character(1), "id")
  if (anyDuplicated(ids)) stop("Dataset IDs must be unique")
  index <- match(id, ids)
  output <- normalizePath(output_data_dir, mustWork = TRUE)
  # Preserve the deployed GPFS-to-web convention. Else use a catalog-relative
  # path, for catalogs served alongside their data (including local previews).
  if (grepl("^/gpfs/data/[^/]+/external/", output)) {
    data_path <- sub("^/gpfs/data/([^/]+)/external/", "/external/\\1/", output)
  } else {
    base <- strsplit(dirname(path), "/", fixed = TRUE)[[1]]
    target <- strsplit(output, "/", fixed = TRUE)[[1]]
    common <- 0L
    while (common < min(length(base), length(target)) &&
        base[common + 1L] == target[common + 1L]) common <- common + 1L
    data_path <- paste(c(rep("..", length(base) - common),
      target[seq_along(target) > common]), collapse = "/")
    if (!nzchar(data_path)) data_path <- "."
  }
  data_path <- paste0(data_path, "/")
  if (is.na(index)) {
    template <- jsonlite::fromJSON(system.file("extdata", "dataset-entry-template.json",
      package = "Skilift", mustWork = TRUE), simplifyVector = FALSE)
    entry <- c(list(id = id, title = cohort_name, dataPath = data_path,
      datafilesPath = paste0(data_path, "datafiles.json")), template)
    index <- length(catalog) + 1L
  } else {
    entry <- catalog[[index]]
  }
  entry$dataPath <- data_path
  entry$datafilesPath <- paste0(data_path, "datafiles.json")
  catalog[[index]] <- entry
  serialized <- charToRaw(paste0(jsonlite::toJSON(catalog,
    auto_unbox = TRUE, pretty = TRUE, null = "null"), "\n"))
  if (identical(serialized, original)) return(invisible(NULL))
  seek(handle, where = 0, origin = "start", rw = "write")
  writeBin(serialized, handle)
  truncate(handle)
  flush(handle)
  seek(handle, where = 0, origin = "start", rw = "read")
  actual <- readBin(handle, "raw", n = length(serialized) + 1L)
  if (!identical(actual, serialized)) stop("Catalog post-write verification failed: ", path)
}

#' Command-line entry point for direct sample lifting
#'
#' @details New catalog entries use the installed
#' extdata/dataset-entry-template.json. Only id, title, dataPath, and datafilesPath
#' are populated dynamically; existing entries retain their display settings.
#' @param args Command-line arguments; defaults to commandArgs(trailingOnly = TRUE).
#' @return The result of lift_cli(), invisibly, or NULL for --help.
#' @export
lift_cli_main <- function(args = commandArgs(trailingOnly = TRUE)) {
  usage <- paste(
    "Usage: Rscript R/lift_cli.R --cohort cohort.tsv --direct-input variants.tsv",
    "       --output-data-prefix output --cohort-name NAME [--datasets-json path1,path2,...]",
    "       [--mc-cores 1] [--sample-column TM]",
    "       [--patient-column MRN] [--schema schema.json]",
    "       [--metadata-args metadata.json]",
    "       [--cohort-type heme|tumor_only|paired]",
    "       [--source-dir path/to/Skilift-checkout]",
    "       [--sample-pattern '^TM[0-9]+-[0-9]+-[0-9]+']",
    "       [--show-all-tags] [--show-all-small-muts-tags]",
    "       [--show-all-cna-tags] [--show-all-svs-tags]",
    "",
    "Cohort requires sample (TM number) and patient (MRN) columns.",
    "One core runs one sample through direct events, heme highlights, summary, and metadata.",
    "Metadata arguments are a JSON object; matching cohort columns override them.",
    sep = "\n")
  if (any(args %in% c("--help", "-h"))) {
    cat(usage, "\n", sep = "")
    return(invisible(NULL))
  }
  options <- c("cohort", "direct-input", "output-data-prefix", "cohort-name", "datasets-json", "mc-cores",
    "sample-column", "patient-column", "schema", "metadata-args", "sample-pattern", "source-dir", "cohort-type")
  flags <- c("show-all-tags", "show-all-small-muts-tags", "show-all-cna-tags", "show-all-svs-tags")
  parsed <- list()
  i <- 1L
  while (i <= length(args)) {
    name <- sub("^--", "", args[i])
    if (!startsWith(args[i], "--") || !name %in% c(options, flags)) stop("Unknown option: ", args[i])
    if (name %in% names(parsed)) stop("Duplicate option: --", name)
    if (name %in% flags) {
      parsed[[name]] <- TRUE
      i <- i + 1L
      next
    }
    if (i == length(args) || startsWith(args[i + 1L], "--")) stop("Missing value for --", name)
    parsed[[name]] <- args[i + 1L]
    i <- i + 2L
  }
  required <- c("cohort", "direct-input", "output-data-prefix", "cohort-name")
  missing <- setdiff(required, names(parsed))
  if (length(missing)) stop("Missing options: --", paste(missing, collapse = ", --"), "\n", usage)
  cohort_name <- parsed[["cohort-name"]]
  if (!nzchar(trimws(cohort_name)) || cohort_name %in% c(".", "..") || grepl("[/\\\\]", cohort_name)) {
    stop("--cohort-name must be a non-empty, safe directory name")
  }
  output_data_dir <- file.path(path.expand(parsed[["output-data-prefix"]]), cohort_name)
  dataset_paths <- character()
  if (!is.null(parsed[["datasets-json"]])) {
    value <- parsed[["datasets-json"]]
    if (!nzchar(trimws(value)) || grepl(",\\s*$", value)) {
      stop("--datasets-json must contain non-empty comma-delimited paths")
    }
    dataset_paths <- trimws(strsplit(value, ",", fixed = TRUE)[[1]])
    if (any(!nzchar(dataset_paths))) {
      stop("--datasets-json must contain non-empty comma-delimited paths")
    }
    dataset_paths <- path.expand(dataset_paths)
    invalid <- !file.exists(dataset_paths) | dir.exists(dataset_paths)
    if (any(invalid)) stop("--datasets-json catalogs do not exist or are directories: ",
      paste(dataset_paths[invalid], collapse = ", "))
    dataset_paths <- unique(normalizePath(dataset_paths, mustWork = TRUE))
  }
  metadata_args <- if (is.null(parsed[["metadata-args"]])) list() else
    jsonlite::fromJSON(parsed[["metadata-args"]], simplifyVector = TRUE)
  if (!is.null(parsed[["cohort-type"]])) {
    if (!parsed[["cohort-type"]] %in% c("heme", "tumor_only", "paired")) {
      stop("--cohort-type must be heme, tumor_only, or paired")
    }
    metadata_args$cohort_type <- parsed[["cohort-type"]]
  }
  metadata <- lift_cli(cohort = parsed$cohort, direct_input = parsed[["direct-input"]],
    output_data_dir = output_data_dir,
    mc.cores = if (is.null(parsed[["mc-cores"]])) 1L else suppressWarnings(as.numeric(parsed[["mc-cores"]])),
    sample_column = parsed[["sample-column"]], patient_column = parsed[["patient-column"]],
    schema = parsed$schema, metadata_args = metadata_args,
    sample_pattern = parsed[["sample-pattern"]],
    show_all_tags = isTRUE(parsed[["show-all-tags"]]),
    show_all_small_muts_tags = isTRUE(parsed[["show-all-small-muts-tags"]]),
    show_all_cna_tags = isTRUE(parsed[["show-all-cna-tags"]]),
    show_all_svs_tags = isTRUE(parsed[["show-all-svs-tags"]]))
  for (dataset_path in dataset_paths) {
    register_direct_dataset(dataset_path, cohort_name, output_data_dir)
  }
  invisible(metadata)
}

# Do not execute when sourced or loaded as part of the package. --source-dir
# loads a checkout with pkgload; otherwise use the installed package's creators.
if (sys.nframe() == 0L && any(grepl("^--file=", commandArgs()))) {
  status <- tryCatch({
    if (!any(commandArgs(trailingOnly = TRUE) %in% c("--help", "-h"))) {
      args <- commandArgs(trailingOnly = TRUE)
      source_option <- which(args == "--source-dir")
      if (length(source_option)) {
        if (length(source_option) != 1L || source_option == length(args)) {
          stop("--source-dir requires a single checkout path")
        }
        pkgload::load_all(args[source_option + 1L], quiet = TRUE)
      }
      read_any_variants <- Skilift::read_any_variants
      create_filtered_events_direct <- Skilift::create_filtered_events_direct
      create_metadata <- Skilift::create_metadata
      create_heme_highlights <- Skilift::create_heme_highlights
      create_summary <- Skilift::create_summary
    }
    lift_cli_main()
    0L
  }, error = function(e) {
    message(conditionMessage(e))
    1L
  })
  quit(save = "no", status = status)
}
