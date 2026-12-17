#' Lift direct variants sample by sample
#'
#' @param cohort A TSV/CSV path or data.frame with sample (TM number) and
#'   patient (MRN) columns. Samples must be unique; patients may repeat.
#'   Optional sample_alias and patient_alias columns supply alternate input IDs
#'   on the same row; outputs always retain canonical sample and patient IDs.
#'   Optional columns named like create_metadata() arguments supply per-sample
#'   metadata, overriding metadata_args when non-missing.
#' @param cohort_metadata Ordered list of arbitrary cohort metadata sources. Each
#'   source is a list with input (file path or table) and schema (path, inline
#'   JSON, or descriptor list). Inputs join by canonical sample ID or sample_alias.
#' @param cohort_direct_schema Optional schema for direct metadata columns on the
#'   cohort itself. Projected cohort metadata is written to output_cohort.tsv
#'   with a replayable output.schema.json.
#' @param direct_input Variant input accepted by read_any_variants(). Tabular
#'   files preserve leading zeros in identifiers; required unless metadata_only.
#' @param output_data_dir Output directory. Each sample gets metadata.json and,
#'   in full mode, filtered.events.json. datafiles.json contains run metadata in
#'   cohort order. Full runs also write output_events.csv and
#'   output_events.schema.json. Pass these as direct_input and schema to replay
#'   final events without repeating joins, tiering or coordinate formatting.
#'   Replay rejects annotations and tier; metadata-only mode leaves exports untouched.
#' @param mc.cores Maximum concurrent samples (default 1).
#' @param sample_column Variant column matching cohort$sample. Defaults to a
#'   schema field mapped to sample, or the literal sample column when present.
#' @param patient_column Variant column matching cohort$patient. Defaults to a
#'   schema field mapped to patient, or the literal patient column when present.
#' @param schema Input-to-event schema accepted by create_filtered_events_direct().
#' @param events_direct_schema Explicit final-event replay schema (path, inline
#'   JSON, or list). Its columns use the final-event replay descriptors; the
#'   skilift-events-v1 format marker is optional. Mutually exclusive with schema.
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
#' @param annotations Ordered list of annotation sources. Each source is a list
#'   with input (file path or variant table) and schema (JSON path, inline JSON,
#'   or descriptor list). Paths may contain \code{\{sample\}}. Descriptor fields:
#'   schema (right column to join role), left_schema, columns (annotation column
#'   to output JSON field), sample_column, by_alt, by_transcript, type,
#'   common_columns and common_columns_schema (common-output policies and
#'   per-column overrides from left_join_events()).
#'   The event schema's source mapped to Variant_g is preferred for annotation
#'   coordinates when present and conforming; otherwise coordinate inference applies.
#'   Column names refer to read_any_variants() output. A flat column-to-role
#'   mapping is accepted. ALT/transcript matching defaults to TRUE. Joins run in
#'   source order; selected fields are exported without another event mapping.
#'   columns also accepts output-keyed class-icon and numeric descriptors from
#'   left_join_events(). Mapping-file paths resolve relative to the schema file.
#'   Shared annotations accept canonical sample IDs or sample_alias. For
#'   \code{\{sample\}} paths the canonical path wins; otherwise its alias is used.
#' @param tier Optional post hoc tiering source: NULL (default) or "myeloseqer".
#'   Runs post_hoc_myeloseqer() after annotation joins and event projection,
#'   before JSON writing, highlights, and summary generation.
#' @param scrub_metadata Remove JSON object fields whose values are null or empty
#'   arrays from metadata.json and datafiles.json (default TRUE).
#' @param scrub_filtered_events Apply the same recursive scrubbing to
#'   filtered.events.json (default FALSE). Array elements and empty objects remain.
#' @param metadata_only Update only each cohort sample's existing metadata.json;
#'   this mode does not create or modify event files. Requires no direct_input.
#' @param metadata_policy How existing and incoming metadata are merged in
#'   metadata-only mode: left, right, left_fill, right_fill, or scratch. scratch
#'   discards existing metadata fields before applying updates; it never touches
#'   event files.
#' @param metadata_policy_schema Optional named mapping of dotted metadata paths
#'   to left, right, left_fill, or right_fill overrides.
#' @details Metadata-only mode merges metadata into existing metadata.json records
#'   and updates cohort outputs without loading variants or changing
#'   filtered.events.json. The scratch policy is destructive to metadata fields
#'   only. Event-related options and metadata_args are rejected in this mode.
#'   When both identity columns are present, both must match. Patient-only
#'   inputs select the same MRN's variants for each associated TM number. An input
#'   without identity columns is accepted only for a single-sample cohort.
#'   Unmatched variants are ignored; samples without variants get an empty array.
#'   Heme mode writes highlights.json. All full-mode runs generate summary tags
#'   from direct events and include them in metadata.json and datafiles.json.
#'   Worker failures fail the run; successfully written sample files remain.
#'   Shared annotations are read once when shared by sample; sample_pattern
#'   applies to annotation IDs, joins use original VCF coordinates when present,
#'   and raw annotation values are not reinterpreted.
#' @return Invisibly, a data.table of metadata in cohort order.
#' @export
lift_cli <- function(cohort, direct_input = NULL, output_data_dir, mc.cores = 1L,
                     sample_column = NULL, patient_column = NULL, schema = NULL,
                     metadata_args = list(), sample_pattern = NULL,
                     show_all_tags = FALSE, show_all_small_muts_tags = FALSE,
                     show_all_cna_tags = FALSE, show_all_svs_tags = FALSE,
                     annotations = list(), tier = NULL,
                     cohort_metadata = list(), cohort_direct_schema = NULL,
                     metadata_only = FALSE, metadata_policy = "right_fill",
                     metadata_policy_schema = NULL, events_direct_schema = NULL,
                     scrub_metadata = TRUE, scrub_filtered_events = FALSE) {
  for (option in c("scrub_metadata", "scrub_filtered_events")) {
    value <- get(option)
    if (!is.logical(value) || length(value) != 1L || is.na(value)) {
      stop(option, " must be TRUE or FALSE")
    }
  }
  if (!is.null(events_direct_schema)) {
    if (metadata_only) stop("events_direct_schema is not supported in metadata-only mode")
    if (!is.null(schema)) stop("Use either schema or events_direct_schema, not both")
    replay_schema <- events_direct_schema
    if (is.character(replay_schema) && length(replay_schema) == 1L) {
      replay_schema <- jsonlite::fromJSON(replay_schema, simplifyVector = FALSE)
    }
    if (!is.list(replay_schema) || is.null(replay_schema$columns)) {
      stop("events_direct_schema requires a final-event columns schema")
    }
    if (!is.null(replay_schema$format) &&
        !identical(replay_schema$format, "skilift-events-v1")) {
      stop("Unsupported events_direct_schema format")
    }
    replay_schema$format <- "skilift-events-v1"
    schema <- .event_replay_schema(replay_schema)
  }
  if (!is.logical(metadata_only) || length(metadata_only) != 1L || is.na(metadata_only)) {
    stop("metadata_only must be TRUE or FALSE")
  }
  scalar_name <- function(x) is.character(x) && length(x) == 1L &&
    !is.na(x) && nzchar(x)
  if (!metadata_only && !is.null(tier) && (!scalar_name(tier) || tier != "myeloseqer")) {
    stop("tier must be NULL or 'myeloseqer'")
  }
  post_hoc_modification <- if (is.null(tier)) NULL else post_hoc_myeloseqer
  if (is.character(cohort) && scalar_name(cohort)) {
    identity_fields <- intersect(c("sample", "patient", "sample_alias", "patient_alias"),
      names(data.table::fread(file = path.expand(cohort), nrows = 0L, check.names = FALSE)))
    cohort <- if (is.null(cohort_direct_schema)) {
      data.table::fread(file = path.expand(cohort), keepLeadingZeros = TRUE,
        colClasses = list(character = identity_fields), check.names = FALSE)
    } else data.table::as.data.table(utils::read.delim(path.expand(cohort),
      colClasses = "character", check.names = FALSE, na.strings = "\\N",
      quote = "\"", comment.char = "", stringsAsFactors = FALSE))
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
  identity_maps <- lapply(c("sample", "patient"), function(field) .cli_identity_map(cohort, field))
  prepared <- .prepare_cohort_metadata(cohort, cohort_metadata, cohort_direct_schema)
  cohort <- prepared$cohort
  names(identity_maps) <- c("sample", "patient")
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
  metadata_columns <- setdiff(names(formals(create_metadata)),
    c("pair", "direct_input", "direct_schema", "existing_metadata", "metadata_policy",
      "metadata_policy_schema", "metadata_only"))
  unknown <- setdiff(names(metadata_args), metadata_columns)
  if (length(unknown)) stop("Unknown metadata arguments: ", paste(unknown, collapse = ", "))
  metadata_defaults <- utils::modifyList(list(cohort_type = "tumor_only",
    seqnames_genome_width_or_genome_length = NULL), metadata_args, keep.null = TRUE)
  metadata_columns <- intersect(metadata_columns, names(cohort))

  if (metadata_only) {
    unused <- c(
      if (!is.null(direct_input)) "direct_input",
      if (!is.null(schema)) "schema",
      if (!is.null(sample_column)) "sample_column",
      if (!is.null(patient_column)) "patient_column",
      if (!is.null(sample_pattern)) "sample_pattern",
      if (length(annotations)) "annotations",
      if (!is.null(tier)) "tier",
      if (!identical(show_all_tags, FALSE)) "show_all_tags",
      if (!identical(show_all_small_muts_tags, FALSE)) "show_all_small_muts_tags",
      if (!identical(show_all_cna_tags, FALSE)) "show_all_cna_tags",
      if (!identical(show_all_svs_tags, FALSE)) "show_all_svs_tags",
      if (length(metadata_args)) "metadata_args",
      if (scrub_filtered_events) "scrub_filtered_events")
    if (length(unused)) {
      stop("These options are not supported in metadata-only mode: ",
        paste(unused, collapse = ", "))
    }
    return(invisible(.lift_metadata_only(cohort, prepared, output_data_dir, mc.cores,
      metadata_policy, metadata_policy_schema, scrub_metadata)))
  }
  if (is.null(direct_input)) stop("direct_input is required unless metadata_only = TRUE")
  if (!identical(metadata_policy, "right_fill") || !is.null(metadata_policy_schema)) {
    stop("metadata_policy and metadata_policy_schema are only supported in metadata-only mode")
  }

  # Parse once before forking; workers inherit the table via copy-on-write.
  schema <- .event_schema_mapping(schema)
  replay <- !is.null(attr(schema, "event_replay", exact = TRUE))
  if (replay && (length(annotations) || !is.null(tier))) {
    stop("Final-event replay cannot apply annotations or tiering")
  }
  variants <- read_any_variants(direct_input, schema = schema)
  located <- !is.na(variants$seqnames) & !is.na(variants$start) & !is.na(variants$end)
  if (any(!located)) {
    warning("Omitting ", sum(!located), " rows without genomic coordinates", call. = FALSE)
    variants <- variants[located]
  }
  schema_sources <- function(field) names(schema)[schema == field]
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
  if (!is.null(sample_pattern) && (!scalar_name(sample_pattern) || is.null(sample_column))) {
    stop("sample_pattern requires a sample column and a single regex")
  }
  for (field in names(identity_columns)) {
    column <- identity_columns[[field]]
    data.table::set(variants, j = column,
      value = .cli_canonical_ids(as.character(variants[[column]]), identity_maps[[field]],
        if (field == "sample") sample_pattern else NULL))
  }
  if (length(identity_columns)) data.table::setindexv(variants, unname(identity_columns))
  if (!is.list(annotations)) stop("annotations must be an ordered list of input/schema sources")
  annotation_sources <- lapply(seq_along(annotations), function(i) {
    source <- annotations[[i]]
    if (!is.list(source) || is.null(source$input) || anyDuplicated(names(source)) ||
        any(!names(source) %in% c("input", "schema"))) stop("Each annotation source requires input and optional schema")
    .cli_annotation_source(source$input, source$schema, paste0("annotation ", i), cohort$sample,
      sample_pattern, identity_maps$sample, schema)
  })
  if (length(annotation_sources)) names(annotation_sources) <- paste0("annotation", seq_along(annotation_sources))
  for (source in annotation_sources) {
    .event_join_keys(variants[0], source$left_schema, source$by_alt, source$by_transcript, "left")
  }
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
    annotations <- lapply(annotation_sources, function(source) source$load(sample))
    out <- create_filtered_events_direct(selected, schema = schema, pair = sample,
      return_table = TRUE,
      annotations = if (length(annotations)) annotations else NULL,
      post_hoc_modification = post_hoc_modification)
    event_json <- .event_json(out)
    if (scrub_filtered_events) event_json <- .cli_scrub_json(event_json)
    writeLines(event_json, file.path(sample_dir, "filtered.events.json"), useBytes = TRUE)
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
    direct_args <- if (length(prepared$schema$columns) || length(prepared$schema$qc_flags)) {
      list(direct_input = cohort[i], direct_schema = prepared$schema)
    } else list()
    metadata <- do.call(create_metadata, c(list(pair = sample), direct_args, args))
    data.table::set(metadata, j = "sample", value = sample)
    data.table::set(metadata, j = "patient", value = cohort$patient[i])
    .cli_write_metadata_json(metadata, file.path(sample_dir, "metadata.json"), scrub_metadata)
    list(metadata = metadata, events = .event_flatten(out))
  }
  metadata <- parallel::mclapply(seq_len(nrow(cohort)), lift_sample,
    mc.cores = as.integer(min(mc.cores, nrow(cohort))), mc.preschedule = FALSE,
    mc.allow.recursive = FALSE)
  failed <- vapply(metadata, inherits, logical(1), "try-error")
  if (any(failed)) {
    errors <- vapply(metadata[failed], as.character, character(1))
    stop("Sample lifting failed:\n", paste(cohort$sample[failed], errors, sep = ": ", collapse = "\n"))
  }
  .write_event_export(lapply(metadata, `[[`, "events"), output_data_dir)
  metadata <- data.table::rbindlist(lapply(metadata, `[[`, "metadata"), fill = TRUE)
  .cli_write_metadata_json(metadata, file.path(output_data_dir, "datafiles.json"), scrub_metadata)
  .write_cohort_metadata(prepared, output_data_dir)
  invisible(metadata)
}

# Scrub the serialized representation so NA, arrays, and objects follow jsonlite's
# existing encoding, rather than guessing their JSON types from table cells.
.cli_scrub_json <- function(json, indices = NULL) {
  scrub <- function(value) {
    if (!is.list(value)) return(value)
    if (!is.null(names(value))) {
      keep <- !vapply(value, function(x) is.null(x) ||
        (is.list(x) && !length(x) && is.null(names(x))), logical(1))
      value <- value[keep]
    }
    lapply(value, scrub)
  }
  records <- jsonlite::fromJSON(json, simplifyVector = FALSE)
  if (is.null(indices)) {
    records <- scrub(records)
  } else {
    records[indices] <- lapply(records[indices], scrub)
  }
  jsonlite::toJSON(records, auto_unbox = TRUE, pretty = TRUE,
    null = "null", na = "null", digits = NA)
}

.cli_write_metadata_json <- function(value, path, scrub_metadata, digits = 4, indices = NULL) {
  json <- jsonlite::toJSON(value, dataframe = "rows", auto_unbox = TRUE,
    pretty = TRUE, null = "null", na = "null", digits = digits)
  if (scrub_metadata) json <- .cli_scrub_json(json, indices)
  writeLines(json, path, useBytes = TRUE)
}

.cli_identity_map <- function(cohort, field) {
  canonical <- cohort[[field]]
  ids <- data.table::data.table(id = canonical, canonical = canonical)
  alias <- paste0(field, "_alias")
  if (alias %in% names(cohort)) {
    values <- as.character(cohort[[alias]])
    keep <- !is.na(values) & nzchar(trimws(values))
    ids <- data.table::rbindlist(list(ids,
      data.table::data.table(id = values[keep], canonical = canonical[keep])))
  }
  ids <- unique(ids)
  if (anyDuplicated(ids$id)) stop("Cohort ", field, " aliases conflict with another canonical identifier")
  ids
}

.cli_canonical_ids <- function(ids, mapping, pattern = NULL) {
  index <- match(ids, mapping$id)
  if (!is.null(pattern)) {
    missing <- which(is.na(index) & !is.na(ids))
    matches <- regexpr(pattern, ids[missing], perl = TRUE)
    extracted <- rep(NA_character_, length(missing))
    keep <- matches > 0L
    extracted[keep] <- regmatches(ids[missing], matches)
    ids[missing] <- extracted
    index[missing] <- match(extracted, mapping$id)
  }
  found <- which(!is.na(index))
  ids[found] <- mapping$canonical[index[found]]
  ids
}

.cli_annotation_source <- function(input, config, kind, samples, sample_pattern, sample_ids, event_schema) {
  if (is.null(input)) {
    if (!is.null(config)) stop(kind, " schema requires an annotation input")
    return(NULL)
  }
  scalar <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
  base_dir <- NULL
  if (scalar(config) && is.null(names(config))) {
    if (file.exists(path.expand(config))) base_dir <- dirname(normalizePath(path.expand(config)))
    config <- jsonlite::fromJSON(config, simplifyVector = FALSE)
  }
  if (is.null(config)) config <- list()
  flat_mapping <- is.character(config) || (is.list(config) && all(vapply(config, scalar, logical(1))))
  if (length(config) && flat_mapping) {
    roles <- c("seqnames", "start", "end", "REF", "ALT", "transcript", "locus")
    if (all(unlist(config, use.names = FALSE) %in% roles)) config <- list(schema = config)
  }
  allowed <- c("schema", "left_schema", "columns", "sample_column", "by_alt", "by_transcript", "type",
    "common_columns", "common_columns_schema")
  if (!is.list(config) || (length(config) && (is.null(names(config)) ||
      anyNA(names(config)) || any(!nzchar(names(config))) || anyDuplicated(names(config)) ||
      any(!names(config) %in% allowed)))) stop(kind, " schema must be a JSON join descriptor")
  mapping <- function(value, name) {
    if (is.null(value)) return(NULL)
    if (!(is.list(value) || is.character(value)) || is.null(names(value)) ||
        anyNA(names(value)) || any(!nzchar(names(value))) || anyDuplicated(names(value)) ||
        !all(vapply(as.list(value), scalar, logical(1)))) stop(kind, " ", name, " must be an input-to-output mapping")
    value <- stats::setNames(vapply(as.list(value), identity, character(1)), names(value))
    if (anyDuplicated(unname(value))) stop(kind, " ", name, " targets must be unique")
    value
  }
  config$schema <- mapping(config$schema, "schema")
  config$left_schema <- mapping(config$left_schema, "left_schema")
  for (flag in c("by_alt", "by_transcript")) {
    if (is.null(config[[flag]])) config[[flag]] <- TRUE
    if (!is.logical(config[[flag]]) || length(config[[flag]]) != 1L || is.na(config[[flag]])) {
      stop(kind, " ", flag, " must be TRUE or FALSE")
    }
  }
  if (is.null(config$type)) config$type <- "equal"
  config$type <- match.arg(config$type, c("equal", "any", "within", "start", "end"))
  common_options <- .event_common_columns(
    if (is.null(config$common_columns)) "suffix" else config$common_columns,
    config$common_columns_schema)
  if (!is.null(config$sample_column) && !scalar(config$sample_column)) stop(kind, " sample_column must be a column name")
  template <- scalar(input) && grepl("{sample}", input, fixed = TRUE)
  if (is.character(input)) {
    if (!scalar(input)) stop(kind, " input must be a single path")
    paths <- if (template) vapply(samples, function(s) gsub("{sample}", s, input, fixed = TRUE), character(1)) else input
    if (template) {
      alternate <- sample_ids[sample_ids$id != sample_ids$canonical]
      aliases <- alternate$id[match(samples, alternate$canonical)]
      use_alias <- !file.exists(path.expand(paths)) & !is.na(aliases)
      paths[use_alias] <- vapply(aliases[use_alias], function(s) gsub("{sample}", s, input, fixed = TRUE), character(1))
    }
    paths <- path.expand(paths)
    if (template) names(paths) <- samples
    if (any(!file.exists(paths) | dir.exists(paths))) stop(kind, " annotation file does not exist: ",
      paste(paths[!file.exists(paths) | dir.exists(paths)], collapse = ", "))
  }
  load_table <- function(value) {
    raw <- .read_variant_input(value)
    locus_schema <- event_schema[event_schema == "Variant_g" & names(event_schema) %in% names(raw)]
    table <- read_any_variants(raw, schema = locus_schema)
    sample_column <- config$sample_column
    if (is.null(sample_column) && "Tumor_Sample_Barcode" %in% names(table)) sample_column <- "Tumor_Sample_Barcode"
    if (is.null(sample_column) && "sample" %in% names(table)) sample_column <- "sample"
    if (!is.null(sample_column)) {
      if (!sample_column %in% names(table)) stop(kind, " sample column not found: ", sample_column)
      ids <- .cli_canonical_ids(as.character(table[[sample_column]]), sample_ids, sample_pattern)
      data.table::set(table, j = sample_column, value = ids)
      data.table::setindexv(table, sample_column)
    }
    columns <- config$columns
    keys <- .event_join_keys(table[0], config$schema, config$by_alt, config$by_transcript, kind)
    if (is.null(columns)) {
      selected <- setdiff(names(table), c(keys$columns, sample_column))
      columns <- stats::setNames(selected, selected)
    }
    columns <- .event_columns(columns, names(table), base_dir = base_dir)
    if (!length(columns)) stop(kind, " has no selected annotation columns")
    list(table = table, sample_column = sample_column, columns = columns)
  }
  shared <- if (!template) load_table(input) else NULL
  load <- function(sample) {
    data <- if (template) load_table(paths[[sample]]) else shared
    table <- data$table
    if (!is.null(data$sample_column)) {
      key <- stats::setNames(list(sample), data$sample_column)
      rows <- table[key, on = data$sample_column, which = TRUE, nomatch = 0L]
      table <- table[rows]
    }
    list(input = table, schema = config$schema, left_schema = config$left_schema,
      columns = data$columns, by_alt = config$by_alt, by_transcript = config$by_transcript, type = config$type,
      common_columns = common_options$policy, common_columns_schema = common_options$schema)
  }
  list(load = load, left_schema = config$left_schema, by_alt = config$by_alt, by_transcript = config$by_transcript)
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
    "Usage: Rscript R/lift_cli.R --cohort cohort.tsv [--direct-input variants.tsv]",
    "       --output-data-prefix output --cohort-name NAME [--datasets-json path1,path2,...]",
    "       [--metadata-only] [--metadata-policy right_fill] [--metadata-policy-schema JSON]",
    "       [--mc-cores 1] [--sample-column TM]",
    "       [--patient-column MRN] [--event-schema events.json]",
    "       [--events_direct_schema replay.schema.json]",
    "       [--metadata-args metadata.json]",
    "       [--scrub-metadata true|false] [--scrub-filtered-events true|false]",
    "       [--input annotations.maf --schema annotation.json] ...",
    "       [--cohort_metadata_input metadata.tsv --cohort_metadata_schema schema.json] ...",
    "       [--cohort_direct_schema schema.json]",
    "       [--cohort-type heme|tumor_only|paired]",
    "       [--tier myeloseqer]",
    "       [--source-dir path/to/Skilift-checkout]",
    "       [--sample-pattern '^TM[0-9]+-[0-9]+-[0-9]+']",
    "       [--show-all-tags] [--show-all-small-muts-tags]",
    "       [--show-all-cna-tags] [--show-all-svs-tags]",
    "",
    "Cohort requires sample (TM number) and patient (MRN) columns.",
    "Default mode runs direct events, heme highlights, summary, and metadata.",
    "Full runs write output_events.csv and output_events.schema.json for final-event replay.",
    "Replay uses --direct-input and --events_direct_schema (format marker optional).",
    "Legacy --event-schema with format skilift-events-v1 also selects replay.",
    "The two schema options are mutually exclusive; replay rejects annotation inputs and --tier.",
    "Metadata-only mode updates metadata.json without reading variants or changing event files.",
    "Metadata-only mode rejects event options, --metadata-args, and --cohort-type; direct-input is optional.",
    "Metadata policy is left, right, left_fill, right_fill, or scratch; scratch replaces metadata fields only.",
    "Metadata policy schema is a JSON dotted-path mapping (inline JSON or file path).",
    "Metadata arguments are a JSON object; matching cohort columns override them.",
    "Scrubbing recursively removes null and empty-array object fields; array elements and empty objects remain.",
    "Metadata scrubbing defaults to true (metadata.json and datafiles.json); filtered-events scrubbing defaults to false.",
    "Cohort metadata sources join on canonical IDs or sample/patient aliases.",
    sep = "\n")
  if (any(args %in% c("--help", "-h"))) {
    cat(usage, "\n", sep = "")
    return(invisible(NULL))
  }
  options <- c("cohort", "direct-input", "output-data-prefix", "cohort-name", "datasets-json", "mc-cores",
    "sample-column", "patient-column", "event-schema", "metadata-args", "sample-pattern", "source-dir", "cohort-type",
    "metadata-policy", "metadata-policy-schema",
    "input", "schema", "tier", "cohort_metadata_input", "cohort_metadata_schema", "cohort_direct_schema",
    "events_direct_schema", "scrub-metadata", "scrub-filtered-events")
  flags <- c("metadata-only", "show-all-tags", "show-all-small-muts-tags", "show-all-cna-tags", "show-all-svs-tags")
  parsed <- list()
  annotations <- list()
  pending_input <- NULL
  cohort_metadata <- list()
  pending_cohort_metadata_input <- NULL
  i <- 1L
  while (i <= length(args)) {
    name <- sub("^--", "", args[i])
    name <- switch(name, "cohort-metadata-input" = "cohort_metadata_input",
      "cohort-metadata-schema" = "cohort_metadata_schema",
      "cohort-direct-schema" = "cohort_direct_schema",
      "events-direct-schema" = "events_direct_schema", name)
    if (!startsWith(args[i], "--") || !name %in% c(options, flags)) stop("Unknown option: ", args[i])
    if (!is.null(pending_input) && name != "schema") stop("Each --input must be immediately followed by --schema")
    if (!is.null(pending_cohort_metadata_input) && name != "cohort_metadata_schema") {
      stop("Each --cohort_metadata_input must be immediately followed by --cohort_metadata_schema")
    }
    if (name %in% c("input", "schema", "cohort_metadata_input", "cohort_metadata_schema")) {
      if (i == length(args) || startsWith(args[i + 1L], "--")) stop("Missing value for --", name)
      if (name == "input") {
        pending_input <- args[i + 1L]
      } else if (name == "schema") {
        if (is.null(pending_input)) stop("--schema requires a preceding --input; use --event-schema for direct events")
        annotations[[length(annotations) + 1L]] <- list(input = pending_input, schema = args[i + 1L])
        pending_input <- NULL
      } else if (name == "cohort_metadata_input") {
        pending_cohort_metadata_input <- args[i + 1L]
      } else {
        if (is.null(pending_cohort_metadata_input)) {
          stop("--cohort_metadata_schema requires a preceding --cohort_metadata_input")
        }
        cohort_metadata[[length(cohort_metadata) + 1L]] <- list(
          input = pending_cohort_metadata_input, schema = args[i + 1L])
        pending_cohort_metadata_input <- NULL
      }
      i <- i + 2L
      next
    }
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
  if (!is.null(pending_input)) stop("Each --input requires --schema")
  if (!is.null(pending_cohort_metadata_input)) {
    stop("Each --cohort_metadata_input requires --cohort_metadata_schema")
  }
  scrub_option <- function(name, default) {
    value <- parsed[[name]]
    if (is.null(value)) return(default)
    if (!tolower(value) %in% c("true", "false")) stop("--", name, " must be true or false")
    identical(tolower(value), "true")
  }
  scrub_metadata <- scrub_option("scrub-metadata", TRUE)
  scrub_filtered_events <- scrub_option("scrub-filtered-events", FALSE)
  metadata_only <- isTRUE(parsed[["metadata-only"]])
  required <- c("cohort", "output-data-prefix", "cohort-name")
  if (!metadata_only) required <- c(required, "direct-input")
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
  if (metadata_only && !is.null(parsed[["metadata-args"]])) {
    stop("--metadata-args is not supported in metadata-only mode")
  }
  if (metadata_only && !is.null(parsed[["cohort-type"]])) {
    stop("--cohort-type is not supported in metadata-only mode")
  }
  metadata_args <- if (is.null(parsed[["metadata-args"]])) list() else
    jsonlite::fromJSON(parsed[["metadata-args"]], simplifyVector = TRUE)
  if (!is.null(parsed[["cohort-type"]])) {
    if (!parsed[["cohort-type"]] %in% c("heme", "tumor_only", "paired")) {
      stop("--cohort-type must be heme, tumor_only, or paired")
    }
    metadata_args$cohort_type <- parsed[["cohort-type"]]
  }
  policy_schema <- parsed[["metadata-policy-schema"]]
  if (!is.null(policy_schema)) {
    if (grepl("^\\s*\\{", policy_schema) || grepl("^\\s*\\[", policy_schema)) {
      policy_schema <- jsonlite::fromJSON(policy_schema, simplifyVector = FALSE)
    } else {
      policy_schema <- jsonlite::fromJSON(path.expand(policy_schema), simplifyVector = FALSE)
    }
  }
  metadata <- lift_cli(cohort = parsed$cohort, direct_input = parsed[["direct-input"]],
    output_data_dir = output_data_dir,
    mc.cores = if (is.null(parsed[["mc-cores"]])) 1L else suppressWarnings(as.numeric(parsed[["mc-cores"]])),
    sample_column = parsed[["sample-column"]], patient_column = parsed[["patient-column"]],
    schema = parsed[["event-schema"]], metadata_args = metadata_args,
    annotations = annotations, tier = parsed[["tier"]],
    sample_pattern = parsed[["sample-pattern"]],
    show_all_tags = isTRUE(parsed[["show-all-tags"]]),
    show_all_small_muts_tags = isTRUE(parsed[["show-all-small-muts-tags"]]),
    show_all_cna_tags = isTRUE(parsed[["show-all-cna-tags"]]),
    show_all_svs_tags = isTRUE(parsed[["show-all-svs-tags"]]),
    cohort_metadata = cohort_metadata, cohort_direct_schema = parsed[["cohort_direct_schema"]],
    metadata_only = metadata_only, metadata_policy = if (is.null(parsed[["metadata-policy"]])) "right_fill" else parsed[["metadata-policy"]],
    metadata_policy_schema = policy_schema, events_direct_schema = parsed[["events_direct_schema"]],
    scrub_metadata = scrub_metadata, scrub_filtered_events = scrub_filtered_events)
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
      lift_cli <- Skilift::lift_cli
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
