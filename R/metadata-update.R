.metadata_update_record <- function(record, row, schema, policy, policies) {
  sample <- row$sample[[1L]]
  if (!is.null(record$pair) && !identical(as.character(record$pair), sample)) {
    stop("Existing metadata pair does not match cohort sample: ", sample)
  }
  if (!is.null(record$sample) && !identical(as.character(record$sample), sample)) {
    stop("Existing metadata sample does not match cohort sample: ", sample)
  }
  if (!is.null(record$patient) && !identical(as.character(record$patient), row$patient[[1L]])) {
    stop("Existing metadata patient does not match cohort patient: ", sample)
  }
  basic <- intersect(c("tumor_type", "tumor_details", "disease", "primary_site", "inferred_sex"), names(row))
  additions <- lapply(basic, function(field) row[[field]][[1L]])
  names(additions) <- basic
  result <- create_metadata(pair = sample, existing_metadata = record,
    metadata_only = TRUE, metadata_policy = policy, metadata_policy_schema = policies,
    direct_input = row, direct_schema = schema, added_field_values = additions)
  # Serialize the table representation once to preserve object/array boundaries.
  result <- jsonlite::fromJSON(jsonlite::toJSON(result, dataframe = "rows", auto_unbox = TRUE,
    null = "null", na = "null", digits = NA), simplifyVector = FALSE)[[1L]]
  result$pair <- result$sample <- sample
  result$patient <- row$patient[[1L]]
  result
}

.lift_metadata_only <- function(cohort, prepared, output_data_dir, mc.cores,
                                metadata_policy, metadata_policy_schema, scrub_metadata = TRUE) {
  output_data_dir <- normalizePath(path.expand(output_data_dir), mustWork = TRUE)
  config <- .metadata_policy(metadata_policy, metadata_policy_schema)
  metadata_policy <- config$policy
  metadata_policy_schema <- config$schema
  lock_dir <- path.expand("~/.cache/Skilift/metadata-locks")
  if (!dir.exists(lock_dir) && !dir.create(lock_dir, recursive = TRUE)) stop("Cannot create metadata lock directory")
  lock_path <- file.path(lock_dir, paste0(digest::digest(output_data_dir, algo = "sha256", serialize = FALSE), ".lock"))
  lock <- filelock::lock(lock_path, timeout = 0)
  if (is.null(lock)) stop("Cohort metadata is locked: ", output_data_dir)
  on.exit(filelock::unlock(lock), add = TRUE)
  datafiles_path <- file.path(output_data_dir, "datafiles.json")
  records <- jsonlite::fromJSON(datafiles_path, simplifyVector = FALSE)
  datafiles_path <- normalizePath(datafiles_path, mustWork = TRUE)
  if (!is.list(records) || !is.null(names(records)) || !all(vapply(records, function(record) {
    is.list(record) && !is.null(names(record))
  }, logical(1)))) stop("datafiles.json must contain an array of metadata objects")
  ids <- vapply(records, function(record) {
    id <- if (!is.null(record$sample)) record$sample else record$pair
    if (!is.character(id) || length(id) != 1L || is.na(id) || !nzchar(id)) {
      stop("datafiles.json records require a sample or pair identifier")
    }
    id
  }, character(1))
  if (anyDuplicated(ids)) stop("datafiles.json sample identifiers must be unique")
  indices <- match(cohort$sample, ids)
  if (anyNA(indices)) stop("Cohort samples absent from datafiles.json: ", paste(cohort$sample[is.na(indices)], collapse = ", "))
  paths <- file.path(output_data_dir, cohort$sample, "metadata.json")
  missing <- !file.exists(paths)
  if (any(missing)) stop("Existing metadata.json missing for: ", paste(cohort$sample[missing], collapse = ", "))
  paths <- vapply(paths, normalizePath, character(1), mustWork = TRUE)
  if (anyDuplicated(paths)) stop("Selected metadata paths resolve to the same file")
  # Read and compute every update before any write, including catalog records.
  updates <- parallel::mclapply(seq_len(nrow(cohort)), function(i) {
    old <- .metadata_existing_object(paths[i], pair = cohort$sample[i])
    list(sample = .metadata_update_record(old, cohort[i], prepared$schema,
      metadata_policy, metadata_policy_schema),
      catalog = .metadata_update_record(records[[indices[i]]], cohort[i], prepared$schema,
        metadata_policy, metadata_policy_schema))
  }, mc.cores = as.integer(min(mc.cores, nrow(cohort))), mc.preschedule = FALSE, mc.allow.recursive = FALSE)
  failed <- vapply(updates, inherits, logical(1), "try-error")
  if (any(failed)) stop("Metadata update failed before publication: ", paste(cohort$sample[failed], collapse = ", "))
  updated <- lapply(updates, `[[`, "sample")
  for (i in seq_len(nrow(cohort))) records[[indices[i]]] <- updates[[i]]$catalog
  staged <- character()
  on.exit(unlink(staged), add = TRUE)
  destinations <- character()
  stage <- function(value, destination, scrub_indices = NULL) {
    destination <- if (file.exists(destination)) normalizePath(destination, mustWork = TRUE) else destination
    temporary <- tempfile(".metadata-update-", tmpdir = dirname(destination))
    staged <<- c(staged, temporary)
    destinations <<- c(destinations, destination)
    .cli_write_metadata_json(value, temporary, scrub_metadata, digits = NA, indices = scrub_indices)
    if (file.exists(destination)) Sys.chmod(temporary, file.info(destination)$mode)
  }
  for (i in seq_along(updated)) stage(list(updated[[i]]), paths[i])
  stage(records, datafiles_path, scrub_indices = indices)
  # Replay artifacts use the same staging protocol as metadata JSON.
  # Replay uses effective values, including fields retained by keep/fill policies.
  for (spec in prepared$schema$columns) {
    path <- strsplit(spec$output, ".", fixed = TRUE)[[1L]]
    values <- lapply(updated, function(record) {
      for (part in path) record <- if (is.list(record)) record[[part]] else NULL
      record
    })
    if (spec$type != "json") values <- unlist(lapply(values, function(value) {
      if (is.null(value)) NA else value
    }), recursive = FALSE, use.names = FALSE)
    data.table::set(prepared$cohort, j = spec$output, value = values)
  }
  scratch <- tempfile("metadata-replay-")
  dir.create(scratch)
  on.exit(unlink(scratch, recursive = TRUE), add = TRUE)
  .write_cohort_metadata(prepared, scratch)
  for (name in c("output_cohort.tsv", "output.schema.json")) {
    destination <- file.path(output_data_dir, name)
    temporary <- tempfile(".metadata-update-", tmpdir = output_data_dir)
    staged <- c(staged, temporary)
    destinations <- c(destinations, destination)
    if (!file.copy(file.path(scratch, name), temporary)) stop("Cannot stage replay artifact: ", name)
    if (file.exists(destination)) Sys.chmod(temporary, file.info(destination)$mode)
  }
  if (anyDuplicated(destinations)) stop("Metadata publication destinations must be unique")
  for (i in seq_along(staged)) {
    if (!file.rename(staged[i], destinations[i])) stop("Cannot publish metadata update: ", destinations[i])
  }
  invisible(data.table::rbindlist(lapply(updated, .metadata_object_table), fill = TRUE))
}
