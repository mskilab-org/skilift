metadata_update_fixture <- function() {
  root <- tempfile()
  dir.create(root)
  records <- lapply(c("S1", "S2", "S3"), function(sample) list(pair = sample, sample = sample,
    patient = paste0("P", substr(sample, 2, 2)), summary = list(tags = "keep"),
    coverage_qc = list(mean_depth = 100, on_target = 0.9, custom = "retain"),
    custom = list(zero = 0, flag = FALSE), qcMetrics = list(list(code = "PASS", title = "Original"))))
  for (record in records) {
    dir.create(file.path(root, record$sample))
    jsonlite::write_json(list(record), file.path(root, record$sample, "metadata.json"), auto_unbox = TRUE, digits = NA)
    writeLines('[{"sentinel":"events"}]', file.path(root, record$sample, "filtered.events.json"))
    writeLines('{"sentinel":"highlights"}', file.path(root, record$sample, "highlights.json"))
  }
  records[[1]]$catalog_only <- "retained"
  jsonlite::write_json(records, file.path(root, "datafiles.json"), auto_unbox = TRUE, digits = NA)
  root
}

metadata_update_schema <- function() list(columns = list(coverage_qc = list(
  mean_depth = list(column = "depth", type = "number"),
  on_target = list(column = "rate", type = "number"))), qc_flags = list(list(
  field = "coverage_qc.mean_depth", operator = ">=", threshold = 500, title = "Depth")))

test_that("metadata-only updates preserve events, unrelated fields and other cohort records", {
  root <- metadata_update_fixture()
  on.exit(unlink(root, recursive = TRUE))
  cohort <- data.frame(sample = c("S2", "S1"), patient = c("P2", "P1"), sample_alias = c("A2", "A1"))
  source <- data.frame(sample = c("A1", "S2", "control"), depth = c(600, 200, 900), rate = c(NA_real_, 0.8, 1))
  before_events <- lapply(c("S1", "S2", "S3"), function(s) readBin(file.path(root, s, "filtered.events.json"), "raw", 1000))
  old_catalog <- jsonlite::fromJSON(file.path(root, "datafiles.json"), simplifyVector = FALSE)
  event_exports <- file.path(root, c("output_events.csv", "output_events.schema.json"))
  for (path in event_exports) writeLines("preserve event export", path)
  out <- lift_cli(cohort, output_data_dir = root, metadata_only = TRUE, mc.cores = 2,
    cohort_metadata = list(list(input = source, schema = metadata_update_schema())))
  expect_identical(out$sample, c("S2", "S1"))
  s1 <- jsonlite::fromJSON(file.path(root, "S1", "metadata.json"), simplifyVector = FALSE)[[1]]
  expect_equal(s1$coverage_qc$mean_depth, 600)
  expect_equal(s1$coverage_qc$on_target, 0.9)
  expect_identical(s1$coverage_qc$custom, "retain")
  expect_identical(s1$summary$tags, "keep")
  expect_identical(s1$custom$flag, FALSE)
  expect_length(s1$qcMetrics, 1L)
  expect_identical(s1$qcMetrics[[1]]$code, "PASS")
  catalog <- jsonlite::fromJSON(file.path(root, "datafiles.json"), simplifyVector = FALSE)
  expect_identical(vapply(catalog, `[[`, character(1), "sample"), c("S1", "S2", "S3"))
  expect_identical(catalog[[3]], old_catalog[[3]])
  expect_identical(catalog[[1]]$catalog_only, "retained")
  expect_equal(catalog[[1]]$coverage_qc$mean_depth, 600)
  for (i in seq_along(before_events)) {
    s <- paste0("S", i)
    expect_identical(readBin(file.path(root, s, "filtered.events.json"), "raw", 1000), before_events[[i]])
    expect_identical(readLines(file.path(root, s, "highlights.json")), '{"sentinel":"highlights"}')
  }
  # Replay the same patch without percentage rescaling or variant inputs.
  cohort_path <- file.path(root, "output_cohort.tsv")
  schema_path <- file.path(root, "output.schema.json")
  lift_cli(cohort_path, output_data_dir = root, metadata_only = TRUE, cohort_direct_schema = schema_path)
  replay <- jsonlite::fromJSON(file.path(root, "S1", "metadata.json"), simplifyVector = FALSE)[[1]]
  for (path in event_exports) expect_identical(readLines(path), "preserve event export")
  expect_identical(replay, s1)
})

test_that("metadata-only validates all selected metadata before publication", {
  root <- metadata_update_fixture()
  on.exit(unlink(root, recursive = TRUE))
  path <- file.path(root, "S1", "metadata.json")
  original <- readBin(path, "raw", file.info(path)$size)
  catalog_path <- file.path(root, "datafiles.json")
  original_catalog <- readBin(catalog_path, "raw", file.info(catalog_path)$size)
  cohort <- data.frame(sample = c("S1", "S2"), patient = c("P1", "P2"), depth = c(600, 700), rate = 0.8)
  writeLines('broken JSON', file.path(root, "S2", "metadata.json"))
  expect_error(lift_cli(cohort, output_data_dir = root, metadata_only = TRUE,
    cohort_direct_schema = metadata_update_schema()), "parse|lexical|Metadata update failed")
  expect_identical(readBin(path, "raw", file.info(path)$size), original)
  expect_identical(readBin(catalog_path, "raw", file.info(catalog_path)$size), original_catalog)
  expect_false(file.exists(file.path(root, "output_cohort.tsv")))
  expect_error(lift_cli(data.frame(sample = "missing", patient = "P"), output_data_dir = root,
    metadata_only = TRUE, cohort_direct_schema = list(columns = list())), "absent from datafiles")
})

test_that("metadata-only CLI omits variant input and accepts merge policies", {
  root <- metadata_update_fixture()
  on.exit(unlink(root, recursive = TRUE))
  cohort_path <- file.path(root, "cohort.tsv")
  schema_path <- file.path(root, "input.schema.json")
  policy_path <- file.path(root, "policy.json")
  data.table::fwrite(data.frame(sample = "S1", patient = "P1", depth = 600, rate = 0.7), cohort_path, sep = "\t")
  jsonlite::write_json(metadata_update_schema(), schema_path, auto_unbox = TRUE)
  jsonlite::write_json(list(coverage_qc.on_target = "left"), policy_path, auto_unbox = TRUE)
  base <- c("--metadata-only", "--cohort", cohort_path, "--cohort_direct_schema", schema_path,
    "--output-data-prefix", dirname(root), "--cohort-name", basename(root))
  lift_cli_main(c(base, "--metadata-policy", "right", "--metadata-policy-schema", policy_path))
  out <- jsonlite::fromJSON(file.path(root, "S1", "metadata.json"), simplifyVector = FALSE)[[1]]
  expect_equal(out$coverage_qc$mean_depth, 600)
  expect_equal(out$coverage_qc$on_target, 0.9)
  expect_error(lift_cli_main(c(base, "--direct-input", "unused.csv")), "metadata.only|variant|event")
  expect_error(lift_cli_main(c(base, "--tier", "myeloseqer")), "metadata.only|variant|event")
  replay_table <- utils::read.delim(file.path(root, "output_cohort.tsv"), check.names = FALSE)
  expect_equal(replay_table$coverage_qc.on_target, 0.9)
  expect_error(lift_cli_main(c(base, "--metadata-policy", "invalid")), "policy|arg")
})

test_that("metadata-only scratch resets only metadata and retains other cohort members", {
  root <- metadata_update_fixture()
  on.exit(unlink(root, recursive = TRUE))
  cohort <- data.frame(sample = "S1", patient = "P1", depth = 600, rate = NA_real_)
  lift_cli(cohort, output_data_dir = root, metadata_only = TRUE, metadata_policy = "scratch",
    cohort_direct_schema = metadata_update_schema())
  out <- jsonlite::fromJSON(file.path(root, "S1", "metadata.json"), simplifyVector = FALSE)[[1]]
  expect_null(out$summary)
  expect_null(out$custom)
  expect_null(out$coverage_qc$custom)
  expect_equal(out$coverage_qc$mean_depth, 600)
  expect_true(file.exists(file.path(root, "S1", "filtered.events.json")))
  expect_length(jsonlite::fromJSON(file.path(root, "datafiles.json"), simplifyVector = FALSE), 3L)
})

test_that("metadata-only retains flags without rules and checks identities and missing files", {
  root <- metadata_update_fixture()
  on.exit(unlink(root, recursive = TRUE))
  cohort <- data.frame(sample = "S1", patient = "P1", note = "new")
  schema <- list(columns = list(note = "note"))
  lift_cli(cohort, output_data_dir = root, metadata_only = TRUE, cohort_direct_schema = schema)
  out <- jsonlite::fromJSON(file.path(root, "S1", "metadata.json"), simplifyVector = FALSE)[[1]]
  expect_identical(out$qcMetrics, list(list(code = "PASS", title = "Original")))
  expect_identical(out$note, "new")
  cohort$patient <- "WRONG"
  expect_error(lift_cli(cohort, output_data_dir = root, metadata_only = TRUE,
    cohort_direct_schema = schema), "patient|Metadata update failed")
  unlink(file.path(root, "S1", "metadata.json"))
  expect_error(lift_cli(cohort, output_data_dir = root, metadata_only = TRUE,
    cohort_direct_schema = schema), "missing for")
})

test_that("metadata-only preserves target file modes", {
  root <- metadata_update_fixture()
  on.exit(unlink(root, recursive = TRUE))
  path <- file.path(root, "S1", "metadata.json")
  Sys.chmod(path, "0640")
  cohort <- data.frame(sample = "S1", patient = "P1", note = "changed")
  schema <- list(columns = list(note = "note"))
  lift_cli(cohort, output_data_dir = root, metadata_only = TRUE, cohort_direct_schema = schema)
  expect_equal(as.integer(file.info(path)$mode), strtoi("640", base = 8))
})
