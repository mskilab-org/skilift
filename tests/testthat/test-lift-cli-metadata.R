test_that("CLI projects ordered cohort metadata, writes replay files, and rejoins canonical aliases", {
  directory <- tempfile()
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))

  cohort_path <- file.path(directory, "cohort.tsv")
  variants_path <- file.path(directory, "variants.tsv")
  first_path <- file.path(directory, "first.tsv")
  second_path <- file.path(directory, "second.tsv")
  first_schema_path <- file.path(directory, "first-schema.json")
  second_schema_path <- file.path(directory, "second-schema.json")
  direct_schema_path <- file.path(directory, "direct-schema.json")
  data.table::fwrite(data.frame(sample = c("S1", "S2"), patient = c("P1", "P2"),
    sample_alias = c("old1", "old2"), direct_score = c("0.4", "NA")), cohort_path, sep = "\t")
  data.table::fwrite(data.frame(sample = c("S1", "S2"), chr = "1", pos = c(10L, 20L),
    REF = "A", ALT = "T"), variants_path, sep = "\t")
  data.table::fwrite(data.frame(sample_alias = c("old2", "old1"), score = c("0.6", "0.9")),
    first_path, sep = "\t")
  data.table::fwrite(data.frame(sample = c("S1", "S2"), note = c("one", "two")),
    second_path, sep = "\t")
  first_schema <- list(sample_column = "sample_alias", common_columns = "left_fill",
    columns = list(qc = list(score = list(column = "score", type = "number"))))
  second_schema <- list(columns = list(qc = list(note = list(column = "note"))))
  direct_schema <- list(columns = list(qc = list(score = list(column = "direct_score", type = "number", missing = "NA"))),
    qc_flags = list(list(field = "qc.score", operator = ">=", threshold = 0.5,
      title = "Minimum score")))
  jsonlite::write_json(first_schema, first_schema_path, auto_unbox = TRUE)
  jsonlite::write_json(second_schema, second_schema_path, auto_unbox = TRUE)
  jsonlite::write_json(direct_schema, direct_schema_path, auto_unbox = TRUE)

  base <- c("--cohort", cohort_path, "--direct-input", variants_path,
    "--output-data-prefix", directory, "--event-schema",
    jsonlite::toJSON(list(sample = "sample"), auto_unbox = TRUE))
  output <- file.path(directory, "metadata-out")
  suppressWarnings(lift_cli_main(c(base, "--cohort-name", "metadata-out",
    "--cohort_metadata_input", first_path, "--cohort_metadata_schema", first_schema_path,
    "--cohort-metadata-input", second_path, "--cohort-metadata-schema", second_schema_path,
    "--cohort-direct-schema", direct_schema_path)))

  sample_one <- jsonlite::fromJSON(file.path(output, "S1", "metadata.json"), simplifyVector = FALSE)[[1]]
  sample_two <- jsonlite::fromJSON(file.path(output, "S2", "metadata.json"), simplifyVector = FALSE)[[1]]
  expect_equal(sample_one$qc, list(score = 0.4, note = "one"))
  expect_equal(sample_two$qc, list(score = 0.6, note = "two"))
  expect_identical(sample_one$qcMetrics[[1]]$code, "FAIL")
  expect_identical(sample_two$qcMetrics[[1]]$code, "PASS")

  replay_cohort <- file.path(output, "output_cohort.tsv")
  replay_schema <- file.path(output, "output.schema.json")
  expect_true(file.exists(replay_cohort))
  expect_true(file.exists(replay_schema))
  replay <- file.path(directory, "replay")
  suppressWarnings(lift_cli_main(c("--cohort", replay_cohort, "--direct-input", variants_path,
    "--output-data-prefix", directory, "--cohort-name", "replay", "--event-schema",
    jsonlite::toJSON(list(sample = "sample"), auto_unbox = TRUE),
    "--cohort_direct_schema", replay_schema)))
  for (sample in c("S1", "S2")) {
    original <- jsonlite::fromJSON(file.path(output, sample, "metadata.json"), simplifyVector = FALSE)[[1]]
    replayed <- jsonlite::fromJSON(file.path(replay, sample, "metadata.json"), simplifyVector = FALSE)[[1]]
    expect_equal(replayed$qc, original$qc)
    expect_equal(replayed$qcMetrics, original$qcMetrics)
  }
})

test_that("CLI validates cohort metadata source pairs and direct schema uniqueness", {
  directory <- tempfile()
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  cohort_path <- file.path(directory, "cohort.tsv")
  variants_path <- file.path(directory, "variants.tsv")
  data.table::fwrite(data.frame(sample = "S1", patient = "P1"), cohort_path, sep = "\t")
  data.table::fwrite(data.frame(sample = "S1", chr = "1", pos = 1L, REF = "A", ALT = "T"),
    variants_path, sep = "\t")
  base <- c("--cohort", cohort_path, "--direct-input", variants_path,
    "--output-data-prefix", directory, "--cohort-name", "bad")
  expect_error(lift_cli_main(c(base, "--cohort_metadata_input", "metadata.tsv")),
    "requires --cohort_metadata_schema")
  expect_error(lift_cli_main(c(base, "--cohort_metadata_schema", "schema.json")),
    "requires a preceding --cohort_metadata_input")
  expect_error(lift_cli_main(c(base, "--cohort_metadata_input", "metadata.tsv", "--cohort-name", "bad")),
    "immediately followed")
  expect_error(lift_cli_main(c(base, "--cohort-metadata-input")), "Missing value")
  expect_error(lift_cli_main(c(base, "--cohort_direct_schema", "one.json",
    "--cohort-direct-schema", "two.json")), "Duplicate option")
})
