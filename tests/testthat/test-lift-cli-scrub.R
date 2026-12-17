test_that("JSON scrubbing removes only null and empty-array object fields recursively", {
  input <- '[{"null":null,"empty":[],"object":{},"nested":{"null":null,"empty":[],"zero":0,"flag":false,"text":""},"array":[null,[],{"null":null,"keep":1}]}]'
  result <- jsonlite::fromJSON(.cli_scrub_json(input), simplifyVector = FALSE)[[1L]]
  expect_setequal(names(result), c("object", "nested", "array"))
  expect_setequal(names(result$nested), c("zero", "flag", "text"))
  expect_identical(result$nested$zero, 0L)
  expect_identical(result$nested$flag, FALSE)
  expect_identical(result$nested$text, "")
  expect_identical(result$array, list(NULL, list(), list(keep = 1L)))
  expect_match(.cli_scrub_json(input), '"object": \\{\\}')
  expect_identical(as.character(.cli_scrub_json('[]')), '[]')
  expect_match(.cli_scrub_json('[{"null":null}]'), '\\{\\}')
})

test_that("CLI scrubbing defaults and explicit overrides are independent", {
  root <- tempfile()
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  cohort <- data.frame(sample = "S1", patient = "P1")
  variants <- data.frame(chr = "1", pos = 10L, REF = "A", ALT = "T",
    missing_annotation = NA_character_)
  cohort_path <- file.path(root, "cohort.tsv")
  variant_path <- file.path(root, "variants.tsv")
  data.table::fwrite(cohort, cohort_path, sep = "\t")
  data.table::fwrite(variants, variant_path, sep = "\t")
  schema <- '{"missing_annotation":"missing_annotation"}'
  args <- c("--cohort", cohort_path, "--direct-input", variant_path,
    "--output-data-prefix", root, "--event-schema", schema)
  suppressWarnings(lift_cli_main(c(args, "--cohort-name", "defaults")))
  suppressWarnings(lift_cli_main(c(args, "--cohort-name", "overrides",
    "--scrub-metadata", "false", "--scrub-filtered-events", "true")))
  read_record <- function(run, file) jsonlite::fromJSON(
    file.path(root, run, "S1", file), simplifyVector = FALSE)[[1L]]
  default_metadata <- read_record("defaults", "metadata.json")
  raw_metadata <- read_record("overrides", "metadata.json")
  expect_true(length(setdiff(names(raw_metadata), names(default_metadata))) > 0L)
  expect_true("missing_annotation" %in% names(read_record("defaults", "filtered.events.json")))
  expect_false("missing_annotation" %in% names(read_record("overrides", "filtered.events.json")))
  catalog <- jsonlite::fromJSON(file.path(root, "defaults", "datafiles.json"), simplifyVector = FALSE)
  expect_identical(catalog[[1L]], default_metadata)
  expect_identical(readLines(file.path(root, "defaults", "output_events.csv")),
    readLines(file.path(root, "overrides", "output_events.csv")))
  expect_error(lift_cli_main(c(args, "--cohort-name", "invalid", "--scrub-metadata", "maybe")),
    "must be true or false")
  expect_error(lift_cli_main(c(args, "--cohort-name", "invalid", "--scrub-filtered-events")),
    "Missing value")
  expect_error(lift_cli(cohort, variants, file.path(root, "invalid"), scrub_metadata = NA),
    "scrub_metadata must be TRUE or FALSE")
})

test_that("metadata-only scrubbing preserves unselected records and event files", {
  root <- tempfile()
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  records <- lapply(1:2, function(i) list(pair = paste0("S", i), sample = paste0("S", i),
    patient = paste0("P", i), absent = NULL, empty = list(),
    nested = list(absent = NULL, empty = list(), keep = FALSE)))
  for (record in records) {
    dir.create(file.path(root, record$sample))
    jsonlite::write_json(list(record), file.path(root, record$sample, "metadata.json"),
      auto_unbox = TRUE, null = "null")
    writeLines('[{"absent":null,"empty":[]}]', file.path(root, record$sample, "filtered.events.json"))
  }
  jsonlite::write_json(records, file.path(root, "datafiles.json"), auto_unbox = TRUE, null = "null")
  cohort <- data.frame(sample = "S1", patient = "P1")
  lift_cli(cohort, output_data_dir = root, metadata_only = TRUE, scrub_metadata = FALSE)
  raw <- jsonlite::fromJSON(file.path(root, "S1", "metadata.json"), simplifyVector = FALSE)[[1L]]
  expect_true(all(c("absent", "empty") %in% names(raw)))
  before <- readLines(file.path(root, "S1", "filtered.events.json"))
  lift_cli(cohort, output_data_dir = root, metadata_only = TRUE)
  clean <- jsonlite::fromJSON(file.path(root, "S1", "metadata.json"), simplifyVector = FALSE)[[1L]]
  expect_false(any(c("absent", "empty") %in% names(clean)))
  expect_identical(clean$nested, list(keep = FALSE))
  catalog <- jsonlite::fromJSON(file.path(root, "datafiles.json"), simplifyVector = FALSE)
  expect_identical(catalog[[1L]], clean)
  expect_identical(catalog[[2L]], records[[2L]])
  expect_identical(readLines(file.path(root, "S1", "filtered.events.json")), before)
})
