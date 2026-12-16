test_that("direct metadata overlays nested values without erasing derived siblings", {
  schema <- list(columns = list(coverage_qc = list(
    score = list(column = "score", type = "number"),
    rate = list(column = "rate", type = "percentage"),
    existing = list(column = "absent", type = "number"))))
  result <- suppressWarnings(create_metadata("pair-1", cohort_type = "tumor_only",
    seqnames_genome_width_or_genome_length = NULL,
    added_field_values = list(coverage_qc = list(list(existing = 7, sibling = "kept"))),
    direct_input = list(score = "2.5", rate = "25%", absent = NA), direct_schema = schema))
  expect_equal(result$coverage_qc[[1]], list(existing = 7, sibling = "kept", score = 2.5, rate = 0.25))
  output <- jsonlite::fromJSON(jsonlite::toJSON(result, auto_unbox = TRUE), simplifyVector = FALSE)[[1]]
  expect_equal(output$coverage_qc$score, 2.5)
  expect_equal(output$coverage_qc$existing, 7)
  expect_identical(output$pair, "pair-1")
})

test_that("direct metadata QC rules produce pass fail and unknown arrays", {
  rules <- list(
    list(field = "metric", operator = ">=", threshold = 5, title = "Minimum"),
    list(field = "missing", operator = "<", threshold = 1, title = "Optional"))
  schema <- list(columns = list(metric = list(column = "metric", type = "number"),
    missing = list(column = "missing", type = "number")), qc_flags = rules)
  create <- function(input, schema) suppressWarnings(create_metadata("pair-1",
    cohort_type = "tumor_only", seqnames_genome_width_or_genome_length = NULL,
    direct_input = input, direct_schema = schema))
  result <- create(list(metric = 5, missing = NA), schema)
  result <- jsonlite::fromJSON(jsonlite::toJSON(result, auto_unbox = TRUE), simplifyVector = FALSE)[[1]]
  expect_identical(result$qcMetrics[[1]]$code, "PASS")
  expect_identical(result$qcMetrics[[1]]$title, "Minimum (5) >= 5")
  expect_identical(result$qcMetrics[[2]]$code, "UNKNOWN")
  single <- create(list(metric = 4), list(columns = schema$columns[1], qc_flags = rules[1]))
  output <- jsonlite::fromJSON(jsonlite::toJSON(single, auto_unbox = TRUE), simplifyVector = FALSE)[[1]]
  expect_length(output$qcMetrics, 1L)
  expect_identical(output$qcMetrics[[1]]$code, "FAIL")
  expect_identical(output$qcMetrics[[1]]$title, "Minimum (4) < 5")
})

test_that("direct JSON objects and arrays retain their metadata shape", {
  schema <- list(columns = list(details = list(column = "payload", type = "json")))
  result <- suppressWarnings(create_metadata("pair-1", cohort_type = "tumor_only",
    seqnames_genome_width_or_genome_length = NULL,
    direct_input = list(payload = '[{"code":"A"}]'), direct_schema = schema))
  output <- jsonlite::fromJSON(jsonlite::toJSON(result, auto_unbox = TRUE), simplifyVector = FALSE)[[1]]
  expect_length(output$details, 1L)
  expect_identical(output$details[[1]]$code, "A")
  expect_true(length(output$qcMetrics) > 0L)
})

test_that("dotted metadata targets nest while dotted source names remain literal", {
  schema <- list(columns = list(
    `coverage_qc.mean_depth` = list(column = "Mean.Depth", type = "number"),
    note = "coverage_qc.note"))
  result <- suppressWarnings(create_metadata("pair-1", cohort_type = "tumor_only",
    seqnames_genome_width_or_genome_length = NULL,
    direct_input = list(Mean.Depth = "500", note = "kept"), direct_schema = schema))
  output <- jsonlite::fromJSON(jsonlite::toJSON(result, auto_unbox = TRUE), simplifyVector = FALSE)[[1]]
  expect_equal(output$coverage_qc$mean_depth, 500)
  expect_identical(output$coverage_qc$note, "kept")
  expect_false("coverage_qc.mean_depth" %in% names(output))
})
