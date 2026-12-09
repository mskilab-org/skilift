existing_metadata_json <- function(...) {
  result <- create_metadata(pair = "S", metadata_only = TRUE, ...)
  jsonlite::fromJSON(jsonlite::toJSON(result, auto_unbox = TRUE, null = "null", na = "null", digits = NA), simplifyVector = FALSE)[[1L]]
}

test_that("existing metadata policies distinguish absent null missing and real values", {
  old <- list(pair = "S", present = 1, null = NULL, absent_from_input = "keep",
    zero = 0, flag = FALSE, blank = "", missing = NA_real_, nested = list(score = 1, sibling = "keep"))
  incoming <- list(present = 2, null = 3, new = "new", zero = 5, flag = TRUE, blank = "new",
    missing = 6, nested = list(score = 2, added = 3))
  left <- existing_metadata_json(existing_metadata = old, added_field_values = incoming, metadata_policy = "left")
  expect_equal(left$present, 1)
  expect_true("null" %in% names(left))
  expect_null(left$null)
  expect_equal(left$zero, 0)
  expect_identical(left$flag, FALSE)
  expect_identical(left$blank, "")
  expect_identical(left$new, "new")
  expect_equal(left$nested, list(score = 1, sibling = "keep", added = 3))
  right <- existing_metadata_json(existing_metadata = old, added_field_values = list(present = NULL), metadata_policy = "right")
  expect_true("present" %in% names(right))
  expect_null(right$present)
  expect_identical(right$absent_from_input, "keep")
  fill <- existing_metadata_json(existing_metadata = old, added_field_values = incoming, metadata_policy = "left_fill")
  expect_equal(fill$null, 3)
  expect_equal(fill$missing, 6)
  expect_equal(fill$zero, 0)
  expect_identical(fill$blank, "")
  fill <- existing_metadata_json(existing_metadata = old, added_field_values = list(present = NA_real_, new = 2), metadata_policy = "right_fill")
  expect_equal(fill$present, 1)
  expect_equal(fill$new, 2)
  scratch <- existing_metadata_json(existing_metadata = old, added_field_values = list(new = 2), metadata_policy = "scratch")
  expect_identical(sort(names(scratch)), c("new", "pair"))
  expect_null(scratch$nested)
  override <- existing_metadata_json(existing_metadata = old, added_field_values = incoming,
    metadata_policy = "right", metadata_policy_schema = list(nested.score = "left", present = "left_fill"))
  expect_equal(override$nested$score, 1)
  expect_equal(override$present, 1)
})

test_that("metadata-only QC uses finalized merged values and retains arrays", {
  schema <- list(columns = list(coverage_qc = list(depth = list(column = "d", type = "number"))),
    qc_flags = list(list(field = "coverage_qc.depth", title = "Depth", operator = ">=", threshold = 500)))
  old <- list(pair = "S", coverage_qc = list(depth = 500), list_value = list(list(code = "A")),
    qcMetrics = list(list(code = "PASS", title = "Original")))
  result <- existing_metadata_json(existing_metadata = old, direct_input = list(d = 200), direct_schema = schema, metadata_policy = "left")
  expect_identical(result$qcMetrics, list(list(title = "Depth (500) >= 500", code = "PASS")))
  expect_length(result$list_value, 1L)
  expect_identical(result$list_value[[1]]$code, "A")
  result <- existing_metadata_json(existing_metadata = old, direct_input = list(d = 200), direct_schema = schema, metadata_policy = "right")
  expect_identical(result$qcMetrics[[1]]$code, "FAIL")
  result <- existing_metadata_json(existing_metadata = old, direct_input = list(d = NA_real_), direct_schema = schema, metadata_policy = "right")
  expect_identical(result$qcMetrics[[1]]$code, "UNKNOWN")
  result <- existing_metadata_json(existing_metadata = old)
  expect_identical(result$qcMetrics, old$qcMetrics)
  result <- existing_metadata_json(existing_metadata = old, metadata_policy = "scratch")
  expect_false("qcMetrics" %in% names(result))
})

test_that("existing metadata accepts JSON and tables and rejects invalid records", {
  root <- tempfile(); dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  path <- file.path(root, "metadata.json")
  object <- list(pair = "S", fields = list(list(code = "A")))
  jsonlite::write_json(list(object), path, auto_unbox = TRUE)
  expect_identical(existing_metadata_json(existing_metadata = path), object)
  table <- Skilift:::.metadata_object_table(object)
  expect_identical(existing_metadata_json(existing_metadata = table), object)
  jsonlite::write_json(list(object, object), path, auto_unbox = TRUE)
  expect_error(existing_metadata_json(existing_metadata = path), "exactly one")
  expect_error(existing_metadata_json(existing_metadata = list(pair = "OTHER")), "pair")
  expect_error(existing_metadata_json(existing_metadata = data.frame(pair = c("S", "S"))), "one row")
  expect_error(existing_metadata_json(existing_metadata = object, added_field_values = list(sample = "OTHER")), "identity")
  expect_error(existing_metadata_json(existing_metadata = object, metadata_policy_schema = list(x = "suffix")), "metadata_policy_schema")
})

test_that("full metadata creation merges existing fields before evaluating schema QC", {
  schema <- list(columns = list(coverage_qc = list(depth = list(column = "d", type = "number"))),
    qc_flags = list(list(field = "coverage_qc.depth", title = "Depth", operator = ">=", threshold = 500)))
  result <- suppressWarnings(create_metadata(pair = "S", cohort_type = "tumor_only",
    seqnames_genome_width_or_genome_length = NULL, existing_metadata = list(pair = "S", coverage_qc = list(depth = 600), custom = "retain"),
    direct_input = list(d = 200), direct_schema = schema, metadata_policy = "left"))
  result <- jsonlite::fromJSON(jsonlite::toJSON(result, auto_unbox = TRUE), simplifyVector = FALSE)[[1]]
  expect_equal(result$coverage_qc$depth, 600)
  expect_identical(result$custom, "retain")
  expect_identical(result$qcMetrics[[1]]$code, "PASS")
})
