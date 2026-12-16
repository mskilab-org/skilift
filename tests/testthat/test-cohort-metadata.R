test_that("metadata joins preserve identity and use event fill semantics", {
  cohort <- data.table::data.table(sample = c("S1", "S2", "S3"), patient = c("01", "02", "03"),
    sample_alias = c("A1", "A2", "A3"), score = c(10, NA_real_, 0), text = c("", "NA", "."))
  right <- data.frame(id = c("A2", "S1", "control"), score = c(20, 30, 99), text = c("new", "other", "unused"))
  schema <- list(sample_column = "id", columns = list(score = "score", text = "text"))
  join <- function(policy) {
    schema$common_columns <- policy
    Skilift:::.prepare_cohort_metadata(cohort, list(list(input = right, schema = schema)))$cohort
  }
  result <- join("left_fill")
  expect_equal(result$score, c(10, 20, 0))
  expect_identical(result$text, c("", "NA", "."))
  expect_identical(result$sample, cohort$sample)
  expect_identical(result$patient, cohort$patient)
  expect_equal(join("right_fill")$score, c(30, 20, 0))
  expect_equal(join("left")$score, cohort$score)
  expect_equal(join("right")$score, c(30, 20, NA_real_))
  suffixed <- join("suffix")
  expect_equal(suffixed$score___x, cohort$score)
  expect_equal(suffixed$score___y, c(30, 20, NA_real_))
  expect_identical(names(cohort), c("sample", "patient", "sample_alias", "score", "text"))
  schema$common_columns_schema <- list(score = "right_fill")
  result <- Skilift:::.prepare_cohort_metadata(cohort, list(list(input = right, schema = schema)))$cohort
  expect_equal(result$score, c(30, 20, 0))
  duplicate <- data.frame(id = c("S1", "A1"), score = 1, text = "x")
  expect_error(Skilift:::.prepare_cohort_metadata(cohort, list(list(input = duplicate, schema = schema))), "multiple rows")
  right$score <- as.character(right$score)
  schema$common_columns_schema <- NULL
  expect_error(Skilift:::.prepare_cohort_metadata(cohort, list(list(input = right, schema = schema))), "combine|convert|Can't")
})

test_that("metadata schema conversions and nested JSON replay preserve consumer values", {
  cohort <- data.table::data.table(sample = c("001", "002"), patient = c("010", "020"))
  source <- data.frame(sample = "001", rate = "25%", score = "N/A", enabled = "False",
    payload = '{"text":"x,y","values":[1,2]}', check.names = FALSE)
  schema <- list(columns = list(
    coverage_qc = list(on_target = list(column = "rate", type = "percentage")),
    score = list(column = "score", type = "number", missing = "N/A", default = 0),
    enabled = list(column = "enabled", type = "logical"),
    payload = list(column = "payload", type = "json")))
  prepared <- Skilift:::.prepare_cohort_metadata(cohort, list(list(input = source, schema = schema)))
  expect_equal(prepared$cohort$coverage_qc.on_target, c(0.25, NA_real_))
  expect_equal(prepared$cohort$score, c(0, NA_real_))
  expect_identical(prepared$cohort$enabled, c(FALSE, NA))
  projected <- Skilift:::.metadata_project(prepared$cohort[1], prepared$schema)
  expect_equal(projected$coverage_qc$on_target, 0.25)
  expect_identical(projected$payload$text, "x,y")
  expect_equal(unlist(projected$payload$values), c(1, 2))
  directory <- tempfile()
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  Skilift:::.write_cohort_metadata(prepared, directory)
  replay <- data.table::as.data.table(utils::read.delim(file.path(directory, "output_cohort.tsv"), colClasses = "character", check.names = FALSE, na.strings = "\\N"))
  result <- Skilift:::.prepare_cohort_metadata(replay, direct_schema = file.path(directory, "output.schema.json"))
  expect_identical(result$cohort$sample, cohort$sample)
  expect_identical(Skilift:::.metadata_project(result$cohort[1], result$schema), projected)
  expect_null(Skilift:::.metadata_project(result$cohort[2], result$schema)$payload)
  expect_error(Skilift:::.metadata_project(list(rate = "broken"), list(columns = list(
    coverage_qc = list(on_target = list(column = "rate", type = "percentage"))))), "Non-numeric")
  expect_error(Skilift:::.metadata_schema(list(columns = list(sample = list(column = "id")))), "identity")
  expect_error(Skilift:::.metadata_schema(list(columns = list(x = "a", y = "a.b"))), "conflict")
  remapped <- Skilift:::.metadata_project(list(`bad key` = 5), list(columns = list(`bad key` = "a")))
  expect_identical(remapped$a, 5)
})
