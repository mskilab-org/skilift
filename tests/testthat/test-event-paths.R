test_that("dotted event outputs preserve scalar fields and omit missing children", {
  input <- data.table::data.table(chr = "1", pos = 1:4, REF = "A", ALT = "T",
    Sample = "S1", Genes = "TET2", Amino.Acid.Change = "p.Ser708Leu",
    Frequency = c(0, 0.25, NA_real_, 0.5), Tier = c(1L, 2L, 3L, 2L),
    am_class = c("benign", NA, "pathogenic", NA),
    am_score = c("0", "\\N", NA, NA), am_desc = c("", NA, "Damaging", NA),
    flag = c(FALSE, NA, TRUE, NA), detail = c("kept", NA, NA, NA))
  before <- data.table::copy(input)
  schema <- list(Sample = "sample", Genes = "gene", Amino.Acid.Change = "Variant",
    Frequency = "VAF", am_class = "AlphaMissense.class", am_desc = "AlphaMissense.desc",
    `AlphaMissense.score` = list(column = "am_score", viewType = "formatted-number",
      missing = list("\\N", "")), flag = "evidence.reviewed", detail = "evidence.source.name")
  path <- tempfile(fileext = ".json")
  on.exit(unlink(path))
  json <- create_filtered_events_direct(input, schema = schema, out_file = path)
  records <- jsonlite::fromJSON(json, simplifyVector = FALSE)
  expect_identical(jsonlite::fromJSON(path, simplifyVector = FALSE), records)
  expect_identical(input, before)
  expect_equal(records[[1]]$AlphaMissense, list(class = "benign", desc = "", score = 0))
  empty <- structure(list(), names = character())
  expect_identical(records[[2]]$AlphaMissense, empty)
  expect_identical(records[[4]]$AlphaMissense, empty)
  expect_identical(records[[3]]$AlphaMissense, list(class = "pathogenic", desc = "Damaging"))
  expect_identical(records[[1]]$evidence, list(reviewed = FALSE, source = list(name = "kept")))
  expect_identical(records[[2]]$evidence, empty)
  expect_identical(records[[3]]$evidence, list(reviewed = TRUE))
  expect_identical(vapply(records, `[[`, character(1), "sample"), rep("S1", 4))
  expect_identical(vapply(records, `[[`, character(1), "gene"), rep("TET2", 4))
  expect_identical(vapply(records, `[[`, character(1), "Variant"), input$Amino.Acid.Change)
  expect_equal(vapply(records, `[[`, numeric(1), "Tier"), input$Tier)
  expect_equal(records[[1]]$VAF, 0)
  expect_null(records[[3]]$VAF)
  expect_identical(records[[1]]$Variant_g, "1:1-1 A>T")
  expect_false(any(grepl(".", names(records[[1]]), fixed = TRUE)))
  table <- create_filtered_events_direct(input, schema = schema, return_table = TRUE)
  expect_equal(table$AlphaMissense, lapply(records, `[[`, "AlphaMissense"))
  expect_identical(table$VAF, input$Frequency)
  expect_identical(as.character(create_filtered_events_direct(input[0], schema = schema)), "[]")
  expect_identical(create_filtered_events_direct(input[0], schema = schema,
    return_table = TRUE)$AlphaMissense, list())
})

test_that("literal dotted sources and descriptor forms project nested event paths", {
  input <- data.frame(chr = "1", pos = 10L, REF = "A", ALT = "T",
    Amino.Acid.Change = "p.Ser708Leu", AlphaMissense.class = "benign",
    AlphaMissense.score = 0.1, AlphaMissense.desc = "Likely Benign")
  mapping <- c(Amino.Acid.Change = "Variant", AlphaMissense.class = "AlphaMissense.class",
    AlphaMissense.score = "AlphaMissense.score", AlphaMissense.desc = "AlphaMissense.desc")
  descriptors <- lapply(names(mapping), function(column) list(id = column, title = column, dataIndex = column))
  names(descriptors) <- unname(mapping)
  inline <- jsonlite::toJSON(as.list(mapping), auto_unbox = TRUE)
  path <- tempfile(fileext = ".json")
  on.exit(unlink(path))
  writeLines(inline, path)
  for (schema in list(mapping, descriptors, inline, path)) {
    record <- jsonlite::fromJSON(create_filtered_events_direct(input, schema = schema),
      simplifyVector = FALSE)[[1]]
    expect_identical(record$Variant, "p.Ser708Leu")
    expect_identical(record$AlphaMissense,
      list(class = "benign", score = 0.1, desc = "Likely Benign"))
  }
})

test_that("annotation output paths assemble after joins and hooks without changing existing objects", {
  input <- data.table::data.table(chr = "1", pos = 1:3, REF = "A", ALT = "T", Transcript = "TX")
  right <- data.table::copy(input[1:2])
  right[, classification := c("benign", NA_character_)]
  right[, score := c(0.1, NA_real_)]
  right[, payload := list(list(class = "pathogenic", desc = "Existing"),
    structure(list(), names = character()))]
  right[, note := list("present", NULL)]
  annotations <- list(source = list(input = right, columns = c(
    classification = "AlphaMissense.class", score = "AlphaMissense.score",
    payload = "ExistingIcon", note = "details.note")))
  out <- create_filtered_events_direct(input, annotations = annotations,
    return_table = TRUE, post_hoc_modification = function(events) {
      events[["AlphaMissense.score"]][1L] <- 0.2
      events
    })
  expect_identical(out$AlphaMissense[[1]], list(class = "benign", score = 0.2))
  empty <- structure(list(), names = character())
  expect_identical(out$AlphaMissense[2:3], list(empty, empty))
  expect_identical(out$details, list(list(note = "present"), empty, empty))
  expect_identical(out$ExistingIcon[[1]], list(class = "pathogenic", desc = "Existing"))
  expect_identical(out$ExistingIcon[[2]], empty)
})

test_that("invalid and conflicting event paths fail before JSON is written", {
  input <- data.frame(chr = "1", pos = 10L, a = "benign", b = "desc")
  output <- tempfile(fileext = ".json")
  on.exit(unlink(output))
  for (field in c(".class", "AlphaMissense.", "AlphaMissense..class")) {
    expect_error(create_filtered_events_direct(input, schema = c(a = field), out_file = output),
      "output path.*components")
  }
  for (schema in list(c(a = "AlphaMissense", b = "AlphaMissense.class"),
      c(a = "AlphaMissense.class", b = "AlphaMissense"),
      c(a = "details.source", b = "details.source.name"),
      c(a = "gene.class"), c(a = "VAF.score"))) {
    expect_error(create_filtered_events_direct(input, schema = schema, out_file = output), "conflict")
  }
  right <- data.frame(chr = "1", pos = 10L, a = "benign", b = "desc")
  annotations <- list(source = list(input = right, by_alt = FALSE, by_transcript = FALSE,
    columns = c(a = "AlphaMissense", b = "AlphaMissense.class")))
  expect_error(create_filtered_events_direct(input, annotations = annotations, out_file = output), "conflict")
  expect_false(file.exists(output))
})

test_that("nested object keys use valid identifier components", {
  expect_silent(Skilift:::.event_validate_objects(list(Alpha = list(score = 1))))
  expect_error(Skilift:::.event_validate_objects(list(Alpha = list(`bad.key` = 1))),
    "Event object keys")
  events <- data.table::data.table(value = I(list(list(Alpha = list(`bad key` = 1)))))
  expect_error(Skilift:::.event_validate_objects(events), "Event object keys")
  expect_error(Skilift:::.event_validate_objects(data.table::data.table(`bad key` = 1)),
    "Event output path components")
})

test_that("CLI CSV inputs nest dotted event columns and preserve empty samples", {
  directory <- tempfile()
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  cohort <- file.path(directory, "cohort.tsv")
  variants <- file.path(directory, "variants.csv")
  schema <- file.path(directory, "events.json")
  data.table::fwrite(data.frame(sample = c("S1", "S2", "S3"), patient = c("P1", "P2", "P3")),
    cohort, sep = "\t")
  data.table::fwrite(data.frame(Sample = c("S1", "S2", "S1"), Locus = "chr1:10",
    Genes = "TET2", Amino.Acid.Change = "p.Ser708Leu", Frequency = c(0, 0.5, 0.25),
    AlphaMissense.class = c("benign", NA, "pathogenic"),
    AlphaMissense.score = c(0.1, NA, 0.9), AlphaMissense.desc = c("Benign", NA, "Pathogenic")),
    variants, na = "NA")
  jsonlite::write_json(list(Sample = "sample", Locus = "Variant_g", Genes = "gene",
    Amino.Acid.Change = "Variant", Frequency = "VAF", AlphaMissense.class = "AlphaMissense.class",
    AlphaMissense.score = "AlphaMissense.score", AlphaMissense.desc = "AlphaMissense.desc"),
    schema, auto_unbox = TRUE)
  suppressWarnings(lift_cli_main(c("--cohort", cohort, "--direct-input", variants,
    "--event-schema", schema, "--output-data-prefix", directory, "--cohort-name", "nested")))
  events <- function(sample) jsonlite::fromJSON(file.path(directory, "nested", sample,
    "filtered.events.json"), simplifyVector = FALSE)
  s1 <- events("S1")
  expect_identical(vapply(s1, `[[`, character(1), "sample"), c("S1", "S1"))
  expect_identical(s1[[1]]$AlphaMissense, list(class = "benign", score = 0.1, desc = "Benign"))
  expect_identical(s1[[2]]$AlphaMissense, list(class = "pathogenic", score = 0.9, desc = "Pathogenic"))
  expect_identical(s1[[1]]$Variant, "p.Ser708Leu")
  expect_equal(s1[[1]]$VAF, 0)
  expect_identical(events("S2")[[1]]$AlphaMissense, structure(list(), names = character()))
  expect_identical(events("S3"), list())
})
