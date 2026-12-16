test_that("direct schemas produce flat gOS records without mutating or deduplicating input", {
  input <- data.table::data.table(seqnames = c("chr3", "chr4", "chr3"),
    start = c(10L, 20L, 10L), REF = c("A", "AT", "A"), ALT = c("G", "A", "G"),
    Sample = c("B", "A", "B"), Genes = c("MYD88", "TET2", "MYD88"),
    Type = c("SNV", "DEL", "SNV"), Protein = c("p.V204F", "p.G1fs", "p.V204F"),
    Frequency = c(0, 18.95, 2), Flag = c(FALSE, TRUE, FALSE),
    Unused = "not exported")
  before <- data.table::copy(input)
  schema <- c(Genes = "gene", Type = "vartype", Protein = "Variant",
    Frequency = "VAF", Flag = "resistances")
  json <- create_filtered_events_direct(input, "Sample", schema)
  records <- jsonlite::fromJSON(json, simplifyVector = FALSE)
  expect_identical(input, before)
  expect_identical(vapply(records, `[[`, character(1), "sample"), c("B", "A", "B"))
  expect_identical(vapply(records, `[[`, character(1), "gene"), c("MYD88", "TET2", "MYD88"))
  expect_identical(records[[1]]$Variant, "p.V204F")
  expect_identical(records[[2]]$Genome_Location, "4:20-21")
  expect_identical(records[[2]]$Variant_g, "4:20-20 AT>A")
  expect_identical(records[[2]]$type, "DEL")
  expect_identical(vapply(records, `[[`, character(1), "vartype"), rep("SNV", 3))
  expect_identical(records[[1]]$resistances, FALSE)
  expect_equal(records[[1]]$VAF, 0)
  expect_equal(records[[2]]$VAF, 18.95)
  expect_null(records[[1]]$Tier)
  expect_false(any(c("Genes", "Protein", "Unused", "REF", "ALT") %in% names(records[[1]])))
  table <- create_filtered_events_direct(input, "Sample", schema, return_table = TRUE)
  expect_identical(table$sample, c("B", "A", "B"))
  expect_identical(table$Variant, input$Protein)
  expect_equal(jsonlite::fromJSON(json)$end, table$end)
})

test_that("direct JSON writing handles a single sample and already-named fields", {
  input <- data.frame(chr = "1", pos = 10L, REF = "A", ALT = "T", gene = "GENE",
    Variant = "supplied", Variant_g = "custom allele", Genome_Location = "1:1-100",
    type = "supplied type", vartype = "SNV", sample = "original")
  path <- tempfile(fileext = ".json")
  on.exit(unlink(path))
  json <- create_filtered_events_direct(input, out_file = path, pair = "single")
  records <- jsonlite::fromJSON(json, simplifyVector = FALSE)
  expect_identical(jsonlite::fromJSON(path, simplifyVector = FALSE), records)
  expect_identical(records[[1]]$sample, "single")
  expect_identical(records[[1]]$Genome_Location, "1:1-100")
  expect_identical(records[[1]]$Variant_g, "1:10-10 A>T")
  expect_identical(records[[1]]$Variant, "supplied")
  expect_identical(records[[1]]$type, "supplied type")
  expect_identical(jsonlite::fromJSON(create_filtered_events_direct(input))$sample, "original")
  input$Variant <- NA_character_
  input$Variant_g <- NA_character_
  expect_identical(jsonlite::fromJSON(create_filtered_events_direct(input))$Variant, "1:10-10 A>T")
})

test_that("gOS descriptor schemas and named mapping lists preserve custom annotations", {
  input <- data.frame(chr = "2", pos = 25L, REF = "G", ALT = "A", Genes = "GENE",
    Depth = 2000L, Note = "quoted, annotation")
  descriptors <- list(gene = list(id = "gene", title = "Gene", dataIndex = "Genes"),
    Read_depth = list(id = "depth", title = "Depth", dataIndex = "Depth"),
    list(id = "note", title = "Note", dataIndex = "Note"))
  invalid_descriptors <- descriptors
  names(invalid_descriptors)[2L] <- "Read depth"
  expect_error(create_filtered_events_direct(input, schema = invalid_descriptors), "output path components")
  result <- jsonlite::fromJSON(create_filtered_events_direct(input, schema = descriptors))
  expect_identical(result$gene, "GENE")
  expect_equal(result$Read_depth, 2000)
  expect_identical(result$Note, "quoted, annotation")
  result <- jsonlite::fromJSON(create_filtered_events_direct(input, schema = list(Genes = "gene", Depth = "depth")))
  expect_identical(result$gene, "GENE")
  expect_equal(result$depth, 2000)
})

test_that("empty and negative-control inputs serialize as arrays of genomic events", {
  input <- data.frame(Locus = c("negative", "chr3:38182025"), Sample = c("control", "tumor"), Genes = c(NA, "MYD88"))
  expect_warning(json <- create_filtered_events_direct(input, "Sample", c(Genes = "gene")), "Omitting 1 rows")
  result <- jsonlite::fromJSON(json)
  expect_identical(result$sample, "tumor")
  expect_identical(result$gene, "MYD88")
  expect_equal(result$start, 38182025)
  expect_null(jsonlite::fromJSON(json, simplifyVector = FALSE)[[1]]$Variant_g)
  empty <- data.table::data.table(seqnames = character(), start = integer(), REF = character(), ALT = character())
  expect_identical(as.character(create_filtered_events_direct(empty)), "[]")
  expect_identical(create_filtered_events_direct(empty, return_table = TRUE)$start, integer())
})

test_that("invalid direct schemas and sample identifiers fail before writing JSON", {
  input <- data.frame(chr = "1", pos = 10L, REF = "A", ALT = "G", Genes = "GENE", Sample = "A")
  expect_error(create_filtered_events_direct(input, schema = c(Missing = "gene")), "input columns not found")
  expect_error(create_filtered_events_direct(input, schema = c("gene")), "named input-to-JSON")
  expect_error(create_filtered_events_direct(input, schema = c(Genes = "gene", Sample = "gene")), "unique")
  expect_error(create_filtered_events_direct(input, schema = stats::setNames(c("gene", "x"), c("Genes", "Genes"))), "unique")
  expect_error(create_filtered_events_direct(input, schema = list(Genes = c("gene", "type"))), "named input-to-JSON")
  expect_error(create_filtered_events_direct(input, schema = list(list(id = "x", title = "x", dataIndex = c("Genes", "Sample")))), "dataIndex")
  expect_error(create_filtered_events_direct(input, schema = c(Genes = "bad key")), "output path components")
  expect_error(create_filtered_events_direct(input, sample_column = "missing"), "Sample column not found")
  expect_error(create_filtered_events_direct(input, "Sample", pair = "A"), "not both")
  input$Sample <- NA_character_
  expect_error(create_filtered_events_direct(input, "Sample"), "Sample identifiers")
  expect_error(create_filtered_events_direct(input, pair = NA_character_), "pair must")
  expect_error(create_filtered_events_direct(input, return_table = NA), "return_table")
})

test_that("JSON schema files and inline objects map input to output fields", {
  input <- data.frame(chr = "1", pos = 10L, Genes = "MYD88", Frequency = 2)
  schema <- '{"Genes":"gene","Frequency":"VAF"}'
  path <- tempfile(fileext = ".json")
  on.exit(unlink(path))
  writeLines(schema, path)
  inline <- jsonlite::fromJSON(create_filtered_events_direct(input, schema = schema))
  from_file <- jsonlite::fromJSON(create_filtered_events_direct(input, schema = path))
  expect_identical(from_file, inline)
  expect_identical(inline$gene, "MYD88")
  expect_equal(inline$VAF, 2)
  expect_false("Genes" %in% names(inline))
  for (bad in c('{"Genes":1}', '{"Genes":null}',
                '{"Genes":["gene"]}', '["gene"]',
                '{"Genes":"gene","Frequency":"gene"}',
                '{"Genes":"gene","Genes":"type"}')) {
    expect_error(create_filtered_events_direct(input, schema = bad))
  }
  expect_error(create_filtered_events_direct(input, schema = '{"Genes":'))
  expect_error(create_filtered_events_direct(input, schema = paste0(path, ".json")))
})
test_that("create_filtered_events_direct: annotations from multi-source descriptors attach and duplicate if present", {
  input <- data.frame(chr = "1", pos = 100L, REF = "A", ALT = "T", transcript = "ENST0001", Sample = "S")
  ann <- data.frame(seqnames = "1", start = 100L, end = 100L, REF = "A", ALT = "T", transcript = "ENST0001", score = 0.42)
  descriptors <- list(source = list(input = ann, columns = c(score = 'added_score')))
  json <- create_filtered_events_direct(input, schema = c(added_score = 'VAF'), annotations = descriptors)
  records <- jsonlite::fromJSON(json)
  expect_equal(records$VAF, 0.42)
  # duplicates preserved
  ann2 <- rbind(ann, ann)
  descriptors2 <- list(src = list(input = ann2, columns = c(score = 'added_score')))
  json2 <- create_filtered_events_direct(input, schema = c(added_score = 'VAF'), annotations = descriptors2)
  rec2 <- jsonlite::fromJSON(json2)
  expect_equal(rec2$VAF, c(0.42, 0.42))
  expect_false("added_score" %in% names(rec2))
  automatic <- jsonlite::fromJSON(create_filtered_events_direct(input, annotations = descriptors))
  expect_equal(automatic$added_score, 0.42)
})

test_that("invalid annotation output names require an explicit valid remapping", {
  input <- data.frame(chr = "1", pos = 10L, REF = "A", ALT = "T", transcript = "TX")
  annotation <- data.frame(chr = "1", pos = 10L, REF = "A", ALT = "T", transcript = "TX",
    check.names = FALSE)
  annotation[["bad key"]] <- "value"
  expect_error(create_filtered_events_direct(input, annotations = list(source = list(input = annotation))),
    "output path components")
  output <- create_filtered_events_direct(input, annotations = list(source = list(input = annotation,
    columns = c("bad key" = "safe_key"))))
  expect_identical(jsonlite::fromJSON(output)$safe_key, "value")
})

test_that("direct event JSON respects common-column overrides in annotation descriptors", {
  input <- data.frame(chr = "1", pos = 1:2, REF = "A", ALT = "T", transcript = "TX",
    gene = "left", VAF = c(0.1, NA_real_))
  ann <- data.frame(chr = "1", pos = 1:2, REF = "A", ALT = "T", transcript = "TX",
    gene = "right", score = c(NA_real_, 0.2))
  sources <- list(annotation = list(input = ann, columns = c(score = "VAF", gene = "gene"),
    common_columns = "left", common_columns_schema = c(VAF = "right_fill")))
  events <- jsonlite::fromJSON(create_filtered_events_direct(input, annotations = sources))
  expect_identical(events$gene, rep("left", 2))
  expect_equal(events$VAF, c(0.1, 0.2))
  expect_false(any(c("VAF___x", "VAF___y", "gene___x", "gene___y") %in% names(events)))
  input$VAF <- c(0.1, NA_real_)
  flat <- jsonlite::fromJSON(create_filtered_events_direct(input,
    annotations = list(annotation = list(input = ann, columns = c(score = "VAF")))), simplifyVector = FALSE)
  expect_identical(flat[[1]]$VAF___x, 0.1)
  expect_null(flat[[1]]$VAF)
  expect_null(flat[[1]]$VAF___y)
})

test_that("direct numeric descriptors preserve raw values and fill missing cells across schema forms", {
  input <- data.table::data.table(Sample = "S1", Locus = "chr1:10", Genes = "G1",
    af = c("-1", "", NA_character_, "0", "0.125", "0.125"))
  before <- data.table::copy(input)
  descriptor <- list(column = "af", viewType = "formatted-number", missing = list(-1, ""), default = 0)
  schema <- list(Sample = "sample", Locus = "Variant_g", Genes = "gene", af = "raw_af", gnomad_af = descriptor)
  inline <- jsonlite::toJSON(schema, auto_unbox = TRUE, null = "null")
  path <- tempfile(fileext = ".json"); on.exit(unlink(path))
  writeLines(inline, path)
  for (form in list(schema, inline, path)) {
    out <- create_filtered_events_direct(input, schema = form, return_table = TRUE)
    expect_identical(out$gnomad_af, c(0, 0, 0, 0, 0.125, 0.125))
    expect_identical(out$raw_af, input$af)
    expect_identical(out$sample, input$Sample)
    expect_identical(out$gene, input$Genes)
    expect_identical(out$start, rep(10L, 6))
    expect_identical(create_filtered_events_direct(input[0], schema = form, return_table = TRUE)$gnomad_af,
      numeric())
    records <- jsonlite::fromJSON(create_filtered_events_direct(input, schema = form), simplifyVector = FALSE)
    expect_equal(vapply(records, `[[`, numeric(1), "gnomad_af"), out$gnomad_af)
    expect_null(records[[3]]$raw_af)
  }
  expect_identical(input, before)
  schema$gnomad_af$default <- NULL
  out <- create_filtered_events_direct(input, schema = schema, return_table = TRUE)
  expect_identical(out$gnomad_af, c(NA_real_, NA_real_, NA_real_, 0, 0.125, 0.125))
  numeric_input <- data.table::data.table(chr = "1", pos = 1:3, gnomad_af = c(NA_real_, 0, 0.125))
  same_name <- list(gnomad_af = list(column = "gnomad_af", viewType = "formatted-number", default = 0))
  expect_identical(create_filtered_events_direct(numeric_input, schema = same_name, return_table = TRUE)$gnomad_af,
    c(0, 0, 0.125))
})

test_that("direct numeric descriptors validate defaults, sources, and nonmissing values", {
  input <- data.frame(chr = "1", pos = 10L, af = "0.125")
  descriptor <- list(column = "af", viewType = "formatted-number", missing = -1, default = 0)
  for (invalid in list("0", NA_real_, Inf, c(0, 1))) {
    descriptor$default <- invalid
    expect_error(create_filtered_events_direct(input, schema = list(gnomad_af = descriptor)), "default")
  }
  descriptor$default <- 0
  for (invalid in c("bad", "Inf")) {
    input$af <- invalid
    expect_error(create_filtered_events_direct(input, schema = list(gnomad_af = descriptor)), "Non-numeric")
  }
  descriptor$column <- "absent"
  expect_error(create_filtered_events_direct(input, schema = list(gnomad_af = descriptor)), "input columns not found")
  descriptor$column <- "af"
  expect_error(create_filtered_events_direct(input, schema = list(af = "gnomad_af", gnomad_af = descriptor)), "unique")
})

test_that("direct numeric defaults run after annotation joins and before the event hook", {
  input <- data.frame(chr = "1", pos = 1:2, ALT = "T", Transcript = "TX", af = c(NA_real_, 0.125))
  right <- data.frame(chr = "1", pos = 1L, ALT = "T", Transcript = "TX", score = 0.25)
  schema <- list(gnomad_af = list(column = "af", viewType = "formatted-number", default = 0))
  annotations <- list(source = list(input = right, columns = c(score = "af"), common_columns = "left_fill"))
  out <- create_filtered_events_direct(input, schema = schema, annotations = annotations, return_table = TRUE,
    post_hoc_modification = function(events) {
      expect_identical(events$gnomad_af, c(0.25, 0.125))
      events
    })
  expect_identical(out$gnomad_af, c(0.25, 0.125))
})

test_that("direct CLI retains numeric descriptors during sample splitting without joins", {
  directory <- tempfile(); dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  cohort <- file.path(directory, "cohort.tsv")
  variants <- file.path(directory, "variants.csv")
  schema <- file.path(directory, "events.json")
  data.table::fwrite(data.frame(sample = c("S1", "S2"), patient = c("P1", "P2")), cohort, sep = "\t")
  data.table::fwrite(data.frame(Sample = c("S1", "S2", "S1"), Locus = "chr1:10", af = c(-1, 0.125, NA)), variants)
  jsonlite::write_json(list(Sample = "sample", Locus = "Variant_g", af = "raw_af",
    gnomad_af = list(column = "af", viewType = "formatted-number", missing = list(-1, ""), default = 0)),
    schema, auto_unbox = TRUE)
  suppressWarnings(lift_cli_main(c("--cohort", cohort, "--direct-input", variants, "--event-schema", schema,
    "--output-data-prefix", directory, "--cohort-name", "numeric")))
  s1 <- jsonlite::fromJSON(file.path(directory, "numeric", "S1", "filtered.events.json"))
  s2 <- jsonlite::fromJSON(file.path(directory, "numeric", "S2", "filtered.events.json"))
  expect_equal(s1$gnomad_af, c(0, 0))
  expect_equal(s2$gnomad_af, 0.125)
  expect_identical(s1$sample, c("S1", "S1"))
  expect_equal(s1$raw_af, c(-1, NA_real_))
})
