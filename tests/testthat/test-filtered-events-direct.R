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
    `Read depth` = list(id = "depth", title = "Depth", dataIndex = "Depth"),
    list(id = "note", title = "Note", dataIndex = "Note"))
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
  expect_false(any(c("VAF.x", "VAF.y", "gene.x", "gene.y") %in% names(events)))
})
