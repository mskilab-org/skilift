test_that("Variant_g schema selects coordinates explicitly and preserves source fields", {
  x <- data.table::data.table(Locus = c("chr2:20", "chr2:30-34"), other = c("chr9:1", "chr9:2"),
    chr = "8", pos = 900L, end = 999L, REF = "CAA", ALT = "C")
  before <- data.table::copy(x)
  forms <- list(c(Locus = "Variant_g"), '{"Locus":"Variant_g"}',
    list(Variant_g = list(id = "locus", title = "Locus", dataIndex = "Locus")))
  path <- tempfile(fileext = ".json"); on.exit(unlink(path))
  writeLines('{"Locus":"Variant_g"}', path); forms <- c(forms, list(path))
  for (schema in forms) {
    out <- read_any_variants(x, schema = schema)
    expect_identical(out$seqnames, c("2", "2"))
    expect_identical(out$start, c(20L, 30L))
    expect_identical(out$end, c(22L, 34L))
    expect_identical(out$Locus, x$Locus)
    expect_identical(out$pos, x$pos)
    expect_equal(read_any_variants(out, schema = schema), out)
  }
  expect_identical(x, before)
  expect_identical(read_any_variants(x)$start, c(900L, 900L))
})

test_that("Variant_g absent or noncoordinate falls back to usual inference", {
  x <- data.frame(annotation = c("p.V1F", "c.1A>T"), location = c("chr1:10", "chr1:20-22"), REF = "A", ALT = "T")
  expected <- read_any_variants(x)
  expect_equal(read_any_variants(x, schema = c(annotation = "Variant_g")), expected)
  expect_equal(read_any_variants(x, schema = c(annotation = "Variant")), expected)
  x$chr <- "3"; x$pos <- 50L
  expect_identical(read_any_variants(x, schema = c(annotation = "Variant_g"))$start, c(50L, 50L))
  expect_error(read_any_variants(x, schema = c(absent = "Variant_g")), "Schema input columns not found")
  expect_error(read_any_variants(x, schema = c(annotation = "Variant_g", location = "Variant_g")), "unique")
})

test_that("explicit Variant_g bypasses probes and retains noncoordinate rows as missing", {
  x <- data.table::data.table(Locus = c("negative", ".", NA, "chr1:40"), alternative = "chr9:99", REF = "CAA", ALT = "C")
  out <- read_any_variants(x, schema = c(Locus = "Variant_g"))
  expect_identical(out$start, c(NA_integer_, NA_integer_, NA_integer_, 40L))
  expect_identical(out$end, c(NA_integer_, NA_integer_, NA_integer_, 42L))
  expect_identical(out$Locus, x$Locus)
  empty <- read_any_variants(x[0], schema = c(Locus = "Variant_g"))
  expect_identical(empty$start, integer())
  expect_identical(empty$seqnames, character())
  for (locus in c("chr1:0", "chr1:20-10", "chr1:2147483648")) {
    expect_error(read_any_variants(data.frame(Locus = locus), schema = c(Locus = "Variant_g")),
      "integer coordinates|at least start")
  }
})

test_that("direct event creator uses Variant_g before annotation joins", {
  left <- data.frame(Locus = "chr2:20", other = "chr9:90", Genotype = "CAA/C", Transcript = "TX")
  right <- data.frame(chr = "2", start = 20L, end = 22L, REF = "CAA", ALT = "C", transcript = "TX", score = .7)
  text <- create_filtered_events_direct(left, schema = c(Locus = "Variant_g", Transcript = "transcript_id"),
    annotations = list(source = list(input = right, columns = c(score = "score"))))
  event <- jsonlite::fromJSON(text, simplifyVector = FALSE)[[1]]
  expect_identical(event$seqnames, "2")
  expect_equal(event$start, 20)
  expect_equal(event$end, 22)
  expect_equal(event$score, .7)
  expect_identical(event$Variant_g, "2:20-20 CAA>C")
  expect_identical(event$transcript_id, "TX")
})

test_that("CLI uses the original event schema before initial ingestion and filtering", {
  root <- tempfile(); dir.create(root); on.exit(unlink(root, recursive = TRUE))
  x <- data.frame(Sample = "S1", Genes = "GENE", Variant.Effect = "missense", Type = "SNV",
    Amino.Acid.Change = "p.V1F", Coding = "c.1G>T", Transcript = "TX", Locus = "chr2:20",
    Frequency = 2, Coverage = 100, Genotype = "G/T", other = "chr9:90")
  x$Exon <- "1/2"
  variants <- file.path(root, "variants.tsv"); cohort <- file.path(root, "cohort.tsv")
  data.table::fwrite(x, variants, sep = "\t")
  data.table::fwrite(data.frame(sample = "S1", patient = "P1"), cohort, sep = "\t")
  schema <- system.file(package = "Skilift")
  schema <- file.path(schema, "myeloseqer.filtered-events.schema.json")
  if (!file.exists(schema)) schema <- testthat::test_path("..", "..", "myeloseqer.filtered-events.schema.json")
  suppressWarnings(lift_cli_main(c("--cohort", cohort, "--direct-input", variants,
    "--event-schema", schema, "--output-data-prefix", root, "--cohort-name", "result")))
  event <- jsonlite::fromJSON(file.path(root, "result", "S1", "filtered.events.json"), simplifyVector = FALSE)[[1]]
  expect_identical(event$seqnames, "2")
  expect_equal(event$start, 20)
  expect_identical(event$Variant_g, "2:20-20 G>T")
  expect_identical(event$variant_c, "c.1G>T")
  expect_identical(event$transcript_id, "TX")
  expect_identical(event$vartype, "SNV")
  expect_identical(event$type, "SNV")
  expect_equal(event$depth, 100)
})

test_that("small Variant_g includes coordinate spans and alleles without changing fusion or missing-allele values", {
  input <- data.frame(chr = "3", pos = c(38182025L, 10L, 20L, 30L),
    REF = c("G", "CAA", NA, "A"), ALT = c("T", "C", "T", "G"),
    Variant_g = c("chr3:38182025", "chr3:10", "chr3:20", "chr3:30"),
    type = c("SNV", "DEL", "SNV", "fusion"))
  events <- jsonlite::fromJSON(create_filtered_events_direct(input))
  expect_identical(events$Variant_g, c("3:38182025-38182025 G>T", "3:10-10 CAA>C", "3:20", "3:30"))
  expect_identical(input$Variant_g, c("chr3:38182025", "chr3:10", "chr3:20", "chr3:30"))
})

test_that("indel Variant_g uses the anchor while genomic spans and equal-length alleles are retained", {
  input <- data.frame(chr = "1", start = c(10L, 20L, 30L), end = c(12L, 22L, 31L),
    REF = c("CAA", "C", "AC"), ALT = c("C", "CAA", "GT"))
  result <- create_filtered_events_direct(input, return_table = TRUE)
  expect_identical(result$Variant_g, c("1:10-10 CAA>C", "1:20-20 C>CAA", "1:30-31 AC>GT"))
  expect_identical(result$Genome_Location, c("1:10-12", "1:20-22", "1:30-31"))
  expect_identical(result$end, input$end)
})

test_that("small variant vartype is clamped after the hook sees the original consequence", {
  input <- data.frame(chr = "1", pos = 1:3, REF = c("G", "CAA", NA), ALT = c("T", "C", NA),
    Type = c("SNV", "INDEL", "FUSION"), Effect = c("missense", "frameshift_variant", "fusion"))
  hook <- function(events) {
    expect_identical(events$vartype, input$Effect)
    expect_identical(events$type, input$Type)
    events
  }
  result <- create_filtered_events_direct(input, schema = c(Type = "type", Effect = "vartype"),
    return_table = TRUE, post_hoc_modification = hook)
  expect_identical(result$vartype, c("SNV", "SNV", "fusion"))
  expect_identical(result$type, input$Type)
})
