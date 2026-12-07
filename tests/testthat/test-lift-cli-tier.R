test_that("CLI myeloseqer tiering follows annotations in serial and parallel workers", {
  directory <- tempfile()
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  data.table::fwrite(data.frame(gene = c("KIT", "TET2"), variant = "any mutation",
    tier = c(1L, 2L), interpretations = c("KIT default", "TET2 default"), citations = "default references"),
    file.path(directory, "heme_pmkbdb_July28_2026.csv"))
  data.table::fwrite(data.frame(variants = c("KIT, c.1588G>A, p.V530I", "TET2, c.5103G>A, p.M1701I"),
    tier = 3L, interpretations = c("KIT local", NA), citations = c("KIT references", NA)),
    file.path(directory, "heme_variantspecificcomment_history_July28_2026.csv"), na = "NA")
  # Bind the real tierer to isolated exports without changing the package namespace.
  tierer <- post_hoc_myeloseqer
  cli <- lift_cli
  environment(cli) <- list2env(list(post_hoc_myeloseqer = function(events) tierer(events, directory)),
    parent = environment(lift_cli))
  main <- lift_cli_main
  environment(main) <- list2env(list(lift_cli = cli), parent = environment(lift_cli_main))
  cohort <- data.frame(sample = c("S1", "S2", "EMPTY"), patient = c("P1", "P2", "P3"))
  direct <- data.frame(Sample = c("S1", "S2"), chr = "1", pos = c(100L, 200L), REF = "G", ALT = "A",
    Genes = c("KIT", "TET2"), Coding = c("c.1588G>A", "c.5103G>A"), AA = c("p.Val530Ile", "p.Met1701Ile"))
  annotation <- data.frame(seqnames = "1", start = c(100L, 200L), end = c(100L, 200L), REF = "G", ALT = "A",
    Tier = 1L, variant_summary = "OncoKB summary", effect_description = "OncoKB effect", score = 0.75)
  cohort_path <- file.path(directory, "cohort.tsv")
  direct_path <- file.path(directory, "direct.csv")
  annotation_path <- file.path(directory, "annotation.tsv")
  data.table::fwrite(cohort, cohort_path, sep = "\t")
  data.table::fwrite(direct, direct_path)
  data.table::fwrite(annotation, annotation_path, sep = "\t")
  schema <- jsonlite::toJSON(list(Genes = "gene", Coding = "variant_c", AA = "Variant"), auto_unbox = TRUE)
  annotation_schema <- jsonlite::toJSON(list(by_transcript = FALSE,
    columns = list(Tier = "Tier", variant_summary = "variant_summary", effect_description = "effect_description", score = "score")), auto_unbox = TRUE)
  for (cores in c(1L, if (.Platform$OS.type != "windows") 2L)) {
    name <- paste0("tiered", cores)
    suppressWarnings(main(c("--cohort", cohort_path, "--direct-input", direct_path,
      "--sample-column", "Sample", "--event-schema", schema, "--input", annotation_path,
      "--schema", annotation_schema, "--tier", "myeloseqer", "--mc-cores", as.character(cores),
      "--output-data-prefix", directory, "--cohort-name", name)))
    records <- lapply(cohort$sample, function(sample) jsonlite::fromJSON(
      file.path(directory, name, sample, "filtered.events.json"), simplifyVector = FALSE))
    expect_equal(records[[1]][[1]]$Tier, 3)
    expect_identical(records[[1]][[1]]$Variant, "p.Val530Ile / c.1588G>A")
    expect_identical(records[[1]][[1]]$variant_summary, "Comments: KIT local\n\nReferences: KIT references")
    expect_equal(records[[2]][[1]]$Tier, 3)
    expect_null(records[[2]][[1]]$variant_summary)
    expect_identical(records[[1]][[1]]$effect_description, "OncoKB effect")
    expect_identical(records[[1]][[1]]$score, "0.75")
    expect_identical(records[[3]], list())
  }
  output <- file.path(directory, "untiered")
  suppressWarnings(cli(cohort, direct, output, sample_column = "Sample", schema = schema,
    annotations = list(list(input = annotation_path, schema = annotation_schema))))
  unchanged <- jsonlite::fromJSON(file.path(output, "S1", "filtered.events.json"), simplifyVector = FALSE)[[1]]
  expect_identical(unchanged$Tier, "1")
  expect_identical(unchanged$variant_summary, "OncoKB summary")
  for (tier in list("oncokb", "", NA_character_, c("myeloseqer", "myeloseqer"), TRUE)) {
    expect_error(cli(cohort, direct, file.path(directory, "invalid"), tier = tier), "tier must")
  }
  expect_false(dir.exists(file.path(directory, "invalid")))
  expect_error(main(c("--tier")), "Missing value")
  expect_error(main(c("--tier", "myeloseqer", "--tier", "myeloseqer")), "Duplicate option")
})
