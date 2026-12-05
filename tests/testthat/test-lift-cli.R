cli_variants <- function() {
  data.table::data.table(chr = "1", pos = c(30L, 10L, 20L, 40L, 50L),
    REF = "A", ALT = "T", TM = c("0002", "0001", "0002", "0001", "external"),
    MRN = c("001234", "001234", "001234", "wrong", "001234"),
    Genes = c("B1", "A1", "B2", "WRONG", "OTHER"))
}

cli_cohort <- function() {
  data.table::data.table(sample = c("0001", "0002", "0003"),
    patient = c("001234", "001234", "009999"), tumor_type = c("A", "B", NA_character_))
}

cli_records <- function(directory, sample) {
  jsonlite::fromJSON(file.path(directory, sample, "filtered.events.json"), simplifyVector = FALSE)
}

test_that("sample workers isolate TM/MRN pairs and preserve cohort and event order", {
  directory <- tempfile()
  on.exit(unlink(directory, recursive = TRUE))
  cohort <- cli_cohort()
  variants <- cli_variants()
  before_cohort <- data.table::copy(cohort)
  before_variants <- data.table::copy(variants)
  metadata <- suppressWarnings(lift_cli(cohort, variants, directory, mc.cores = 2,
    schema = c(TM = "sample", MRN = "patient", Genes = "gene"),
    metadata_args = list(tumor_type = "common", cohort_type = "heme")))
  expect_identical(cohort, before_cohort)
  expect_identical(variants, before_variants)
  expect_identical(metadata$sample, cohort$sample)
  expect_identical(metadata$patient, cohort$patient)
  expect_identical(metadata$pair, cohort$sample)
  expect_identical(metadata$tumor_type, c("A", "B", "common"))
  expect_identical(vapply(cli_records(directory, "0001"), `[[`, character(1), "gene"), "A1")
  expect_identical(vapply(cli_records(directory, "0002"), `[[`, character(1), "gene"), c("B1", "B2"))
  expect_identical(vapply(cli_records(directory, "0002"), `[[`, character(1), "sample"), rep("0002", 2))
  expect_identical(cli_records(directory, "0003"), list())
  manifest <- jsonlite::fromJSON(file.path(directory, "datafiles.json"))
  expect_identical(manifest$pair, cohort$sample)
  expect_identical(manifest$patient, cohort$patient)
  expect_identical(jsonlite::fromJSON(file.path(directory, "0002", "metadata.json"))$patient, "001234")

  serial <- tempfile()
  on.exit(unlink(serial, recursive = TRUE), add = TRUE)
  serial_metadata <- suppressWarnings(lift_cli(cohort, variants, serial,
    sample_column = "TM", patient_column = "MRN",
    schema = c(TM = "sample", MRN = "patient", Genes = "gene"),
    metadata_args = list(tumor_type = "common", cohort_type = "heme")))
  expect_identical(metadata, serial_metadata)
  for (sample in cohort$sample) expect_identical(cli_records(directory, sample), cli_records(serial, sample))
})

test_that("patient-only and sample-only mapping have distinct selection semantics", {
  directory <- tempfile()
  on.exit(unlink(directory, recursive = TRUE))
  cohort <- cli_cohort()
  variants <- cli_variants()
  suppressWarnings(lift_cli(cohort, variants, directory, patient_column = "MRN",
    schema = c(Genes = "gene"), metadata_args = list(cohort_type = "heme")))
  for (sample in c("0001", "0002")) {
    records <- cli_records(directory, sample)
    expect_identical(vapply(records, `[[`, character(1), "gene"), c("B1", "A1", "B2", "OTHER"))
    expect_identical(vapply(records, `[[`, character(1), "sample"), rep(sample, 4))
  }
  expect_identical(cli_records(directory, "0003"), list())
  suppressWarnings(lift_cli(cohort, variants, directory, sample_column = "TM",
    schema = c(Genes = "gene"), metadata_args = list(cohort_type = "heme")))
  expect_identical(vapply(cli_records(directory, "0001"), `[[`, character(1), "gene"), c("A1", "WRONG"))
})

test_that("literal identity columns and descriptor schemas select samples", {
  directory <- tempfile()
  on.exit(unlink(directory, recursive = TRUE))
  variants <- cli_variants()
  data.table::setnames(variants, c("TM", "MRN"), c("sample", "patient"))
  suppressWarnings(lift_cli(cli_cohort(), variants, directory,
    schema = c(Genes = "gene"), metadata_args = list(cohort_type = "heme")))
  expect_identical(vapply(cli_records(directory, "0001"), `[[`, character(1), "gene"), "A1")
  schema <- list(sample = list(id = "tm", title = "TM", dataIndex = "TM"),
    patient = list(id = "mrn", title = "MRN", dataIndex = "MRN"),
    gene = list(id = "gene", title = "Gene", dataIndex = "Genes"))
  suppressWarnings(lift_cli(cli_cohort(), cli_variants(), directory, schema = schema,
    metadata_args = list(cohort_type = "heme")))
  expect_identical(vapply(cli_records(directory, "0001"), `[[`, character(1), "gene"), "A1")
})

test_that("unmapped variants are restricted to one sample and always get its TM", {
  directory <- tempfile()
  on.exit(unlink(directory, recursive = TRUE))
  variants <- cli_variants()
  expect_error(lift_cli(cli_cohort(), variants, directory), "require.*mapping")
  suppressWarnings(lift_cli(cli_cohort()[1], variants, directory,
    schema = c(Genes = "gene"), metadata_args = list(cohort_type = "heme")))
  expect_identical(vapply(cli_records(directory, "0001"), `[[`, character(1), "sample"), rep("0001", 5))
})

test_that("invalid cohorts and CLI arguments fail without ambiguous sample assignment", {
  variants <- cli_variants()
  directory <- tempfile()
  expect_error(lift_cli(data.frame(sample = "TM"), variants, directory), "requires sample.*patient")
  expect_error(lift_cli(cli_cohort()[0], variants, directory), "at least one")
  expect_error(lift_cli(cli_cohort()[c(1, 1)], variants, directory), "must be unique")
  for (value in c(NA_character_, "", "  ", "../escape", ".", "..", "a/b", "a\\b")) {
    cohort <- cli_cohort()
    cohort$sample[1] <- value
    expect_error(lift_cli(cohort, variants, directory), "identifiers")
  }
  cohort <- cli_cohort()
  cohort$patient[1] <- NA_character_
  expect_error(lift_cli(cohort, variants, directory), "patient identifiers")
  for (cores in c(0, -1, 1.5, NA_real_, Inf)) {
    expect_error(lift_cli(cli_cohort(), variants, directory, mc.cores = cores), "positive integer")
  }
  expect_error(lift_cli(cli_cohort(), variants, directory, sample_column = "absent"), "column not found")
  expect_error(lift_cli(cli_cohort(), variants, directory, metadata_args = list(pair = "wrong")), "Unknown metadata")
  expect_error(lift_cli_main(character()), "Missing options")
  expect_error(lift_cli_main(c("--cohort")), "Missing value")
  expect_error(lift_cli_main(c("--cohort", "a", "--cohort", "b")), "Duplicate option")
  expect_error(lift_cli_main(c("--unknown", "a")), "Unknown option")
  expect_output(lift_cli_main("--help"), "Usage: Rscript")
  expect_false(dir.exists(directory))
})

test_that("tabular CLI inputs preserve leading zeros and emit usable sample JSON", {
  directory <- tempfile()
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  cohort_path <- file.path(directory, "cohort.csv")
  variants_path <- file.path(directory, "variants.tsv")
  schema_path <- file.path(directory, "schema.json")
  metadata_path <- file.path(directory, "metadata.json")
  data.table::fwrite(cli_cohort(), cohort_path)
  data.table::fwrite(cli_variants(), variants_path, sep = "\t")
  jsonlite::write_json(list(TM = "sample", MRN = "patient", Genes = "gene"), schema_path, auto_unbox = TRUE)
  jsonlite::write_json(list(cohort_type = "heme", tumor_type = "common"), metadata_path, auto_unbox = TRUE)
  output <- file.path(directory, "out")
  suppressWarnings(lift_cli_main(c("--cohort", cohort_path, "--direct-input", variants_path,
    "--output-data-prefix", directory, "--cohort-name", "out", "--mc-cores", "2", "--event-schema", schema_path,
    "--metadata-args", metadata_path)))
  expect_identical(vapply(cli_records(output, "0001"), `[[`, character(1), "gene"), "A1")
  expect_identical(jsonlite::fromJSON(file.path(output, "datafiles.json"))$patient,
    c("001234", "001234", "009999"))
})

test_that("two-column cohorts run with default metadata and failures propagate", {
  directory <- tempfile()
  on.exit(unlink(directory, recursive = TRUE))
  cohort <- cli_cohort()[, c("sample", "patient"), with = FALSE]
  variants <- cli_variants()
  metadata <- suppressWarnings(lift_cli(cohort, variants, directory,
    sample_column = "TM", patient_column = "MRN"))
  expect_identical(metadata$pair, cohort$sample)
  expect_identical(metadata$patient, cohort$patient)
  expect_true(all(is.na(metadata$tmb)))
  expect_identical(cli_records(directory, "0003"), list())

  failed_directory <- tempfile()
  on.exit(unlink(failed_directory, recursive = TRUE), add = TRUE)
  cohort <- cohort[1:2]
  cohort$purity <- c("invalid", "0.8")
  cohort$ploidy <- "2"
  expect_error(suppressWarnings(lift_cli(cohort, variants, failed_directory,
    mc.cores = 2, sample_column = "TM", patient_column = "MRN")),
    "Sample lifting failed:.*|0001")
  expect_false(file.exists(file.path(failed_directory, "datafiles.json")))
  expect_identical(jsonlite::fromJSON(file.path(failed_directory, "0002",
    "metadata.json"))$pair, "0002")
})

test_that("specimen suffixes map to bare TM numbers without assigning controls", {
  directory <- tempfile()
  on.exit(unlink(directory, recursive = TRUE))
  cohort <- data.frame(sample = c("TM26-100-1", "TM26-100-10"),
    patient = c("001", "002"))
  variants <- data.frame(chr = "1", pos = 1:4,
    Sample = c("TM26-100-1-B26-1", "TM26-100-10-B26-2", "NTC", NA))
  before <- variants
  suppressWarnings(lift_cli(cohort, variants, directory, sample_column = "Sample",
    sample_pattern = "^TM[0-9]+-[0-9]+-[0-9]+"))
  expect_identical(variants, before)
  expect_identical(vapply(cli_records(directory, "TM26-100-1"), `[[`,
    integer(1), "start"), 1L)
  expect_identical(vapply(cli_records(directory, "TM26-100-10"), `[[`,
    integer(1), "start"), 2L)
  expect_error(lift_cli(cohort[1, ], variants, directory, sample_pattern = "^TM"),
    "requires a sample column")
})

test_that("inferred loci with per-sample negative calls yield empty event arrays", {
  directory <- tempfile()
  on.exit(unlink(directory, recursive = TRUE))
  cohort <- data.frame(sample = c("A", "B", "C"), patient = c("001", "002", "003"))
  variants <- data.frame(sample = c("A", "B", "A"),
    Locus = c("chr1:10", "Negative", "chr2:20-21"))
  suppressWarnings(lift_cli(cohort, variants, directory))
  expect_identical(vapply(cli_records(directory, "A"), `[[`, character(1),
    "Genome_Location"), c("1:10-10", "2:20-21"))
  expect_identical(cli_records(directory, "B"), list())
  expect_identical(cli_records(directory, "C"), list())
})

test_that("direct events feed heme highlights and generated metadata summaries", {
  directory <- tempfile()
  on.exit(unlink(directory, recursive = TRUE))
  cohort <- data.frame(sample = c("A", "B"), patient = c("001", "002"),
    cohort_type = c("heme", "tumor_only"), tumor_type = c("AML", NA))
  variants <- data.frame(sample = c("A", "B"), chr = "1", pos = 1:2,
    gene = c("TET2", "BRAF"), vartype = "SNV", type = "missense",
    Tier = c(1L, NA_integer_), Variant = c("p.C1Y", "p.V2E"))
  metadata <- suppressWarnings(lift_cli(cohort, variants, directory))
  expect_match(metadata$summary[1], "missense: TET2", fixed = TRUE)
  expect_identical(metadata$summary[2], "")
  highlights <- jsonlite::fromJSON(file.path(directory, "A", "highlights.json"))
  expect_identical(highlights$gene_mutations$gene_name, "TET2")
  expect_false(file.exists(file.path(directory, "B", "highlights.json")))
  expect_identical(jsonlite::fromJSON(file.path(directory, "datafiles.json"))$summary,
    metadata$summary)
  expect_identical(jsonlite::fromJSON(file.path(directory, "A", "metadata.json"))$summary,
    metadata$summary[1])
  expect_identical(cli_records(directory, "A")[[1]]$Tier, 1L)
  variants$Tier <- NA_integer_
  metadata <- suppressWarnings(lift_cli(cohort, variants, directory,
    show_all_small_muts_tags = TRUE))
  expect_match(metadata$summary[2], "missense: BRAF", fixed = TRUE)
  highlights <- jsonlite::fromJSON(file.path(directory, "A", "highlights.json"))
  expect_identical(highlights$gene_mutations, list())
})

test_that("named CLI outputs register only their cohort and preserve catalog settings", {
  directory <- tempfile()
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  cohort_path <- file.path(directory, "cohort.tsv")
  variants_path <- file.path(directory, "variants.tsv")
  catalog_path <- file.path(directory, "datasets.json")
  data.table::fwrite(data.frame(sample = "A", patient = "001"), cohort_path, sep = "\t")
  data.table::fwrite(data.frame(sample = "A", chr = "1", pos = 1L,
    gene = "TET2", vartype = "SNV", type = "missense"), variants_path, sep = "\t")
  unrelated <- list(id = "other", title = "Other", schema = list(), extra = list(enabled = TRUE))
  jsonlite::write_json(list(unrelated), catalog_path, auto_unbox = TRUE)
  args <- c("--cohort", cohort_path, "--direct-input", variants_path,
    "--output-data-prefix", file.path(directory, "output"), "--cohort-name", "Example",
    "--cohort-type", "heme", "--datasets-json", catalog_path)
  suppressWarnings(lift_cli_main(args))
  catalog <- jsonlite::fromJSON(catalog_path, simplifyVector = FALSE)
  expect_identical(catalog[[1]], unrelated)
  expect_identical(catalog[[2]]$id, "example")
  expect_identical(catalog[[2]]$title, "Example")
  expect_identical(catalog[[2]]$dataPath, "output/Example/")
  expect_identical(catalog[[2]]$datafilesPath, "output/Example/datafiles.json")
  expect_identical(catalog[[2]]$presentationCapabilities$report$reportStyle, "myeloseq")
  expect_identical(vapply(catalog[[2]]$schema, `[[`, character(1), "id"),
    c("pair", "patient", "primary_site", "tags"))
  expect_identical(unlist(catalog[[2]]$defaultVisibleFilteredEventsColumns),
    c("location", "gene", "transcriptid", "variant", "role", "type", "effect", "tier",
      "altCounts", "refCounts", "vaf", "alphamissense", "sift", "polyphen2", "clinvar", "gnomad_af"))
  expect_identical(vapply(catalog[[2]]$optionalFilteredEventsColumns, `[[`, character(1), "dataIndex"),
    c("transcript_id", "AlphaMissense", "SIFT", "Polyphen2_HVAR", "Clinvar", "echtvar_gnomad_211_af"))
  expect_identical(catalog[[2]]$optionalFilteredEventsColumns[[6]]$rendererProps$format, ".2%")
  expect_identical(jsonlite::fromJSON(file.path(directory, catalog[[2]]$datafilesPath))$pair, "A")
  catalog[[2]]$title <- "Custom title"
  catalog[[2]]$custom <- list(color = "blue")
  catalog[[2]]$defaultVisibleFilteredEventsColumns <- list("gene", "variant")
  catalog[[2]]$optionalFilteredEventsColumns <- list(list(id = "custom", dataIndex = "custom"))
  catalog[[2]]$presentationCapabilities$report$reportStyle <- "custom"
  jsonlite::write_json(catalog, catalog_path, auto_unbox = TRUE)
  suppressWarnings(lift_cli_main(args))
  updated <- jsonlite::fromJSON(catalog_path, simplifyVector = FALSE)
  expect_identical(updated, catalog)
  lock_path <- file.path(path.expand("~/.cache/Skilift/catalog-locks"),
    paste0(digest::digest(normalizePath(catalog_path), algo = "sha256", serialize = FALSE), ".lock"))
  code <- paste0("x <- filelock::lock(", deparse(lock_path), "); cat('locked\\n'); flush.console(); Sys.sleep(5)")
  log <- tempfile()
  system2(file.path(R.home("bin"), "Rscript"), c("-e", shQuote(code)),
    stdout = log, stderr = log, wait = FALSE)
  ready <- FALSE
  for (attempt in seq_len(500L)) {
    ready <- file.exists(log) && any(readLines(log, warn = FALSE) == "locked")
    if (ready) break
    Sys.sleep(0.02)
  }
  expect_true(ready, info = "Child process must acquire the catalog lock before contention check")
  expect_error(Skilift:::register_direct_dataset(catalog_path, "Example",
    file.path(directory, "output", "Example")), "Catalog is locked")
  Sys.sleep(5)
  unlink(log)
  expect_error(lift_cli_main(c("--output-data-dir", directory)), "Unknown option")
  bad <- args
  bad[match("--cohort-name", bad) + 1L] <- "../escape"
  expect_error(lift_cli_main(bad), "safe directory name")
  writeLines("[]", catalog_path)
  suppressWarnings(lift_cli_main(args))
  expect_identical(jsonlite::fromJSON(catalog_path, simplifyVector = FALSE)[[1]]$id, "example")
})

test_that("comma-delimited catalog destinations update independently", {
  directory <- tempfile()
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  nested <- file.path(directory, "nested")
  dir.create(nested)
  catalogs <- c(file.path(directory, "datasets.json"), file.path(nested, "datasets.json"))
  for (path in catalogs) writeLines("[]", path)
  cohort <- file.path(directory, "cohort.tsv")
  variants <- file.path(directory, "variants.tsv")
  data.table::fwrite(data.frame(sample = "A", patient = "001"), cohort, sep = "\t")
  data.table::fwrite(data.frame(sample = "A", chr = "1", pos = 10L), variants, sep = "\t")
  prefix <- file.path(directory, "output")
  args <- c("--cohort", cohort, "--direct-input", variants,
    "--output-data-prefix", prefix, "--cohort-name", "Example", "--datasets-json")
  for (bad in c("", paste0(catalogs[1], ","), paste0(",", catalogs[1]),
      paste(catalogs[1], "", catalogs[2], sep = ","))) {
    expect_error(lift_cli_main(c(args, bad)), "non-empty")
  }
  expect_error(lift_cli_main(c(args, paste(catalogs[1], file.path(directory, "missing"), sep = ","))),
    "do not exist")
  expect_false(dir.exists(prefix))
  expect_identical(readLines(catalogs[1]), "[]")
  suppressWarnings(lift_cli_main(c(args, paste(catalogs[1], catalogs[2], catalogs[1], sep = ", "))))
  first <- jsonlite::fromJSON(catalogs[1], simplifyVector = FALSE)
  second <- jsonlite::fromJSON(catalogs[2], simplifyVector = FALSE)
  expect_identical(first[[1]]$id, "example")
  expect_identical(second[[1]]$id, "example")
  expect_identical(second[[1]]$presentationCapabilities$report$reportStyle, "myeloseq")
  expect_identical(first[[1]]$datafilesPath, "output/Example/datafiles.json")
  expect_identical(second[[1]]$datafilesPath, "../output/Example/datafiles.json")
  expect_identical(jsonlite::fromJSON(file.path(nested, second[[1]]$datafilesPath))$pair, "A")
})
