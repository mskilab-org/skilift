test_that("cohort aliases match same-row identities and preserve canonical output", {
  root <- tempfile(); dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  cohort <- data.table::data.table(sample = c("S1", "S2", "EMPTY"), patient = c("0001", "0002", "0003"),
    sample_alias = c("00011", "00022", NA), patient_alias = c("00101", "00202", " "))
  path <- file.path(root, "cohort.tsv")
  data.table::fwrite(cohort, path, sep = "\t")
  variants <- data.table::data.table(chr = "1", pos = 1:7, REF = "G", ALT = "T",
    sample = c("S1", "00011", "00011", "S2", "00022", "00011", "external"),
    patient = c("00101", "0001", "00101", "0002", "00202", "00202", "0001"),
    gene = paste0("G", 1:7))
  before <- data.table::copy(variants)
  for (cores in c(1L, if (.Platform$OS.type != "windows") 2L)) {
    out <- file.path(root, paste0("out", cores))
    metadata <- suppressWarnings(lift_cli(path, variants, out, mc.cores = cores))
    expect_identical(metadata$sample, cohort$sample)
    expect_identical(metadata$patient, cohort$patient)
    for (i in 1:2) {
      records <- jsonlite::fromJSON(file.path(out, cohort$sample[i], "filtered.events.json"))
      expect_identical(records$gene, if (i == 1L) c("G1", "G2", "G3") else c("G4", "G5"))
      expect_true(all(records$sample == cohort$sample[i]))
      expect_true(all(records$patient == cohort$patient[i]))
    }
    expect_identical(jsonlite::fromJSON(file.path(out, "EMPTY", "filtered.events.json")), list())
  }
  expect_identical(variants, before)
  conflicting <- data.table::copy(cohort)
  conflicting$sample_alias[1] <- "S2"
  expect_error(lift_cli(conflicting, variants, root), "sample aliases conflict")
  conflicting <- data.table::copy(cohort)
  conflicting$patient_alias[1] <- "00202"
  expect_error(lift_cli(conflicting, variants, root), "patient aliases conflict")
  # Shared patient aliases remain valid when they identify the same canonical patient.
  shared <- data.frame(sample = c("A", "B"), patient = "P", patient_alias = "oldP")
  direct <- data.frame(chr = "1", pos = 1L, REF = "G", ALT = "T", MRN = "oldP", gene = "G")
  suppressWarnings(lift_cli(shared, direct, file.path(root, "shared"), patient_column = "MRN"))
  for (sample in shared$sample) expect_identical(jsonlite::fromJSON(
    file.path(root, "shared", sample, "filtered.events.json"))$sample, sample)
})

test_that("annotation sample aliases work in shared tables and template paths", {
  root <- tempfile(); dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  cohort <- data.frame(sample = c("S1", "S2"), patient = c("P1", "P2"), sample_alias = c("old1", "old2"))
  direct <- data.frame(chr = "1", pos = 10L, REF = "G", ALT = "T", sample = c("old1", "old2"), gene = "G")
  shared <- data.frame(chr = "1", pos = 10L, REF = "G", ALT = "T",
    Tumor_Sample_Barcode = c("old1", "S2"), Note = c("one", "two"))
  for (id in c("old1", "old2", "S1")) {
    table <- shared[1L, ]
    table$Tumor_Sample_Barcode <- if (id == "old2") "old2" else "old1"
    table$Note <- id
    data.table::fwrite(table, file.path(root, paste0(id, ".tsv")), sep = "\t")
  }
  schema <- list(by_transcript = FALSE, columns = c(Note = "variant_summary"))
  template_schema <- list(by_transcript = FALSE, columns = c(Note = "effect_description"))
  out <- file.path(root, "out")
  suppressWarnings(lift_cli(cohort, direct, out, annotations = list(
    list(input = shared, schema = schema),
    list(input = file.path(root, "{sample}.tsv"), schema = template_schema))))
  for (i in 1:2) {
    record <- jsonlite::fromJSON(file.path(out, cohort$sample[i], "filtered.events.json"))
    expect_identical(record$sample, cohort$sample[i])
    expect_identical(record$variant_summary, c("one", "two")[i])
    expect_identical(record$effect_description, c("S1", "old2")[i])
  }
  # Exact aliases win over regex extraction, even when the pattern cannot match them.
  suppressWarnings(lift_cli(cohort, direct, file.path(root, "pattern"), sample_pattern = "^S[0-9]+",
    annotations = list(list(input = shared, schema = schema))))
  expect_identical(jsonlite::fromJSON(file.path(root, "pattern", "S1", "filtered.events.json"))$variant_summary, "one")
})
