annotation_cohort <- function() {
  data.frame(sample = c("S1", "S2", "S3"), patient = c("P1", "P2", "P3"),
    stringsAsFactors = FALSE)
}

annotation_direct <- function() {
  data.frame(sample = c("S1", "S2", "S1", "S1"), chr = "1",
    pos = c(100L, 100L, 110L, 120L), REF = "A", ALT = c("T", "T", "G", "C"),
    Transcript = c("TX1", "TX1", "TX1", "TX1"), Genes = c("G1", "G1", "G2", "G3"),
    stringsAsFactors = FALSE)
}

annotation_schema <- function() {
  list(schema = list(seqnames = "seqnames", start = "start", end = "end",
    REF = "REF", ALT = "ALT", Transcript = "transcript"),
    left_schema = list(Transcript = "transcript"))
}


annotation_events <- function(directory, sample) {
  jsonlite::fromJSON(file.path(directory, sample, "filtered.events.json"),
    simplifyVector = FALSE)
}

write_annotation_maf <- function(path, rows) {
  data.table::fwrite(rows, path, sep = "\t", quote = TRUE, na = "NA")
  path
}

test_that("OncoKB annotations match sample, ALT, and transcript and retain custom MAF fields", {
  directory <- tempfile()
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  maf_path <- file.path(directory, "annotations.maf")
  schema_path <- file.path(directory, "oncokb-schema.json")
  maf <- data.frame(Chromosome = c("1", "1", "1", "1"),
    Start_Position = c(100L, 100L, 110L, 120L), End_Position = c(100L, 100L, 110L, 120L),
    Reference_Allele = "A", Tumor_Seq_Allele2 = c("T", "T", "C", "C"),
    Transcript = c("TX1", "TX1", "TX1", "OTHER"),
    Tumor_Sample_Barcode = c("S1", "S2", "S1", "S1"),
    VARIANT_SUMMARY = c('S1 says "sensitive"', 'S2 says "resistant"', "wrong ALT", "wrong transcript"),
    MUTATION_EFFECT_DESCRIPTION = c("effect one", "effect two", "wrong ALT", "wrong transcript"),
    vcf_pos = c(100L, 100L, 110L, 120L), vcf_ref = c("A", "A", "A", "A"),
    vcf_alt = c("T", "T", "C", "C"), Custom_Annotation = c("custom one", "custom two", "wrong ALT", "wrong transcript"),
    stringsAsFactors = FALSE, check.names = FALSE)
  write_annotation_maf(maf_path, maf)
  schema <- annotation_schema()
  schema$columns <- list(VARIANT_SUMMARY = "variant_summary",
    MUTATION_EFFECT_DESCRIPTION = "effect_description", vcf_pos = "vcf_pos", vcf_ref = "vcf_ref",
    vcf_alt = "vcf_alt", Custom_Annotation = "Custom_Annotation")
  jsonlite::write_json(schema, schema_path, auto_unbox = TRUE)
  cohort <- annotation_cohort()
  direct <- annotation_direct()

  suppressWarnings(lift_cli(cohort, direct, directory, schema = c(Genes = "gene"),
    annotations = list(list(input = maf_path, schema = schema_path))))

  s1 <- annotation_events(directory, "S1")
  s2 <- annotation_events(directory, "S2")
  expect_length(s1, 3L)
  expect_length(s2, 1L)
  expect_identical(s1[[1]]$variant_summary, 'S1 says "sensitive"')
  expect_identical(s2[[1]]$variant_summary, 'S2 says "resistant"')
  expect_identical(s1[[1]]$effect_description, "effect one")
  expect_identical(s2[[1]]$effect_description, "effect two")
  expect_equal(as.integer(s1[[1]]$vcf_pos), 100L)
  expect_identical(s1[[1]]$vcf_ref, "A")
  expect_identical(s1[[1]]$vcf_alt, "T")
  expect_identical(s1[[1]]$Custom_Annotation, "custom one")
  expect_null(s1[[2]]$variant_summary)
  expect_null(s1[[3]]$variant_summary)
  expect_identical(annotation_events(directory, "S3"), list())
})

test_that("annotation coordinates follow Variant_g mapping and fall back when unusable", {
  directory <- tempfile()
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  direct <- annotation_direct()[1, ]
  direct$GenomicLocation <- "chr1:100"
  descriptor <- annotation_schema()
  descriptor$columns <- list(Score = "annotation_score")
  base <- data.frame(sample = "S1", REF = "A", ALT = "T", Transcript = "TX1",
    Score = "matched", stringsAsFactors = FALSE)
  cases <- list(
    explicit = transform(base, GenomicLocation = "chr1:100", clinvar_GENEINFO = "DNMT3A:1788"),
    precedence = transform(base, GenomicLocation = "chr1:100", Locus = "chr2:200", chr = "2", pos = 200L),
    fallback_alias = transform(base, GenomicLocation = "not a locus", chr = "1", pos = 100L),
    fallback_inference = transform(base, GenomicLocation = "not a locus", Location = "chr1:100"),
    absent = transform(base, Locus = "chr2:200", chr = "1", pos = 100L))
  for (name in names(cases)) {
    path <- file.path(directory, paste0(name, ".tsv"))
    write_annotation_maf(path, cases[[name]])
    out <- file.path(directory, name)
    suppressWarnings(lift_cli(annotation_cohort()[1, ], direct, out,
      schema = c(Genes = "gene", GenomicLocation = "Variant_g"),
      annotations = list(list(input = path, schema = descriptor))))
    expect_identical(annotation_events(out, "S1")[[1]]$annotation_score, "matched", info = name)
  }
})

test_that("CSV Genotype nucleotide pairs infer reference, alternate, and anchored indel coordinates", {
  directory <- tempfile()
  on.exit(unlink(directory, recursive = TRUE))
  variants_path <- file.path(directory, "variants.csv")
  dir.create(directory)
  data.table::fwrite(data.frame(sample = c("S1", "S1"), chr = c("1", "1"),
    pos = c(10L, 20L), Genotype = c("G/T", "CAA/C"), Genes = c("SNV", "deletion")),
    variants_path)

  suppressWarnings(lift_cli(data.frame(sample = "S1", patient = "P1"), variants_path,
    file.path(directory, "out"), schema = c(Genes = "gene")))

  events <- annotation_events(file.path(directory, "out"), "S1")
  expect_identical(vapply(events, `[[`, character(1), "Genome_Location"),
    c("1:10-10", "1:20-22"))
  expect_identical(vapply(events, `[[`, character(1), "Variant_g"),
    c("1:10-10 G>T", "1:20-20 CAA>C"))
})


test_that("per-sample echtvar templates and shared site annotations stay sample-local", {
  directory <- tempfile()
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  direct <- data.frame(sample = c("S1", "S2"), chr = "1", pos = 100L,
    REF = "A", ALT = "T", Genes = c("G1", "G2"), stringsAsFactors = FALSE)
  vcf_template <- file.path(directory, "echtvar-{sample}.vcf")
  for (sample in c("S1", "S2")) {
    score <- if (sample == "S1") "0.11" else "0.92"
    writeLines(c("##fileformat=VCFv4.2",
      '##INFO=<ID=Score,Number=1,Type=Float,Description="Score">',
      "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
      paste("1", 100, ".", "A", "T", ".", "PASS", paste0("Score=", score), sep = "\t")),
      sub("\\{sample\\}", sample, vcf_template))
  }
  descriptor <- list(schema = list(seqnames = "seqnames", start = "start", end = "end",
    REF = "REF", ALT = "ALT"), columns = list(Score = "echtvar_score"), by_transcript = FALSE)

  suppressWarnings(lift_cli(annotation_cohort()[1:2, ], direct, file.path(directory, "template-out"),
    schema = c(Genes = "gene"), annotations = list(list(input = vcf_template, schema = descriptor))))

  s1 <- annotation_events(file.path(directory, "template-out"), "S1")[[1]]
  s2 <- annotation_events(file.path(directory, "template-out"), "S2")[[1]]
  expect_identical(s1$echtvar_score, 0.11)
  expect_identical(s2$echtvar_score, 0.92)

  shared_vcf <- file.path(directory, "shared.vcf")
  writeLines(c("##fileformat=VCFv4.2",
    '##INFO=<ID=dbNSFP_SIFT_score,Number=1,Type=Float,Description="SIFT score">',
    '##INFO=<ID=clinvar_CLNSIG,Number=1,Type=String,Description="Clinical significance">',
    '##INFO=<ID=unrelated,Number=1,Type=String,Description="Not exported by default">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    "1\t100\t.\tA\tT\t.\tPASS\tdbNSFP_SIFT_score=0.25;clinvar_CLNSIG=Pathogenic;unrelated=hidden"),
    shared_vcf)
  shared_descriptor <- list(schema = descriptor$schema, by_transcript = FALSE,
    columns = c(dbNSFP_SIFT_score = "echtvar_dbNSFP_SIFT_score", clinvar_CLNSIG = "echtvar_clinvar_CLNSIG"))
  shared_out <- file.path(directory, "shared-out")
  suppressWarnings(lift_cli(annotation_cohort(), direct, shared_out, schema = c(Genes = "gene"),
    annotations = list(list(input = shared_vcf, schema = shared_descriptor))))
  for (sample in c("S1", "S2")) {
    event <- annotation_events(shared_out, sample)[[1]]
    expect_identical(event$echtvar_dbNSFP_SIFT_score, 0.25)
    expect_identical(event$echtvar_clinvar_CLNSIG, "Pathogenic")
    expect_null(event$echtvar_unrelated)
  }
  expect_identical(annotation_events(shared_out, "S3"), list())
})

test_that("lift_cli_main accepts all annotation flags and descriptor JSON", {
  directory <- tempfile()
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  cohort_path <- file.path(directory, "cohort.csv")
  variants_path <- file.path(directory, "variants.csv")
  maf_path <- file.path(directory, "annotations.maf")
  oncokb_schema_path <- file.path(directory, "oncokb-schema.json")
  vcf_path <- file.path(directory, "annotations.vcf")
  echtvar_schema_path <- file.path(directory, "echtvar-schema.json")
  data.table::fwrite(data.frame(sample = "S1", patient = "P1"), cohort_path)
  data.table::fwrite(data.frame(sample = "S1", chr = "1", pos = 100L,
    REF = "A", ALT = "T", Genes = "G1", Transcript = "TX1"), variants_path)
  write_annotation_maf(maf_path, data.frame(Chromosome = "1", Start_Position = 100L,
    End_Position = 100L, Reference_Allele = "A", Tumor_Seq_Allele2 = "T",
    Transcript = "TX1", Tumor_Sample_Barcode = "S1", VARIANT_SUMMARY = "CLI annotation",
    MUTATION_EFFECT_DESCRIPTION = "CLI effect",
    stringsAsFactors = FALSE, check.names = FALSE))
  onco <- annotation_schema()
  onco$columns <- list(VARIANT_SUMMARY = "variant_summary", MUTATION_EFFECT_DESCRIPTION = "effect_description")
  jsonlite::write_json(onco, oncokb_schema_path, auto_unbox = TRUE)
  writeLines(c("##fileformat=VCFv4.2",
    '##INFO=<ID=dbNSFP_CADD_phred,Number=1,Type=Float,Description="CADD score">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    "1\t100\t.\tA\tT\t.\tPASS\tdbNSFP_CADD_phred=24.5"), vcf_path)
  jsonlite::write_json(list(schema = list(seqnames = "seqnames", start = "start",
    end = "end", REF = "REF", ALT = "ALT"), by_transcript = FALSE,
    columns = list(dbNSFP_CADD_phred = "echtvar_dbNSFP_CADD_phred")), echtvar_schema_path, auto_unbox = TRUE)

  suppressWarnings(lift_cli_main(c("--cohort", cohort_path, "--direct-input", variants_path,
    "--output-data-prefix", directory, "--cohort-name", "cli-out", "--event-schema",
    jsonlite::toJSON(list(Genes = "gene"), auto_unbox = TRUE), "--input", maf_path,
    "--schema", oncokb_schema_path, "--input", vcf_path,
    "--schema", echtvar_schema_path)))

  event <- annotation_events(file.path(directory, "cli-out"), "S1")[[1]]
  expect_identical(event$variant_summary, "CLI annotation")
  expect_identical(event$echtvar_dbNSFP_CADD_phred, 24.5)
})

test_that("invalid annotation schema and unmatched CLI annotation flags fail before output", {
  directory <- tempfile()
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  cohort <- data.frame(sample = "S1", patient = "P1")
  direct <- data.frame(sample = "S1", chr = "1", pos = 1L, REF = "A", ALT = "T")
  maf_path <- file.path(directory, "annotations.maf")
  write_annotation_maf(maf_path, data.frame(Chromosome = "1", Start_Position = 1L,
    End_Position = 1L, Reference_Allele = "A", Tumor_Seq_Allele2 = "T",
    Tumor_Sample_Barcode = "S1"))
  valid_schema <- annotation_schema()
  output <- file.path(directory, "should-not-exist")

  expect_error(lift_cli(cohort, direct, output, annotations = list(list(input = maf_path))))
  expect_false(dir.exists(output))
  expect_error(lift_cli(cohort, direct, output, annotations = list(list(schema = valid_schema))))
  expect_false(dir.exists(output))
  expect_error(lift_cli(cohort, direct, output, annotations = list(list(input = maf_path,
    schema = list(columns = list(broken = 1))))))
  expect_false(dir.exists(output))
  expect_error(lift_cli(cohort, direct, output, annotations = list(list(input = file.path(directory, "missing.vcf"),
    schema = list(schema = valid_schema$schema)))))
  expect_false(dir.exists(output))

  cohort_path <- file.path(directory, "cohort.csv")
  variants_path <- file.path(directory, "variants.csv")
  data.table::fwrite(cohort, cohort_path)
  data.table::fwrite(direct, variants_path)
  expect_error(lift_cli_main(c("--cohort", cohort_path, "--direct-input", variants_path,
    "--output-data-prefix", directory, "--cohort-name", "invalid-cli", "--input", maf_path)))
  expect_false(dir.exists(file.path(directory, "invalid-cli")))
  expect_error(lift_cli_main(c("--cohort", cohort_path, "--direct-input", variants_path,
    "--output-data-prefix", directory, "--cohort-name", "invalid-cli", "--input",
    file.path(directory, "missing.vcf"), "--schema", "{malformed")))
  expect_false(dir.exists(file.path(directory, "invalid-cli")))
})

test_that("MAF indel anchors and sample patterns survive annotation joins", {
  directory <- tempfile()
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  direct <- data.frame(Sample = c("S1-tissue", "S2-tissue"), Locus = "chr1:20",
    Genotype = "CAA/C", Transcript = "TX1", Genes = "DEL")
  maf <- data.frame(Chromosome = "1", Start_Position = 21L, End_Position = 22L,
    Reference_Allele = "AA", Tumor_Seq_Allele2 = "-", vcf_pos = 20L,
    vcf_ref = "CAA", vcf_alt = "C", Transcript_ID = "TX1",
    Tumor_Sample_Barcode = c("S1-tissue", "S2-tissue"),
    VARIANT_SUMMARY = c("first", "second"), MUTATION_EFFECT_DESCRIPTION = c("one", "two"))
  path <- write_annotation_maf(file.path(directory, "indels.maf"), maf)
  suppressWarnings(lift_cli(annotation_cohort()[1:2, ], direct, file.path(directory, "out"),
    sample_column = "Sample", sample_pattern = "^S[0-9]+", schema = c(Genes = "gene"),
    annotations = list(list(input = path, schema = list(columns = c(VARIANT_SUMMARY = "variant_summary",
      MUTATION_EFFECT_DESCRIPTION = "effect_description"))))))
  first <- annotation_events(file.path(directory, "out"), "S1")[[1]]
  second <- annotation_events(file.path(directory, "out"), "S2")[[1]]
  expect_identical(first$variant_summary, "first")
  expect_identical(second$variant_summary, "second")
  expect_identical(first$Variant_g, "1:20-20 CAA>C")
})

test_that("CLI annotation pairs preserve source order and reject unpaired schemas", {
  directory <- tempfile()
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  cohort <- file.path(directory, "cohort.tsv")
  direct <- file.path(directory, "direct.tsv")
  first <- file.path(directory, "first.tsv")
  second <- file.path(directory, "second.tsv")
  data.table::fwrite(data.frame(sample = "S1", patient = "P1"), cohort, sep = "\t")
  data.table::fwrite(data.frame(sample = "S1", chr = "1", pos = 10L, ALT = "T", Transcript = "TX"), direct, sep = "\t")
  data.table::fwrite(data.frame(chr = "1", pos = 10L, ALT = "T", Transcript = "TX", payload = "first"), first, sep = "\t")
  data.table::fwrite(data.frame(chr = "1", pos = 10L, ALT = "T", Transcript = "TX", payload = "second"), second, sep = "\t")
  descriptor <- '{"columns":{"payload":"score"}}'
  base <- c("--cohort", cohort, "--direct-input", direct, "--output-data-prefix", directory)
  suppressWarnings(lift_cli_main(c(base, "--cohort-name", "forward", "--input", first, "--schema", descriptor,
    "--input", second, "--schema", descriptor)))
  suppressWarnings(lift_cli_main(c(base, "--cohort-name", "reverse", "--input", second, "--schema", descriptor,
    "--input", first, "--schema", descriptor)))
  forward <- annotation_events(file.path(directory, "forward"), "S1")[[1]]
  reverse <- annotation_events(file.path(directory, "reverse"), "S1")[[1]]
  expect_identical(c(forward$score___x, forward$score___y), c("first", "second"))
  expect_identical(c(reverse$score___x, reverse$score___y), c("second", "first"))
  expect_error(lift_cli_main(c(base, "--cohort-name", "bad", "--schema", descriptor)), "preceding --input")
  expect_error(lift_cli_main(c(base, "--cohort-name", "bad", "--input", first, "--input", second)), "followed by --schema")
  expect_error(lift_cli_main(c(base, "--cohort-name", "bad", "--input", first)), "requires --schema")
})

test_that("CLI retains OncoKB effects when a later source supplies empty descriptions", {
  directory <- tempfile()
  on.exit(unlink(directory, recursive = TRUE))
  cohort <- data.frame(sample = "S1", patient = "P1")
  direct <- data.frame(sample = "S1", chr = "1", pos = 1:3, REF = "G", ALT = "A",
    gene = "UNKNOWN", effect_description = "input effect")
  onco <- data.frame(chr = "1", pos = 1:3, REF = "G", ALT = "A",
    MUTATION_EFFECT_DESCRIPTION = c("OncoKB effect", "", "second effect"))
  later <- data.frame(chr = "1", pos = 1:2, REF = "G", ALT = "A", description = c("", NA_character_))
  suppressWarnings(lift_cli(cohort, direct, directory, tier = "myeloseqer",
    annotations = list(
      list(input = onco, schema = list(by_transcript = FALSE,
        columns = c(MUTATION_EFFECT_DESCRIPTION = "effect_description"))),
      list(input = later, schema = list(by_transcript = FALSE,
        columns = c(description = "effect_description"))))))
  events <- jsonlite::fromJSON(file.path(directory, "S1", "filtered.events.json"))
  expect_identical(events$effect_description, c("OncoKB effect", "input effect", "second effect"))
  expect_false(any(c("effect_description___x", "effect_description___y") %in% names(events)))
})

test_that("CLI annotation JSON schemas override common-column policies by output name", {
  directory <- tempfile()
  on.exit(unlink(directory, recursive = TRUE))
  cohort <- data.frame(sample = "S1", patient = "P1")
  direct <- data.frame(sample = "S1", chr = "1", pos = 1:2, REF = "A", ALT = "T",
    gene = "left", VAF = c(0.1, NA_real_))
  ann <- data.frame(chr = "1", pos = 1:2, REF = "A", ALT = "T", gene = "right",
    score = c(NA_real_, 0.2))
  schema <- jsonlite::toJSON(list(by_transcript = FALSE, columns = list(score = "VAF", gene = "gene"),
    common_columns = "left", common_columns_schema = list(VAF = "right_fill")), auto_unbox = TRUE)
  suppressWarnings(lift_cli(cohort, direct, directory,
    annotations = list(list(input = ann, schema = schema))))
  events <- jsonlite::fromJSON(file.path(directory, "S1", "filtered.events.json"))
  expect_identical(events$gene, rep("left", 2))
  expect_equal(events$VAF, c(0.1, 0.2))
  expect_false(any(c("VAF___x", "VAF___y", "gene___x", "gene___y") %in% names(events)))
})
