test_that("fusion loci retain ordered single-base breakpoints without expanding rows", {
  x <- data.table::data.table(Locus = c("negative", "chr22:23631808-chr9:133729451",
    "chr1:80-chr1:20", "chr2:10-chr3:20-chrX:30", "chr4:40", "chr4:50-55"), REF = "CAA")
  before <- data.table::copy(x)
  out <- read_any_variants(x)
  expect_identical(x, before)
  expect_identical(out$seqnames, c(NA_character_, "22", "1", "2", "4", "4"))
  expect_identical(out$start, c(NA_integer_, 23631808L, 80L, 10L, 40L, 50L))
  expect_identical(out$end, c(NA_integer_, 23631808L, 80L, 10L, 42L, 55L))
  expect_identical(out$fusion_gene_coords, c(NA_character_,
    "22:23631808-23631808,9:133729451-133729451", "1:80-80,1:20-20",
    "2:10-10,3:20-20,X:30-30", NA_character_, NA_character_))
  expect_identical(out$Locus, x$Locus)
  expect_equal(read_any_variants(out[2:6]), out[2:6])
  expect_equal(read_any_variants(out, schema = c(Locus = "Variant_g")), out)
  fusion_only <- read_any_variants(x[2:3, "Locus", with = FALSE])
  expect_identical(fusion_only$start, out$start[2:3])
  expect_identical(fusion_only$fusion_gene_coords, out$fusion_gene_coords[2:3])
})

test_that("explicit fusion loci override aliases and validate every breakpoint", {
  x <- data.frame(Locus = c("negative", NA, ".", "chr2:20-chr9:1"), chr = "8", pos = 900L)
  schema <- c(Locus = "Variant_g")
  out <- read_any_variants(x, schema = schema)
  expect_identical(out$start, c(NA_integer_, NA_integer_, NA_integer_, 20L))
  expect_identical(out$end, out$start)
  expect_identical(out$fusion_gene_coords[4], "2:20-20,9:1-1")
  expect_identical(read_any_variants(x)$start, rep(900L, 4L))
  empty <- read_any_variants(out[0], schema = schema)
  expect_identical(empty$start, integer())
  expect_identical(empty$fusion_gene_coords, character())
  for (locus in c("chr1:0-chr2:20", "chr1:10-chr2:0", "chr1:10-chr2:2147483648",
    "chr1:10-chr2:20-chr3:0")) {
    expect_error(read_any_variants(data.frame(Locus = locus), schema = schema), "integer coordinates")
  }
  for (locus in c("chr1:10-20-chr2:30", "chr1:10-chr2:20-30", "chr1:10-chr2:",
    "chr1:10--chr2:20", "chr1:10-chr2:20-extra")) {
    malformed <- read_any_variants(data.frame(Locus = c("chr1:1", locus)), schema = schema)
    expect_true(is.na(malformed$start[2]))
  }
  expect_error(read_any_variants(data.frame(a = "chr1:10-chr2:20", b = "chr3:30")), "Ambiguous locus")
})

test_that("fusion joins require the entire ordered breakpoint set", {
  left <- data.table::data.table(Locus = c("chr1:10-chr2:20", "chr1:10-chr3:30", "chr1:10"), id = 1:3)
  right <- data.frame(Locus = c("1:10-2:20", "chr1:10-chr2:21", "chr1:10", "chr2:20-chr1:10"),
    score = c("fusion", "other partner", "site", "reversed"))
  for (mode in c("equal", "any", "within", "start", "end")) {
    out <- left_join_events(left, right, by_alt = FALSE, by_transcript = FALSE, type = mode,
      columns = c(score = "score"))
    expect_identical(out$id, 1:3)
    expect_identical(out$score, c("fusion", NA_character_, "site"))
  }
  normalized <- read_any_variants(left)
  site <- data.frame(chr = "1", pos = 10L, score = "site")
  out <- left_join_events(normalized, site, by_alt = FALSE, by_transcript = FALSE, columns = "score")
  expect_identical(out$score, c(NA_character_, NA_character_, "site"))
  expect_identical(normalized$fusion_gene_coords, c("1:10-10,2:20-20", "1:10-10,3:30-30", NA_character_))
})

test_that("direct fusion export supplies both genomic locations and fusion labels", {
  x <- data.frame(Locus = c("chr22:23631808-chr9:133729451", "chr1:10-chr2:20-chr3:30"),
    Genes = c("BCR(13)::ABL1(2)", "A::B::C"))
  schema <- c(Genes = "gene")
  events <- jsonlite::fromJSON(create_filtered_events_direct(x, schema = schema), simplifyVector = FALSE)
  expect_identical(events[[1]]$fusion_genes, x$Genes[1])
  expect_identical(events[[1]]$Genome_Location, "22:23631558-23632058,9:133729201-133729701")
  expect_identical(events[[1]]$Variant_g, "22:23631808, 9:133729451")
  expect_identical(events[[2]]$fusion_gene_coords, "1:1-260,2:1-270,3:1-280")
  expect_identical(events[[2]]$Variant, "1:10, 2:20, 3:30")
  expect_identical(events[[1]]$type, "fusion")
  expect_identical(events[[1]]$vartype, "fusion")
  x$type <- "FUSION"; x$vartype <- "inframe_fusion"; x$fusion_genes <- "supplied"
  x$Genome_Location <- "custom"; x$Variant <- "reported fusion"
  supplied <- jsonlite::fromJSON(create_filtered_events_direct(x, schema = c(schema, Locus = "Variant_g")))
  expect_identical(supplied$type, x$type)
  expect_identical(supplied$vartype, x$vartype)
  expect_identical(supplied$fusion_genes, x$fusion_genes)
  expect_identical(supplied$Genome_Location, supplied$fusion_gene_coords)
  expect_identical(supplied$Variant, x$Variant)
  expect_identical(supplied$Variant_g, c("22:23631808, 9:133729451", "1:10, 2:20, 3:30"))
  expect_identical(supplied$gene, x$Genes)
  hooked <- create_filtered_events_direct(x, schema = c(schema, Locus = "Variant_g"),
    return_table = TRUE, post_hoc_modification = function(events) {
      expect_identical(events$fusion_gene_coords[1], "22:23631808-23631808,9:133729451-133729451")
      events
    })
  expect_identical(hooked$fusion_gene_coords[1], "22:23631558-23632058,9:133729201-133729701")
  same_chr <- data.frame(Locus = "chr1:80-chr1:20", Genes = "A(1)::B(2)")
  same <- jsonlite::fromJSON(create_filtered_events_direct(same_chr, schema = schema))
  expect_identical(same$Variant_g, "1:80, 1:20")
  expect_identical(same$fusion_gene_coords, "1:1-330,1:1-270")
  expect_identical(same$gene, same_chr$Genes)
})

test_that("CLI exports SNVs and both fusion findings with sample-local annotations", {
  root <- tempfile(); dir.create(root); on.exit(unlink(root, recursive = TRUE))
  x <- data.frame(Sample = c("S1", "S1", "S1", "S2"),
    Genes = c("CSF3R", "BCR(13)::ABL1(2)", "BCR(14)::ABL1(2)", NA_character_),
    Variant.Effect = c("missense", NA, NA, NA), Type = c("SNV", "FUSION", "FUSION", NA),
    Amino.Acid.Change = c("p.E1K", NA, NA, NA), Coding = c("c.1G>A", NA, NA, NA),
    Transcript = c("TX", NA, NA, NA),
    Locus = c("chr1:10", "chr22:23631808-chr9:133729451", "chr22:23632600-chr9:133729451", "negative"),
    Frequency = c(50, NA, NA, NA), Coverage = c(100, NA, NA, NA), Genotype = c("G/A", NA, NA, NA))
  x$Exon <- c("1/2", NA, NA, NA)
  path <- file.path(root, "variants.csv"); data.table::fwrite(x, path)
  maf <- file.path(root, "annotations.maf")
  data.table::fwrite(data.frame(Chromosome = "1", Start_Position = 10, End_Position = 10,
    Reference_Allele = "G", Tumor_Seq_Allele2 = "A", Transcript_ID = "TX",
    Tumor_Sample_Barcode = "S1", VARIANT_SUMMARY = "SNV summary"), maf, sep = "\t")
  for (sample in c("S1", "S2")) writeLines(c("##fileformat=VCFv4.2",
    '##INFO=<ID=Score,Number=1,Type=Float,Description="Score">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    "1\t10\t.\tG\tA\t.\tPASS\tScore=0.5"), file.path(root, paste0(sample, ".vcf")))
  schema <- testthat::test_path("..", "..", "myeloseqer.filtered-events.schema.json")
  out <- file.path(root, "out")
  suppressWarnings(lift_cli(data.frame(sample = c("S1", "S2"), patient = c("P1", "P2")), path,
    out, schema = schema, show_all_svs_tags = TRUE, annotations = list(
      list(input = maf, schema = list(columns = c(VARIANT_SUMMARY = "variant_summary"))),
      list(input = file.path(root, "{sample}.vcf"), schema = list(by_transcript = FALSE,
        columns = c(Score = "score"))))))
  events <- jsonlite::fromJSON(file.path(out, "S1", "filtered.events.json"), simplifyVector = FALSE)
  expect_identical(vapply(events, `[[`, character(1), "gene"), x$Genes[1:3])
  expect_identical(vapply(events, `[[`, character(1), "sample"), rep("S1", 3))
  expect_identical(events[[1]]$variant_summary, "SNV summary")
  expect_equal(events[[1]]$score, 0.5)
  expect_identical(events[[2]]$fusion_gene_coords, "22:23631558-23632058,9:133729201-133729701")
  expect_identical(events[[3]]$fusion_gene_coords, "22:23632350-23632850,9:133729201-133729701")
  expect_identical(events[[2]]$Variant_g, "22:23631808, 9:133729451")
  expect_identical(events[[3]]$Variant_g, "22:23632600, 9:133729451")
  expect_identical(events[[2]]$type, "FUSION")
  expect_identical(events[[2]]$fusion_genes, x$Genes[2])
  expect_null(events[[2]]$variant_summary)
  expect_null(events[[3]]$score)
  expect_identical(jsonlite::fromJSON(file.path(out, "S2", "filtered.events.json")), list())
  metadata <- jsonlite::fromJSON(file.path(out, "datafiles.json"))
  expect_identical(metadata$sample, c("S1", "S2"))
  expect_match(metadata$summary[1], "BCR(13)::ABL1(2)", fixed = TRUE)
  expect_match(metadata$summary[1], "BCR(14)::ABL1(2)", fixed = TRUE)
})
