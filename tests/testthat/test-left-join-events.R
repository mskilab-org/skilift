test_that("default keys distinguish alleles and transcripts without mutating keyed inputs", {
  left <- data.table::data.table(chr = c("chr1", "1", "chr1", "chr1"),
    pos = c(20L, 10L, 10L, 10L), ALT = c("G", "T", "C", "T"),
    Transcript_ID = c("T2", "T1", "T1", "T9"), id = 1:4)
  right <- data.table::data.table(seqnames = "1", start = c(10L, 20L),
    ALT = c("T", "G"), Feature = c("T1", "T2"), score = c(1, 2))
  data.table::setkeyv(left, "id")
  data.table::setkeyv(right, "start")
  before_left <- data.table::copy(left)
  before_right <- data.table::copy(right)
  out <- left_join_events(left, right)
  expect_identical(out$id, 1:4)
  expect_identical(out$score, c(2, 1, NA, NA))
  expect_identical(out$chr, left$chr)
  expect_identical(left, before_left)
  expect_identical(right, before_right)
})

test_that("ALT and transcript constraints can each be disabled explicitly", {
  left <- data.table::data.table(chr = "1", pos = 10L, ALT = "T", transcript = "T1")
  right <- data.table::data.table(chr = "1", pos = 10L, ALT = c("C", "T"),
    transcript = c("T1", "T2"), score = c("allele", "transcript"))
  expect_identical(left_join_events(left, right)$score, NA_character_)
  expect_identical(left_join_events(left, right, by_alt = FALSE)$score, "allele")
  expect_identical(left_join_events(left, right, by_transcript = FALSE)$score, "transcript")
  expect_identical(left_join_events(left, right, by_alt = FALSE, by_transcript = FALSE)$score,
    c("allele", "transcript"))
  expect_identical(left_join_events(left[, .(chr, pos)], right,
    by_alt = FALSE, by_transcript = FALSE, columns = "score")$score, c("allele", "transcript"))
})

test_that("schemas map custom keys and project named annotation columns", {
  left <- data.table::data.table(ch = "chr2", lo = 10L, hi = 11L, a = "T", tx = "T1")
  right <- data.table::data.table(ch = "2", lo = 10L, hi = 11L, a = "T", tx = "T1", score = 0.8)
  schema <- c(ch = "seqnames", lo = "start", hi = "end", a = "ALT", tx = "transcript")
  out <- left_join_events(left, right, left_schema = schema, right_schema = as.list(schema),
    columns = c(score = "annotation_score"))
  expect_identical(names(out), c(names(left), "annotation_score"))
  expect_identical(out$annotation_score, 0.8)
  expect_error(left_join_events(left, right, left_schema = c(absent = "start")), "schema columns")
  expect_error(left_join_events(left, right, left_schema = c(ch = "start", lo = "start")), "unique")
  expect_error(left_join_events(left, right, left_schema = c(ch = "unsupported")), "schema")
  remapped <- left_join_events(left, right, left_schema = schema, right_schema = schema,
    columns = c(score = "safe_key"))
  expect_identical(remapped$safe_key, 0.8)
})

test_that("locus guessing is bounded and explicit locus schemas bypass the probe", {
  left <- data.table::data.table(Location = c("control", "chr1:10-11", "chr2:20"),
    ALT = "T", transcript = "T1", id = 1:3)
  right <- data.table::data.table(chr = c("1", "2"), pos = c(10L, 20L),
    end = c(11L, 20L), ALT = "T", transcript = "T1", score = c(1, 2))
  expect_identical(left_join_events(left, right)$score, c(NA, 1, 2))
  ambiguous <- data.table::copy(left)
  ambiguous$Other <- ambiguous$Location
  expect_error(left_join_events(ambiguous, right), "Ambiguous")
  late <- data.table::data.table(Location = c("control", "control", "control", "1:10-11"),
    ALT = "T", transcript = "T1")
  expect_error(left_join_events(late, right), "missing required")
  expect_identical(left_join_events(late, right, left_schema = c(Location = "locus"))$score,
    c(NA, NA, NA, 1))
})

test_that("interval modes preserve overlap direction, boundaries and key partitions", {
  left <- data.table::data.table(chr = "chr2", start = 100L, end = 120L, ALT = "C", transcript = "T1")
  right <- data.table::data.table(chr = "2", start = c(110L, 90L, 100L, 110L, 100L, 100L),
    end = c(130L, 130L, 110L, 120L, 120L, 120L), ALT = c("C", "C", "C", "C", "G", "C"),
    transcript = c("T1", "T1", "T1", "T1", "T1", "T2"), score = 1:6)
  expect_identical(left_join_events(left, right)$score, NA_integer_)
  expect_identical(left_join_events(left, right, type = "any")$score, 1:4)
  expect_identical(left_join_events(left, right, type = "within")$score, 2L)
  expect_identical(left_join_events(left, right, type = "start")$score, 3L)
  expect_identical(left_join_events(left, right, type = "end")$score, 4L)
  expect_identical(left_join_events(left, right, type = "any", by_alt = FALSE,
    by_transcript = FALSE)$score, 1:6)
  expect_identical(left_join_events(left, right, type = "any", by_transcript = FALSE)$score, c(1:4, 6L))
  expect_identical(left_join_events(left, right, type = "any", by_alt = FALSE)$score, 1:5)
  right$transcript <- "absent"
  expect_identical(left_join_events(left, right, type = "any")$score, NA_integer_)
})

test_that("left joins expand duplicates in source order and retain all unmatched rows", {
  left <- data.table::data.table(chr = "1", pos = c(20L, 10L, 10L, 30L), ALT = "T", transcript = "T1", id = 1:4)
  right <- data.table::data.table(chr = "chr1", pos = c(10L, 20L, 10L), ALT = "T", transcript = "T1", score = c("a", "b", "c"))
  for (type in c("equal", "any")) {
    out <- left_join_events(left, right, type = type)
    expect_identical(out$id, c(1L, 2L, 2L, 3L, 3L, 4L))
    expect_identical(out$score, c("b", "a", "c", "a", "c", NA))
  }
  expect_identical(left_join_events(left[0], right)$score, character())
  expect_identical(left_join_events(left, right[0])$score, rep(NA_character_, 4L))
  expect_identical(left_join_events(left, right[0], type = "any")$id, 1:4)
})

test_that("missing key values never match each other and invalid coordinates fail", {
  left <- data.table::data.table(chr = c("1", "1", "1", "", ".", NA, "1", "1", "1", "1"),
    pos = c(10L, 10L, 10L, 10L, 10L, 10L, NA, 10L, 10L, 10L),
    ALT = c(NA, "", ".", "T", "T", "T", "T", "T", "T", "T"),
    transcript = c(rep("T1", 7), NA, "", "."), id = 1:10)
  right <- data.table::copy(left)
  right$score <- seq_len(nrow(right))
  for (type in c("equal", "any")) {
    out <- left_join_events(left, right, type = type, columns = "score")
    expect_identical(out$id, 1:10)
    expect_identical(out$score, rep(NA_integer_, 10L))
  }
  valid <- data.table::data.table(chr = "1", pos = 10L, ALT = "T", transcript = "T1")
  expect_error(left_join_events(valid[, .(chr, pos, ALT)], valid), "transcript")
  expect_error(left_join_events(valid[, .(chr, pos, transcript)], valid), "ALT")
  for (bad in c(-1, 0, 1.5, Inf, .Machine$integer.max + 1)) {
    invalid <- data.table::copy(valid)
    invalid$pos <- bad
    expect_error(left_join_events(invalid, valid), "coordinates")
  }
  invalid <- data.table::copy(valid)
  invalid$end <- 9L
  expect_error(left_join_events(invalid, valid), "end must")
})

test_that("MAF, TSV and VCF paths join across formats without altering allele representations", {
  root <- tempfile()
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  maf <- data.table::data.table(Chromosome = "chr1", Start_Position = c(100L, 101L),
    End_Position = c(100L, 101L), Reference_Allele = "A", Tumor_Seq_Allele2 = "T",
    Transcript_ID = "ENST1", score = c(0.4, 0.8))
  maf_path <- file.path(root, "annotations.maf")
  data.table::fwrite(maf, maf_path, sep = "\t")
  left <- data.table::data.table(chr = "1", pos = c(101L, 100L), ALT = "T", transcript = "ENST1")
  tsv_path <- file.path(root, "variants.tsv")
  data.table::fwrite(left, tsv_path, sep = "\t")
  expect_identical(left_join_events(tsv_path, maf_path, columns = "score")$score, c(0.8, 0.4))
  vcf <- file.path(root, "annotations.vcf")
  writeLines(c("##fileformat=VCFv4.2", "##contig=<ID=1,length=1000>",
    '##INFO=<ID=TRANSCRIPT,Number=1,Type=String,Description="Transcript ID">',
    '##INFO=<ID=SCORE,Number=1,Type=Float,Description="Annotation score">',
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
    "1\t100\t.\tA\tT\t.\tPASS\tTRANSCRIPT=ENST1;SCORE=0.4",
    "1\t101\t.\tA\tT\t.\tPASS\tTRANSCRIPT=ENST1;SCORE=0.8"), vcf)
  expect_equal(left_join_events(tsv_path, vcf, columns = c(SCORE = "score"))$score, c(0.8, 0.4))
  expect_equal(left_join_events(vcf, maf_path, columns = "score")$score, c(0.4, 0.8))
  left$transcript <- "ENST1.1"
  expect_identical(left_join_events(left, maf_path, columns = "score")$score, c(NA_real_, NA_real_))
  left$transcript <- "ENST1"
  left$ALT <- "T,G"
  expect_identical(left_join_events(left, maf_path, columns = "score")$score, c(NA_real_, NA_real_))
})
test_that("unified variant tables join fusion annotations by every breakpoint while small keys stay strict", {
  left <- data.table::data.table(Sample = c("S1", "S1", "S1"),
    Locus = c("chr1:10-chr2:20", "chr1:10-chr3:30", "chr1:10"),
    ALT = c(NA_character_, NA_character_, "T"), Transcript = c(NA_character_, NA_character_, "TX1"),
    REF = c(NA_character_, NA_character_, "A"), id = 1:3)
  right <- data.table::data.table(Sample = c("S1", "S1", "S1", "S1"),
    Locus = c("1:10-2:20", "chr1:10-chr2:21", "chr2:20-chr1:10", "chr1:10"),
    ALT = c(NA_character_, NA_character_, NA_character_, "T"),
    Transcript = c(NA_character_, NA_character_, NA_character_, "TX2"),
    REF = c(NA_character_, NA_character_, NA_character_, "A"),
    OncoKB = c("exact", "other partner", "reversed", "wrong transcript"))
  out <- left_join_events(left, right, columns = "OncoKB")
  expect_identical(out$OncoKB, c("exact", NA_character_, NA_character_))
  right$Transcript[4] <- "TX1"
  expect_identical(left_join_events(left, right, columns = "OncoKB")$OncoKB,
    c("exact", NA_character_, "wrong transcript"))
  right$ALT[4] <- "C"
  expect_identical(left_join_events(left, right, columns = "OncoKB")$OncoKB,
    c("exact", NA_character_, NA_character_))
})


test_that("multiple annotation sources expand matches with independent schemas and options", {
  left <- data.table::data.table(chr = "1", pos = 10L, ALT = "T", transcript = "T1", score = "original")
  first <- data.table::data.table(chr = "1", pos = 10L, ALT = "T", transcript = "T1", score = c("a", "b"))
  second <- data.table::data.table(ch = "1", lo = 10L, score = c("c", "d"))
  sources <- list(first = list(input = first, columns = "score"),
    second = list(input = second, schema = c(ch = "seqnames", lo = "start"),
      by_alt = FALSE, by_transcript = FALSE, columns = c(score = "second_score")))
  out <- left_join_events(left, sources)
  expect_identical(out$score___x, rep("original", 4))
  expect_identical(out$score___y, c("a", "a", "b", "b"))
  expect_false(any(c("score.x", "score.y") %in% names(out)))
  expect_error(left_join_events(left, first, columns = c(score = "chr"), suffix = c("", "")), "collide")
})

test_that("inferred reference spans and MAF allele selection determine exact keys", {
  left <- data.table::data.table(chr = "1", pos = 10L, REF = "AA", ALT = "T", transcript = "T1")
  right <- data.table::data.table(Chromosome = "chr1", Start_Position = 10L,
    End_Position = c(10L, 11L), Reference_Allele = "AA", Tumor_Seq_Allele2 = "AA",
    Tumor_Seq_Allele1 = "T", Transcript_ID = "T1", score = c("point", "span"))
  expect_identical(left_join_events(left, right, columns = "score")$score, "span")
  expect_identical(left_join_events(left, right, columns = "score",
    right_schema = c(Tumor_Seq_Allele2 = "ALT"))$score, NA_character_)
})

test_that("overlap partitions cannot collide on delimiters in key values", {
  left <- data.table::data.table(chr = "1", start = 10L, end = 20L,
    ALT = "A:T", transcript = "T1")
  right <- data.table::data.table(chr = "1", start = 15L, end = 25L,
    ALT = c("A", "A:T"), transcript = c("T:T1", "T1"), score = c("wrong", "right"))
  expect_identical(left_join_events(left, right, type = "any")$score, "right")
})

test_that("effect descriptions retain existing text across empty annotation matches", {
  left <- data.table::data.table(chr = "1", pos = 1:8, ALT = "T", transcript = "TX",
    effect_description = c(rep("existing", 7), NA_character_))
  right <- data.table::data.table(chr = "1", pos = 1:6, ALT = "T", transcript = "TX",
    description = c("", NA, "   ", ".", "NA", "replacement"))
  before <- data.table::copy(left)
  result <- left_join_events(left, right, columns = c(description = "effect_description"))
  expect_identical(left, before)
  expect_identical(result$effect_description, c(rep("existing", 5), "replacement", "existing", NA_character_))
  expect_false(any(c("effect_description.x", "effect_description.y") %in% names(result)))
  repeated <- right[rep(6L, 2)]
  repeated$description <- c("", "replacement")
  expect_identical(left_join_events(left[6], repeated, columns = c(description = "effect_description"))$effect_description,
    c("existing", "replacement"))
})

test_that("common-column policies preserve side priority, missingness and expanded row order", {
  left <- data.table::data.table(chr = "1", pos = 1:6, ALT = "T", transcript = "TX",
    score = c("left", NA, "", ".", "NA", NA), id = 1:6)
  right <- data.table::data.table(chr = "1", pos = c(1L, 1L, 2L, 3L, 4L, 5L),
    ALT = "T", transcript = "TX", score = c("right", NA, "fill", "replacement", NA, "replacement"),
    extra = 1:6)
  before_left <- data.table::copy(left)
  before_right <- data.table::copy(right)
  expected_left <- c("left", "left", NA, "", ".", "NA", NA)
  expected_right <- c("right", NA, "fill", "replacement", NA, "replacement", NA)
  expected <- list(left = expected_left, right = expected_right,
    left_fill = c("left", "left", "fill", "", ".", "NA", NA),
    right_fill = c("right", "left", "fill", "replacement", ".", "replacement", NA))
  for (type in c("equal", "any")) {
    suffixed <- left_join_events(left, right, type = type)
    expect_identical(suffixed$score___x, expected_left)
    expect_identical(suffixed$score___y, expected_right)
    expect_true(all(c("score___x", "score___y") %in% names(suffixed)))
    for (policy in names(expected)) {
      out <- left_join_events(left, right, type = type, common_columns = policy)
      expect_identical(out$score, expected[[policy]], info = policy)
      expect_identical(names(out), c(names(left), "extra"))
      expect_identical(out$id, c(1L, 1:6))
      expect_identical(out$extra, c(1:6, NA_integer_))
    }
  }
  expect_identical(left, before_left)
  expect_identical(right, before_right)
})

test_that("per-column policies override the global policy by renamed output", {
  left <- data.table::data.table(chr = "1", pos = 1:2, ALT = "T", transcript = "TX",
    score = c(1L, NA_integer_), gene = c("left", "left"), keep = c("left", NA),
    both = c("left", "left"), other = "unchanged")
  right <- data.table::data.table(chr = "1", pos = 1:2, ALT = "T", transcript = "TX",
    incoming = c(NA_integer_, 2L), gene = c("right", NA), keep = c("right", "fill"),
    both = "right", extra = "added")
  columns <- c(incoming = "score", gene = "gene", keep = "keep", both = "both", extra = "extra")
  schema <- c(score = "right_fill", gene = "right", keep = "left_fill", both = "suffix", absent = "right")
  for (mapping in list(schema, as.list(schema))) {
    out <- left_join_events(left, right, columns = columns, common_columns = "left",
      common_columns_schema = mapping, suffix = c("_left", "_right"))
    expect_identical(out$score, c(1L, 2L))
    expect_identical(out$gene, c("right", NA_character_))
    expect_identical(out$keep, c("left", "fill"))
    expect_identical(out$both_left, rep("left", 2))
    expect_identical(out$both_right, rep("right", 2))
    expect_identical(out$other, rep("unchanged", 2))
    expect_identical(out$extra, rep("added", 2))
  }
  out <- left_join_events(left, right, columns = columns,
    common_columns_schema = c(score = "left"))
  expect_identical(out$score, left$score)
  expect_identical(out$gene___x, left$gene)
  expect_identical(out$gene___y, right$gene)
})

test_that("source descriptors inherit policies and can replace their overrides", {
  left <- data.table::data.table(chr = "1", pos = 1:2, ALT = "T", transcript = "TX",
    score = c(1L, NA_integer_), gene = "left")
  first <- data.table::copy(left)
  first$score <- c(NA_integer_, 2L)
  first$gene <- "first"
  second <- data.table::copy(left)
  second$score <- c(3L, 4L)
  second$gene <- "second"
  inherited <- left_join_events(left, list(first = list(input = first), second = list(input = second)),
    common_columns = "left", common_columns_schema = c(score = "right_fill"))
  expect_identical(inherited$score, c(3L, 4L))
  expect_identical(inherited$gene, rep("left", 2))
  replaced <- left_join_events(left, list(first = list(input = first),
    second = list(input = second, common_columns = "right", common_columns_schema = list(score = "left"))),
    common_columns = "left", common_columns_schema = c(score = "right_fill"))
  expect_identical(replaced$score, c(1L, 2L))
  expect_identical(replaced$gene, rep("second", 2))
})

test_that("collapsed common columns handle empty inputs and compatible types", {
  left <- data.table::data.table(chr = "1", pos = 1:2, ALT = "T", transcript = "TX",
    score = c(1L, NA_integer_))
  right <- data.table::copy(left)
  right$score <- c(NA_real_, 2.5)
  for (policy in c("left", "right", "left_fill", "right_fill")) {
    expect_identical(left_join_events(left[0], right, common_columns = policy)$score,
      if (policy == "right" || policy == "right_fill") numeric() else integer())
    empty_right <- left_join_events(left, right[0], common_columns = policy)$score
    expect_equal(empty_right, if (policy == "right") rep(NA_real_, 2) else left$score)
  }
  for (policy in c("left_fill", "right_fill")) {
    expect_identical(left_join_events(left, right, common_columns = policy)$score, c(1, 2.5))
  }
  left$score <- c(NaN, 1)
  right$score <- c(2, NaN)
  expect_identical(left_join_events(left, right, common_columns = "left_fill")$score, c(2, 1))
  left$score <- factor(c("left", NA))
  right$score <- factor(c(NA, "right"))
  expect_identical(as.character(left_join_events(left, right, common_columns = "left_fill")$score),
    c("left", "right"))
  left$score <- c(1L, NA_integer_)
  right$score <- c("right", "fill")
  expect_error(left_join_events(left, right, common_columns = "left_fill"), "combine|type")
  expect_identical(left_join_events(left, right, common_columns = "left")$score, left$score)
  expect_identical(left_join_events(left, right, common_columns = "right")$score, right$score)
})

test_that("explicit policies override effect-description compatibility handling", {
  left <- data.table::data.table(chr = "1", pos = 1:2, ALT = "T", transcript = "TX",
    effect_description = c("left", NA))
  right <- data.table::copy(left)
  right$effect_description <- c("", "right")
  expected <- list(left = c("left", NA), right = c("", "right"),
    left_fill = c("left", "right"), right_fill = c("", "right"))
  for (policy in names(expected)) {
    out <- left_join_events(left, right, common_columns_schema = c(effect_description = policy))
    expect_identical(out$effect_description, expected[[policy]])
    expect_identical(names(out), names(left))
  }
})

test_that("invalid common-column policies and suffix collisions error", {
  left <- data.table::data.table(chr = "1", pos = 1L, ALT = "T", transcript = "TX", score = 1L)
  right <- data.table::copy(left)
  expect_error(left_join_events(left, right, common_columns = "unknown"), "arg")
  for (schema in list(c(score = "unknown"), "left", c(score = "left", score = "right"),
      c(score = NA_character_), list(score = c("left", "right")), list(score = 1))) {
    expect_error(left_join_events(left, right, common_columns_schema = schema), "common_columns_schema")
  }
  for (suffix_name in c("score___x", "score___y")) {
    left[[suffix_name]] <- "existing"
    expect_error(left_join_events(left, right), "collide")
    left[[suffix_name]] <- NULL
  }
})