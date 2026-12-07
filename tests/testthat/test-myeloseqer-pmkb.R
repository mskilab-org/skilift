test_that("PMKB categories choose specificity, then tier, without duplicating events", {
  directory <- tempfile()
  dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  categories <- c("BRAF any mutation", "BRAF codon(s) 600 any", "BRAF V600E", "BRAF V600E",
    "CALR exon(s) 9 frameshift", "FLT3 exon(s) 14-23 any mutation",
    "CSF3R any nonsense", "CSF3R any frameshift", "KRAS codon(s) 12, 13, 61 any",
    "BCR - ABL1 fusion", "fusion", NA, "unknown category",
    "SF3B1 exon(s) 13-16 missense", "PTPN11 codon(s) 61 missense")
  pmkb <- data.frame(gene = c(rep("BRAF", 4), "CALR", "FLT3", "CSF3R", "CSF3R", "KRAS",
    "BCR", "RUNX1", "TP53", "RB1", "SF3B1", "PTPN11"), variant = categories,
    tier = c(1L, 2L, 3L, 2L, rep(1L, 5), 2L, 1L, 2L, 3L, 1L, 2L),
    interpretations = paste0("rule", seq_along(categories)), citations = "reference")
  data.table::fwrite(pmkb, file.path(directory, "heme_pmkbdb_July28_2026.csv"), na = "NA")
  data.table::fwrite(data.frame(variants = "BRAF, c.1799T>A, p.V600E", tier = 3L,
    interpretations = NA_character_, citations = NA_character_),
    file.path(directory, "heme_variantspecificcomment_history_July28_2026.csv"), na = "NA")
  input <- data.frame(gene = c(rep("BRAF", 4), "CALR", "CALR", "CALR", "FLT3", "FLT3", "FLT3",
    "CSF3R", "CSF3R", "CSF3R", "KRAS", "KRAS", "KRAS", "BCR", "BCR", "RUNX1", "TP53", "RB1", "SF3B1", "SF3B1", "PTPN11", "PTPN11"),
    Variant = c("p.Lys55Thr", "p.Val600Asp", "p.Val600Glu", NA, rep("p.Lys385fs", 3), rep(NA, 3),
      "p.Q1*", "p.Q1fs", "p.Q1L", "p.Gly13Asp", "p.Gly61Val", "p.Gly14Val", rep(NA, 5), "p.K1L", "p.K1fs", "p.Q61L", "p.Q61*"),
    exon_rank = c(rep(NA, 4), "9/9", "9/9", NA, "14/24", "23/24", "24/24", rep(NA, 11), "13/16", "16/16", NA, NA),
    vartype = c(rep("missense", 4), "frameshift_variant", "missense", "frameshift_variant", rep("missense", 3),
      "stop_gained", "Frame_Shift_Del", "missense", rep("missense", 3), rep("fusion", 3), "missense", "missense", "missense", "frameshift", "missense", "nonsense"),
    fusion_genes = c(rep(NA, 16), "ABL1::BCR", "BCR - OTHER", "OTHER(2) - RUNX1(5)", rep(NA, 6)),
    Tier = 9L, variant_summary = "existing", effect_description = "preserved")
  before <- input
  result <- post_hoc_myeloseqer(input, directory)
  expect_identical(input, before)
  expect_identical(result$gene, input$gene)
  expect_identical(result$Tier, c(1L, 2L, 2L, 1L, 1L, 3L, 3L, 1L, 1L, 3L,
    1L, 1L, 3L, 1L, 1L, 3L, 2L, 3L, 1L, 2L, 3L, 1L, 3L, 2L, 3L))
  expect_identical(result$variant_summary[1:3], paste0("Comments: rule", c(1, 2, 4), "\n\nReferences: reference"))
  expect_identical(result$effect_description, input$effect_description)
  input$variant_c <- NA_character_
  input$variant_c[3] <- "c.1799T>A"
  local <- post_hoc_myeloseqer(input, directory)
  expect_identical(local$Tier[3], 3L)
  expect_true(is.na(local$variant_summary[3]))
  explicit <- data.frame(gene = "KRAS", Variant = "p.Gly14Val", Protein_position = "13/189")
  expect_identical(post_hoc_myeloseqer(explicit, directory)$Tier, 1L)
})
