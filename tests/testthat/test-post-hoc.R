heme_post_hoc_exports <- function() {
  directory <- tempfile()
  dir.create(directory)
  pmkb <- data.table::data.table(gene = c("KIT", "TET2", "BRAF", "BRAF", "BRAF", "RUNX1", "RUNX1"),
    variant = c("KIT any mutation", "TET2 any mutation", "BRAF category one", "BRAF category two", "BRAF category one", "RUNX1 any mutation", "fusion"),
    tier = c(1L, 2L, 1L, 2L, 1L, 2L, 1L),
    interpretations = c("KIT comments", "TET2 comments", "BRAF one", "BRAF two", "BRAF one", "RUNX1 mutation", "RUNX1 fusion"),
    citations = c("KIT reference one

KIT reference two", "TET2 references", "old citation", "two citation", "last citation", NA, "fusion references"))
  local <- data.table::data.table(variants = c("KIT, c.1588G>A, p.V530I", "KIT, c.1588G>A, p.V530I", "TET2, c.5103G>A, p.M1701I", "RB1, c.45_53delTGCCGCCGC, p.A16_A18del", NA),
    tier = c(3L, 1L, 3L, 3L, 1L),
    interpretations = c("KIT local comments", "wrong duplicate", NA, "deletion comments", "must not match missing key"),
    citations = c("local reference one

local reference two", "wrong duplicate", NA, NA, "wrong"))
  data.table::fwrite(pmkb, file.path(directory, "heme_pmkbdb_July28_2026.csv"), na = "NA")
  data.table::fwrite(local, file.path(directory, "heme_variantspecificcomment_history_July28_2026.csv"), na = "NA")
  directory
}

test_that("PMKB winners preserve event identity and Comments-before-References ordering", {
  directory <- heme_post_hoc_exports()
  on.exit(unlink(directory, recursive = TRUE))
  input <- data.table::data.table(id = c("a", "b", "c", "d", "e"), gene = c("KIT", "BRAF", "KIT", "UNKNOWN", NA),
    variant_c = c("c.1A>G", "c.1A>G", "c.2A>G", NA, NA), Variant = c("p.V530I", "p.V600E", "p.V530I", NA, NA),
    sample = c("S1", "S1", "S2", "S2", "S2"), Tier = 9L,
    variant_summary = "existing summary", effect_description = "existing effect")
  before <- data.table::copy(input)
  result <- post_hoc_myeloseqer(input, directory)
  expect_identical(input, before)
  expect_identical(result$id, input$id)
  expect_identical(result$sample, input$sample)
  expect_identical(result$Tier, c(1L, 1L, 1L, 3L, 3L))
  expect_identical(result$variant_c, input$variant_c)
  expect_identical(result$variant_summary, c("Comments: KIT comments

References: KIT reference one

KIT reference two",
    "Comments: BRAF one

References: old citation",
    "Comments: KIT comments

References: KIT reference one

KIT reference two", "existing summary", "existing summary"))
  expect_identical(result$effect_description, input$effect_description)
})

test_that("exact local overrides normalize protein notation and clear missing narratives", {
  directory <- heme_post_hoc_exports()
  on.exit(unlink(directory, recursive = TRUE))
  input <- data.frame(gene = c("KIT", "KIT", "KIT", "TET2", "RB1", "KIT"),
    variant_c = c("c.1588G>A", "c.1588G>A", "c.1588G>A", "c.5103G>A", "c.45_53delTGCCGCCGC", "c.1588G>T"),
    Variant = c("p.V530I", "p.Val530Ile", "p.(Val530Ile)", "p.Met1701Ile", "p.Ala16_Ala18del", "p.V530I"),
    effect_description = "preserved")
  result <- post_hoc_myeloseqer(input, directory)
  expect_identical(result$Tier, c(3L, 3L, 3L, 3L, 3L, 1L))
  expect_identical(result$variant_summary[1:3], rep("Comments: KIT local comments

References: local reference one

local reference two", 3L))
  expect_true(is.na(result$variant_summary[4]))
  expect_identical(result$variant_summary[5], "Comments: deletion comments")
  expect_identical(result$Variant, paste(input$Variant, input$variant_c, sep = " / "))
  expect_identical(result$effect_description, input$effect_description)
  custom <- input
  names(custom)[names(custom) == "variant_c"] <- "Coding"
  names(custom)[names(custom) == "Variant"] <- "Protein"
  expect_identical(post_hoc_myeloseqer(custom, directory, "Coding", "Protein")$Tier, result$Tier)
})

test_that("missing HGVS, multi-gene events and fusions use only their eligible gene layer", {
  directory <- heme_post_hoc_exports()
  on.exit(unlink(directory, recursive = TRUE))
  missing <- data.frame(gene = c("KIT", "TET2"), Variant = c("p.V530I", "p.M1701I"))
  expect_identical(post_hoc_myeloseqer(missing, directory)$Tier, c(1L, 2L))
  missing$variant_c <- NA_character_
  expect_identical(post_hoc_myeloseqer(missing, directory)$Tier, c(1L, 2L))
  missing$variant_c <- c("c.1588G>A", "c.5103G>A")
  missing$Variant <- NA_character_
  expect_identical(post_hoc_myeloseqer(missing, directory)$Tier, c(1L, 2L))
  multiple <- post_hoc_myeloseqer(data.frame(gene = "TET2,TET2-AS1", variant_c = "c.5103G>A", Variant = "p.M1701I"), directory)
  expect_identical(multiple$gene, "TET2,TET2-AS1")
  expect_identical(multiple$Tier, 3L)
  fusion <- post_hoc_myeloseqer(data.frame(gene = "original", fusion_genes = "RUNX1(5) - RUNX1T1(2)", type = "FUSION"), directory)
  expect_identical(fusion$Tier, 1L)
  expect_identical(fusion$variant_summary, c("Comments: RUNX1 fusion

References: fusion references"))
  expect_identical(fusion$fusion_genes, "RUNX1(5) - RUNX1T1(2)")
  no_fusion_candidate <- post_hoc_myeloseqer(data.frame(gene = "KIT", type = "fusion", variant_c = "c.1588G>A", Variant = "p.V530I"), directory)
  expect_identical(no_fusion_candidate$Tier, 3L)
})

test_that("heme post hoc annotations reach written direct-event JSON including nulls and empty input", {
  directory <- heme_post_hoc_exports()
  on.exit(unlink(directory, recursive = TRUE))
  hook <- function(events) post_hoc_myeloseqer(events, directory)
  input <- data.frame(chr = "1", pos = c(100L, 200L, 300L), REF = "G", ALT = "A",
    Genes = c("KIT", "TET2", "UNKNOWN"), Coding = c("c.1588G>A", "c.5103G>A", NA),
    AA = c("p.Val530Ile", "p.Met1701Ile", NA), effect_description = "preserved")
  path <- file.path(directory, "events.json")
  schema <- c(Genes = "gene", Coding = "variant_c", AA = "Variant")
  json <- create_filtered_events_direct(input, schema = schema, out_file = path, post_hoc_modification = hook)
  records <- jsonlite::fromJSON(json, simplifyVector = FALSE)
  expect_identical(jsonlite::fromJSON(path, simplifyVector = FALSE), records)
  expect_equal(records[[1]]$Tier, 3)
  expect_identical(records[[1]]$Variant, "p.Val530Ile / c.1588G>A")
  expect_identical(records[[1]]$variant_summary, "Comments: KIT local comments

References: local reference one

local reference two")
  expect_equal(records[[2]]$Tier, 3)
  expect_null(records[[2]]$variant_summary)
  expect_equal(records[[3]]$Tier, 3)
  expect_identical(records[[1]]$effect_description, "preserved")
  table <- create_filtered_events_direct(input, schema = schema, return_table = TRUE, post_hoc_modification = hook)
  expect_identical(table$Tier, c(3L, 3L, 3L))
  expect_identical(as.character(create_filtered_events_direct(input[FALSE, ], schema = schema, post_hoc_modification = hook)), "[]")
  empty <- post_hoc_myeloseqer(data.frame(gene = character()), directory)
  expect_identical(empty$Tier, integer())
  expect_identical(empty$variant_summary, character())
})

test_that("Variant displays both HGVS changes or the single available change", {
  directory <- heme_post_hoc_exports()
  on.exit(unlink(directory, recursive = TRUE))
  input <- data.frame(gene = "UNKNOWN",
    Variant = c("p.Cys1263Tyr", "p.Cys1263Tyr", NA, "", "NA", NA, "1:10-10 G>A"),
    variant_c = c("c.3788G>A", NA, "c.3788G>A", "c.3788G>A", "c.3788G>A", NA, "c.3788G>A"))
  result <- post_hoc_myeloseqer(input, directory)
  expect_identical(result$Variant, c("p.Cys1263Tyr / c.3788G>A", "p.Cys1263Tyr",
    rep("c.3788G>A", 3), NA_character_, "c.3788G>A"))
  expect_identical(result$variant_c, input$variant_c)
  expect_identical(post_hoc_myeloseqer(data.frame(gene = "UNKNOWN", Variant = "p.Cys1263Tyr"), directory)$Variant,
    "p.Cys1263Tyr")
  expect_identical(post_hoc_myeloseqer(data.frame(gene = "UNKNOWN", variant_c = "c.3788G>A"), directory)$Variant,
    "c.3788G>A")
  expect_identical(post_hoc_myeloseqer(data.frame(gene = "UNKNOWN", Variant = "1:10-10 G>A"), directory)$Variant,
    "1:10-10 G>A")
})
