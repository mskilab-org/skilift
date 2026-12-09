test_that("retier traces use VCF anchor keys without changing event JSON", {
  root <- tempfile()
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  pair <- "S1"
  dir.create(file.path(root, pair))
  jsonlite::write_json(list(list(pair = pair)), file.path(root, "datafiles.json"), auto_unbox = TRUE)
  events <- list(
    list(gene = "G", variant_c = "c.1G>T", Variant = "p.Val1Phe / c.1G>T",
      Variant_g = "chr3:10-10 G>T", type = "SNV", Tier = 3),
    list(gene = "G", variant_c = "c.2del", Variant = "p.Val2fs / c.2del",
      Variant_g = "3:20-22 CAA>C", type = "DEL", Tier = 3),
    list(gene = "G", variant_c = "c.3ins", Variant = "p.Val3fs / c.3ins",
      Variant_g = "3:30-30 C>CAA", type = "INS", Tier = 3))
  path <- file.path(root, pair, "filtered.events.json")
  jsonlite::write_json(events, path, auto_unbox = TRUE)
  before <- tools::md5sum(path)
  history <- file.path(root, "history.csv")
  data.table::fwrite(data.frame(genes = "G", variants = c("G, c.1G>T, p.V1F",
    "G, c.2del, p.V2fs", "G, c.3ins, p.V3fs"), tier = 1, user = "u",
    runid = "r", sample = "old"), history)
  args <- c("--cohort-dir", root, "--retier_csv", history, "--cores", "1")
  counts <- run_retier_trace_main(args)
  out <- readRDS(file.path(root, pair, "retier_trace", paste0("retier_trace_", pair, ".rds")))
  keys <- c("chr3 10 G T", "3 20 CAA C", "3 30 C CAA")
  expect_identical(out$matched_raw$onco_vkey, keys)
  expect_identical(out$agg_by_user_tier$onco_vkey, keys)
  expect_identical(out$agg_by_tier$onco_vkey, keys)
  expect_true(all(out$agg_by_tier$onco_vkey_kind == "vcf_coord"))
  expect_equal(counts$exact, 3)
  expect_identical(tools::md5sum(path), before)
  events[[1]]$Variant_g <- "3:10 G>T"
  jsonlite::write_json(events, path, auto_unbox = TRUE)
  expect_error(run_retier_trace_main(args), "Small variant lacks coordinate/allele identity")
})

test_that("fusion trace compatibility preserves truth, navigation, counts, and repeated exports", {
  root <- tempfile(); dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  pair <- "S1"; dir.create(file.path(root, pair))
  jsonlite::write_json(list(list(pair = pair)), file.path(root, "datafiles.json"), auto_unbox = TRUE)
  events <- list(
    list(gene = "G", variant_c = "c.1G>T", Variant = "p.Val1Phe / c.1G>T",
      Variant_g = "3:10-10 G>T", type = "SNV", Tier = 3),
    list(gene = "BCR(13)::ABL1(2)", fusion_genes = "BCR(13)::ABL1(2)",
      Variant_g = "22:23631808, 9:133729451", Variant = "22:23631808, 9:133729451",
      fusion_gene_coords = "22:23631558-23632058,9:133729201-133729701",
      Genome_Location = "22:23631558-23632058,9:133729201-133729701", type = "FUSION", vartype = "fusion", Tier = 1),
    list(gene = "BCR(14)::ABL1(2)", fusion_genes = "BCR(14)::ABL1(2)",
      Variant_g = "22:23632600, 9:133729451", Variant = "22:23632600, 9:133729451",
      fusion_gene_coords = "22:23632350-23632850,9:133729201-133729701",
      Genome_Location = "22:23632350-23632850,9:133729201-133729701", type = "FUSION", vartype = "fusion", Tier = 1))
  path <- file.path(root, pair, "filtered.events.json")
  jsonlite::write_json(events, path, auto_unbox = TRUE)
  events <- jsonlite::fromJSON(path, simplifyVector = FALSE)
  history <- file.path(root, "history.csv")
  data.table::fwrite(data.frame(genes = c("G", "BCR(13)::ABL1(2)", "BCR(14)::ABL1(2)", "BCR(14)::ABL1(2)"),
    variants = c("G, c.1G>T, p.V1F", NA, NA, NA), tier = c(3, 1, 1, 2),
    user = c("u", "a", "a", "b"), runid = "r", sample = "old"), history, na = "NA")
  args <- c("--cohort-dir", root, "--retier_csv", history, "--cores", "1")
  counts <- run_retier_trace_main(args)
  records <- jsonlite::fromJSON(path, simplifyVector = FALSE)
  expect_identical(records[[1]], events[[1]])
  for (i in 2:3) {
    expect_identical(records[[i]]$retier_original_Variant_g, events[[i]]$Variant_g)
    expect_identical(records[[i]]$retier_original_Variant, events[[i]]$Variant)
    for (field in c("gene", "fusion_genes", "fusion_gene_coords", "Genome_Location", "type", "vartype", "Tier"))
      expect_identical(records[[i]][[field]], events[[i]][[field]])
    expect_match(records[[i]]$Variant_g, "^[0-9]+:[0-9]+-[0-9]+ FUSION>[0-9a-f]+$")
    expect_identical(records[[i]]$Variant, events[[i]]$Variant_g)
  }
  trace <- file.path(root, pair, "retier_trace", paste0("retier_trace_", pair, ".rds"))
  out <- readRDS(trace)
  expect_true(all(out$agg_by_tier$onco_vkey_kind == "vcf_coord"))
  expect_true(all(nzchar(out$agg_by_tier$hgvsc)))
  expect_identical(out$agg_by_tier$hgvsc[out$agg_by_tier$gene != "G"],
    c(events[[2]]$Variant_g, rep(events[[3]]$Variant_g, 2)))
  expect_identical(out$matched_raw$onco_vkey_kind, c("vcf_coord", rep("fusion_exon_key", 3)))
  expect_identical(out$agg_by_tier$retier_original_onco_vkey_kind, c("vcf_coord", rep("fusion_exon_key", 3)))
  expect_equal(counts$history_rows, 4)
  expect_equal(sum(out$agg_by_tier$freq), 4)
  before <- readBin(path, "raw", n = file.info(path)$size)
  expect_equal(run_retier_trace_main(args), counts)
  expect_identical(readBin(path, "raw", n = file.info(path)$size), before)
  expect_equal(readRDS(trace), out)
})
