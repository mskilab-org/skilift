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
