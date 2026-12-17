test_that("lift_expression places a case within its tumor type and the cohort", {
  root <- tempfile("expr"); dir.create(root)
  pairs <- paste0("P", 1:6)
  star <- function(i) { f <- file.path(root, paste0("rna", i, ".tsv"))
    data.table::fwrite(data.table::data.table(gene_name = c("N_unmapped", "AAA", "BBB", "LNC"), gene_type = c("", "protein_coding", "protein_coding", "lncRNA"),
      tpm_unstranded = c(NA, 2^i - 1, 7, 100)), f, sep = "\t"); f }
  rppa <- function(i) { f <- file.path(root, paste0("rppa", i, ".tsv"))
    data.table::fwrite(data.table::data.table(peptide_target = c("AKT_pS473", "AAA", "ODD"), protein_expression = c(i / 10, -i, 0)), f, sep = "\t"); f }
  cohort <- data.table::data.table(pair = pairs, tumor_type = rep(c("X", "Y"), each = 3),
    expression = vapply(1:6, star, ""), rppa = c(vapply(1:5, rppa, ""), NA))
  for (p in pairs) dir.create(file.path(root, p))
  jsonlite::write_json(data.frame(gene = c("BBB", "AAA", NA)), file.path(root, "P3", "filtered.events.json"))
  out <- file.path(root, "out")
  suppressMessages(lift_expression(cohort, root, gene_list = "AAA", out_dir = out,
    protein_genes = data.frame(peptide_target = c("AKT_pS473", "ODD"), gene_name = c("AKT1/AKT2", "<poly(ADP-ribose)>"))))

  rows <- jsonlite::fromJSON(file.path(out, "P3", "expression.json"))$rows
  rna <- rows[rows$type == "RNA", ]
  expect_equal(rna$name, "AAA")
  expect_equal(c(rna$value, rna$median, rna$pct_type, rna$pct_all), c(3, 2, 67, 33))
  expect_equal(rna$z, 0.7)
  akt <- rows[rows$name == "AKT_pS473", ]
  expect_equal(akt$genes[[1]], c("AKT1", "AKT2"))
  expect_equal(akt$key, "AKT1")
  expect_equal(rows$key[rows$name == "ODD"], "ODD")
  expect_length(rows$genes[rows$name == "ODD"][[1]], 0)

  extra <- jsonlite::fromJSON(file.path(out, "P3", "expression_events.json"))$rows
  expect_equal(extra$name, "BBB")
  expect_false(file.exists(file.path(out, "P1", "expression_events.json")))

  plot <- jsonlite::fromJSON(file.path(out, "expression", "AAA.json"), simplifyVector = FALSE)
  expect_equal(vapply(plot$measures, `[[`, "", "type"), c("RNA", "Protein"))
  expect_equal(unlist(plot$measures[[1]]$groups[[2]]$values), c(4, 5, 6))
  expect_false(file.exists(file.path(out, "P6", "expression.json")) && any(jsonlite::fromJSON(file.path(out, "P6", "expression.json"))$rows$type == "Protein"))
})
