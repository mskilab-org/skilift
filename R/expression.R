#' @title Lift RNA and protein expression
#' @description
#' Places each case's RNA and protein levels within its tumor type and within the
#' whole cohort. Needs the full cohort at once, because every value is reported
#' relative to the other cases.
#'
#' Three kinds of files are written under `out_dir`:
#' * `<pair>/expression.json`: rows for the genes in `gene_list` and every protein.
#' * `<pair>/expression_events.json`: rows for the case's other genes that have an
#'   event. Kept apart because the list itself says which genes are altered.
#' * `expression/<key>.json`: the cohort distribution behind each row, by tumor
#'   type, for plotting. Rows name their file in `key`.
#'
#' Each row has `genes`, `name`, `type` (RNA or Protein), `value`, `median` (of the
#' tumor type), `z` (robust: distance from that median in scaled MADs), `pct_type`
#' and `pct_all` (percent of cases with a lower value).
#'
#' @param cohort Cohort object, or a table, with columns `pair`, `tumor_type`,
#'   `expression` (GDC STAR gene counts) and `rppa` (GDC RPPA table).
#' @param output_data_dir Directory holding one sub-directory of events per case.
#' @param gene_list Gene symbols reported for every case.
#' @param out_dir Where to write. Defaults to `output_data_dir`.
#' @param protein_genes Optional table with `peptide_target` and `gene_name`, the
#'   genes separated by spaces, commas, semicolons or slashes. Proteins not in it
#'   are matched to a gene of the same name, or else listed under their own name.
#' @param events_filename Per-case events file name.
#' @param min_mad Smallest spread used for `z`, so that nearly constant genes do
#'   not produce extreme scores.
#' @param gzip Write gzipped content, for hosting with Content-Encoding gzip.
#' @param cores Number of cores.
#' @return `out_dir`, invisibly.
#' @export
lift_expression <- function(
    cohort,
    output_data_dir,
    gene_list,
    out_dir = output_data_dir,
    protein_genes = NULL,
    events_filename = "filtered.events.json",
    min_mad = 0.3,
    gzip = FALSE,
    cores = 1) {
  inputs <- data.table::as.data.table(if (inherits(cohort, "Cohort")) cohort$inputs else cohort)
  needed <- c("pair", "tumor_type", "expression", "rppa")
  if (length(absent <- setdiff(needed, names(inputs)))) stop("Missing columns: ", paste(absent, collapse = ", "))
  inputs <- inputs[!is.na(tumor_type) & !duplicated(pair)]

  rna <- read_expression_matrix(inputs, "expression", read_star_counts, cores)
  protein <- read_expression_matrix(inputs, "rppa", read_rppa, cores)
  if (is.null(rna) && is.null(protein)) stop("No readable expression or rppa files")

  event_genes <- parallel::mclapply(stats::setNames(inputs$pair, inputs$pair), function(pair) {
    path <- file.path(output_data_dir, pair, events_filename)
    if (!file.exists(path)) return(character())
    genes <- tryCatch(jsonlite::fromJSON(path)$gene, error = function(e) NULL)
    setdiff(unique(trimws(unlist(strsplit(as.character(genes), "[,;/: ]+")))), c("", NA))
  }, mc.cores = cores)

  measures <- list()
  if (!is.null(rna)) {
    rna <- rna[rownames(rna) %in% c(gene_list, unlist(event_genes)), , drop = FALSE]
    measures$RNA <- list(values = rna, genes = as.list(rownames(rna)))
  }
  if (!is.null(protein)) {
    measures$Protein <- list(values = protein, genes = match_protein_genes(rownames(protein), protein_genes, rownames(rna)))
  }
  types <- stats::setNames(inputs$tumor_type, inputs$pair)
  measures <- lapply(measures, function(m) c(m, summarise_expression(m$values, types[colnames(m$values)], min_mad)))

  write_out <- function(object, ...) {
    path <- file.path(out_dir, ...)
    dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
    con <- if (gzip) gzfile(path, "w") else file(path, "w")
    on.exit(close(con))
    writeLines(jsonlite::toJSON(object, auto_unbox = TRUE, digits = 3, na = "null"), con)
  }
  row_keys <- function(m) vapply(seq_along(m$genes), function(i) c(m$genes[[i]], rownames(m$values)[i])[1], "")

  case_rows <- function(pair, kind, keep) {
    m <- measures[[kind]]
    col <- match(pair, colnames(m$values))
    if (is.null(m) || is.na(col)) return(NULL)
    rows <- which(is.finite(m$values[, col]) & keep(rownames(m$values)))
    keys <- row_keys(m)
    tumor <- types[[pair]]
    lapply(rows, function(i) list(
      genes = I(m$genes[[i]]), name = rownames(m$values)[i], type = kind, key = keys[i],
      value = round(m$values[i, col], 2), median = round(m$median[i, tumor], 2), z = round(m$z[i, col], 1),
      pct_type = round(m$pct_type[i, col]), pct_all = round(m$pct_all[i, col])))
  }
  done <- parallel::mclapply(inputs$pair, function(pair) {
    rows <- c(case_rows(pair, "RNA", function(g) g %in% gene_list), case_rows(pair, "Protein", function(g) TRUE))
    if (!length(rows)) return(0L)
    head <- list(version = 1L, tumor_type = types[[pair]])
    write_out(c(head, list(rows = unname(rows))), pair, "expression.json")
    extra <- case_rows(pair, "RNA", function(g) g %in% setdiff(event_genes[[pair]], gene_list))
    if (length(extra)) write_out(c(head, list(rows = unname(extra))), pair, "expression_events.json")
    length(rows) + length(extra)
  }, mc.cores = cores)

  all_keys <- lapply(measures, row_keys)
  plots <- parallel::mclapply(unique(unlist(all_keys)), function(key) {
    sets <- unlist(lapply(names(measures), function(kind) {
      m <- measures[[kind]]
      lapply(which(all_keys[[kind]] == key), function(i) list(
        type = kind, name = rownames(m$values)[i], groups = expression_groups(m$values[i, ], types[colnames(m$values)])))
    }), recursive = FALSE)
    write_out(list(version = 1L, key = key, measures = sets), "expression", paste0(key, ".json"))
    TRUE
  }, mc.cores = cores)

  failed <- sum(vapply(c(done, plots), inherits, NA, "try-error"))
  if (failed) stop(failed, " files could not be written")
  message("Wrote ", sum(unlist(done) > 0), " cases and ", length(plots), " plot files")
  invisible(out_dir)
}

read_star_counts <- function(path) {
  x <- data.table::fread(path, select = c("gene_name", "gene_type", "tpm_unstranded"))
  x <- x[gene_type == "protein_coding"][order(-tpm_unstranded)][!duplicated(gene_name)]
  stats::setNames(log2(x$tpm_unstranded + 1), x$gene_name)
}

read_rppa <- function(path) {
  x <- data.table::fread(path, select = c("peptide_target", "protein_expression"))
  x <- x[is.finite(protein_expression), .(value = mean(protein_expression)), by = peptide_target]
  stats::setNames(x$value, x$peptide_target)
}

# One row per feature and one column per case. Cases without a readable file are left out.
read_expression_matrix <- function(inputs, column, reader, cores = 1) {
  use <- which(!is.na(inputs[[column]]) & file.exists(as.character(inputs[[column]])))
  if (!length(use)) return(NULL)
  values <- parallel::mclapply(inputs[[column]][use], function(path) tryCatch(reader(path), error = function(e) NULL), mc.cores = cores)
  ok <- lengths(values) > 0
  if (any(!ok)) warning(sum(!ok), " unreadable ", column, " files were skipped")
  features <- sort(unique(unlist(lapply(values[ok], names))))
  out <- vapply(values[ok], function(v) unname(v[features]), numeric(length(features)))
  matrix(out, nrow = length(features), dimnames = list(features, inputs$pair[use][ok]))
}

match_protein_genes <- function(proteins, annotation = NULL, symbols = character()) {
  lapply(proteins, function(p) {
    genes <- if (!is.null(annotation)) annotation$gene_name[match(p, annotation$peptide_target)] else NA
    genes <- unlist(strsplit(as.character(genes), "[,;/ ]+"))
    genes <- grep("^[A-Za-z0-9.-]+$", genes[!is.na(genes)], value = TRUE)  # some targets are not genes
    if (length(genes)) genes else intersect(toupper(p), symbols)
  })
}

summarise_expression <- function(values, types, min_mad) {
  below <- function(m) {
    n <- rowSums(is.finite(m))
    100 * (t(apply(m, 1, rank, ties.method = "min", na.last = "keep")) - 1) / n
  }
  groups <- split(seq_along(types), types)
  z <- pct_type <- matrix(NA_real_, nrow(values), ncol(values), dimnames = dimnames(values))
  med <- matrix(NA_real_, nrow(values), length(groups), dimnames = list(rownames(values), names(groups)))
  for (g in names(groups)) {
    idx <- groups[[g]]
    m <- values[, idx, drop = FALSE]
    med[, g] <- apply(m, 1, stats::median, na.rm = TRUE)
    spread <- pmax(apply(m, 1, stats::mad, na.rm = TRUE), min_mad)
    z[, idx] <- (m - med[, g]) / spread
    if (length(idx) > 1) pct_type[, idx] <- below(m)
  }
  list(median = med, z = z, pct_type = pct_type, pct_all = if (ncol(values) > 1) below(values) else pct_type)
}

expression_groups <- function(values, types) {
  keep <- is.finite(values)
  lapply(unname(split(data.frame(v = values[keep], t = types[keep]), types[keep])), function(d) list(
    tumor_type = d$t[1], n = nrow(d),
    quantiles = round(as.numeric(stats::quantile(d$v, c(.05, .25, .5, .75, .95))), 2),
    values = I(sort(round(d$v, 2)))))
}
