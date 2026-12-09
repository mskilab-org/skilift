#' Export MyeloSeq retiering history
#'
#' @param args Command-line arguments. Supports --cohort-dir, --sample, --retier_csv,
#'   --cores, --trace_dir, legacy --builddir, and --source-dir.
#' @return Invisibly, per-sample trace counts. Cohort mode writes trace artifacts
#'   and reversible fusion event identities for the current gOS history importer.
#' @export
run_retier_trace_main <- function(args = commandArgs(trailingOnly = TRUE)) {
  source_indices <- integer()
  source_option <- which(args == "--source-dir")
  if (length(source_option)) {
    if (length(source_option) != 1L || source_option == length(args))
      stop("--source-dir requires a single checkout path")
    pkgload::load_all(args[source_option + 1L], quiet = TRUE)
    source_indices <- c(source_option, source_option + 1L)
  }
suppressPackageStartupMessages(library(optparse))

repo_root <- system.file("retier", package = "Skilift")

option_list <- list(
  make_option(c("-b", "--builddir"),
    type    = "character",
    help    = "Legacy GOS builddirs (comma-separated); alternative to --cohort-dir"
  ),
  make_option("--cohort-dir", dest = "cohort_dir", type = "character",
    help = "Skilift cohort directory containing datafiles.json and <sample>/filtered.events.json"),
  make_option("--sample", type = "character",
    help = "Process only this sample in --cohort-dir mode"),
  make_option("--retier_csv",
    type    = "character",
    default = "/gpfs/data/molecpathlab-research/data_transfer/heme_app_exports/heme_variant_tiering_history_July28_2026.csv",
    help    = "MyeloSeq retier-history CSV [default: %default]"
  ),
  make_option("--helpers",
    type    = "character",
    default = file.path(repo_root, "base_helpers.R"),
    help    = "Path to base_helpers.R (provides funse$stringkey / funse$forcbind) [default: %default]"
  ),
  make_option("--pipeline_src",
    type    = "character",
    default = file.path(repo_root, "mys_curate_lib.R"),
    help    = "Path to lib/mys_curate_lib.R, used only to extract the retier loader, predicates, and trace builder [default: %default]"
  ),
  make_option("--trace_dir",
    type    = "character",
    default = NULL,
    help    = paste(
      "Optional ADDITIONAL flat cohort-wide output dir. Per-sample copies",
      "are always written to <processed_data_dir>/retier_trace/ (resolved",
      "via <builddir>/data.rds workingdir) and",
      "<builddir>/data/<pair>/retier_trace/ [default: none]"
    )
  ),
  make_option("--cores",
    type    = "integer",
    default = 4L,
    help    = "Parallel cores across pairs [default: %default]"
  )
)

opt <- parse_args(OptionParser(
  option_list = option_list,
  usage = "%prog (--builddir <paths> | --cohort-dir <path>) [--sample <id>] [options]"
), args = args[!seq_along(args) %in% source_indices])

has_builddir <- !is.null(opt$builddir) && nzchar(opt$builddir)
has_cohort <- !is.null(opt$cohort_dir) && nzchar(opt$cohort_dir)
if (has_builddir == has_cohort) stop("Specify exactly one of --builddir or --cohort-dir", call. = FALSE)
if (!is.null(opt$sample) && !has_cohort) stop("--sample requires --cohort-dir", call. = FALSE)
if (opt$cores < 1L) stop("--cores must be positive", call. = FALSE)
builddirs <- if (has_builddir) trimws(strsplit(opt$builddir, ",")[[1]]) else character()


# ═══════════════════════════════════════════════════════════════════
# SETUP — helpers + extracted functions from lib/mys_curate_lib.R
# ═══════════════════════════════════════════════════════════════════

suppressPackageStartupMessages({
  library(data.table)
  library(stringr)
})

`%||%` <- function(a, b) if (is.null(a)) b else a

if (!exists("funse") || !is.environment(funse)) funse <- new.env()
base::sys.source(opt$helpers, envir = funse)

if (!file.exists(opt$pipeline_src)) {
  stop("Cannot find retier helper source at: ", opt$pipeline_src,
       " (pass --pipeline_src explicitly)", call. = FALSE)
}

retier_functions <- c(
  "load_myeloseq_retier", ".retier_codon_pos", ".retier_is_indel",
  ".retier_is_synonymous_p", ".retier_is_frameshift_p", "build_retier_trace"
)
loaded_functions <- character()
for (expr in parse(opt$pipeline_src)) {
  if (is.call(expr) && length(expr) == 3L &&
      identical(expr[[1]], as.name("<-")) && is.symbol(expr[[2]]) &&
      as.character(expr[[2]]) %in% retier_functions &&
      is.call(expr[[3]]) && identical(expr[[3]][[1]], as.name("function"))) {
    eval(expr, envir = environment())
    loaded_functions <- c(loaded_functions, as.character(expr[[2]]))
  }
}
missing_functions <- setdiff(retier_functions, loaded_functions)
if (length(missing_functions)) {
  stop("Missing retier helper functions in ", opt$pipeline_src, ": ",
       paste(missing_functions, collapse = ", "), call. = FALSE)
}


# ═══════════════════════════════════════════════════════════════════
# Load retier-history tables (once, shared across all builddirs/pairs)
# ═══════════════════════════════════════════════════════════════════

message("--- Loading MyeloSeq retier-history: ", opt$retier_csv, " ---")
if (!file.exists(opt$retier_csv)) stop("History CSV not found: ", opt$retier_csv)
retier_tables <- load_myeloseq_retier(path = opt$retier_csv)
message(sprintf(
  "SMALL_RAW rows: %d | FUS_RAW rows: %d | SMALL_RETIER keys: %d | FUS_RETIER keys: %d",
  NROW(retier_tables$SMALL_RAW), NROW(retier_tables$FUS_RAW),
  NROW(retier_tables$SMALL_RETIER), NROW(retier_tables$FUS_RETIER)
))

# Write outside build_retier_trace: its empty-result path does not write files.
write_trace <- function(out, pair, dirs) {
  for (dir in unique(dirs[!is.na(dirs) & nzchar(dirs)])) {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    saveRDS(out, file.path(dir, paste0("retier_trace_", pair, ".rds")))
    stems <- c(matched_raw = "retier_matched_raw_", agg_by_user_tier = "retier_agg_user_tier_",
      agg_by_tier = "retier_agg_tier_")
    for (name in names(stems)) data.table::fwrite(out[[name]],
      file.path(dir, paste0(stems[[name]], pair, ".tsv")), sep = "\t")
  }
}

# gOS currently imports only VCF-shaped identities. Keep biological identity in
# audit fields and encode a fusion token, never pretend it is a nucleotide allele.
adapt_fusion_history <- function(out, records, variants, path) {
  changed <- FALSE
  for (i in seq_along(records)) {
    if (variants$vartype[i] != "fusion") next
    record <- records[[i]]
    original_g <- record$retier_original_Variant_g %||% record$Variant_g
    original_p <- record$retier_original_Variant %||% record$Variant
    identity <- paste(variants$vkey[i], original_g, sep = "|")
    token <- paste(sprintf("%02x", as.integer(charToRaw(enc2utf8(identity)))), collapse = "")
    locus <- regmatches(original_g, regexec("^([^:[:space:]]+):([0-9]+)", original_g))[[1L]]
    if (length(locus) != 3L) stop("Fusion lacks a genomic anchor: ", variants$gene[i])
    chromosome <- sub("^chr", "", locus[2L], ignore.case = TRUE)
    anchor <- locus[3L]
    coding <- original_g
    key <- paste(chromosome, anchor, "FUSION", token)
    for (name in c("agg_by_user_tier", "agg_by_tier")) {
      table <- out[[name]]
      rows <- which(table$onco_vkey_kind == "fusion_exon_key" &
        table$onco_vkey == variants$vkey[i] & table$gene == variants$gene[i] &
        table$onco_variant_p == variants$variant.p[i])
      if (!length(rows)) next
      if (!"retier_original_onco_vkey" %in% names(table)) {
        for (field in c("onco_vkey", "onco_vkey_kind", "hgvsc"))
          data.table::set(table, j = paste0("retier_original_", field), value = table[[field]])
      }
      data.table::set(table, i = rows, j = "onco_vkey", value = key)
      data.table::set(table, i = rows, j = "onco_vkey_kind", value = "vcf_coord")
      data.table::set(table, i = rows, j = "hgvsc", value = coding)
    }
    record$retier_original_Variant_g <- original_g
    record$retier_original_Variant <- original_p
    record$retier_fusion_key <- variants$vkey[i]
    record$retier_identity_kind <- "fusion_compatibility_v1"
    record$Variant_g <- paste0(chromosome, ":", anchor, "-", anchor, " FUSION>", token)
    record$Variant <- original_g
    records[[i]] <- record
    changed <- TRUE
  }
  if (changed) jsonlite::write_json(records, path, auto_unbox = TRUE,
    pretty = TRUE, null = "null", na = "null")
  out
}

trace_events <- function(pair, cohort_dir) {
  path <- file.path(cohort_dir, pair, "filtered.events.json")
  records <- jsonlite::fromJSON(path, simplifyVector = FALSE)
  if (!is.list(records) || (!length(records) && !identical(trimws(paste(readLines(path), collapse = "")), "[]")))
    stop("Expected an event array: ", path)
  value <- function(record, name) {
    x <- record[[name]]
    if (name %in% c("Variant_g", "Variant") && !is.null(record[[paste0("retier_original_", name)]]))
      x <- record[[paste0("retier_original_", name)]]
    if (is.null(x)) return(NA_character_)
    if (length(x) != 1L || is.list(x)) stop("Non-scalar event field: ", name)
    as.character(x)
  }
  rows <- lapply(records, function(record) {
    if (!is.list(record)) stop("Invalid event in ", path)
    gene <- value(record, "gene")
    coding <- value(record, "variant_c")
    protein <- sub(" / .*", "", value(record, "Variant"))
    fusion <- any(grepl("fusion", c(value(record, "type"), value(record, "vartype")), ignore.case = TRUE))
    partners <- value(record, "fusion_genes")
    key <- value(record, "Variant_g")
    if (fusion) {
      # Prefer explicit legacy exon identity; otherwise recover it from gene(exon) notation.
      exon <- value(record, "variant.p")
      if (!is.na(exon) && grepl("^Exon ", exon)) {
        key <- paste(partners, exon)
      } else {
        source <- if (!is.na(partners) && grepl("\\(", partners)) partners else gene
        parts <- strsplit(source, "\\s*(?:::| - )\\s*", perl = TRUE)[[1]]
        if (length(parts) == 2L && all(grepl("\\([0-9]+\\)", parts))) {
          genes <- sub("\\(.*", "", parts)
          exons <- sub(".*\\(([0-9]+)\\).*", "\\1", parts)
          partners <- paste(genes, collapse = "::")
          key <- paste0(partners, " Exon ", exons[1], "::Exon ", exons[2])
        } else stop("Fusion lacks ordered gene/exon identity: ", pair, " / ", gene)
      }
    } else {
      locus <- regmatches(key, regexec("^([^:[:space:]]+):([0-9]+)-[0-9]+[[:space:]]+([^>[:space:]]+)>([^[:space:]]+)$", key))[[1L]]
      if (length(locus) != 5L) stop("Small variant lacks coordinate/allele identity: ", pair, " / ", gene)
      key <- paste(locus[2L], locus[3L], locus[4L], locus[5L])
    }
    data.table::data.table(gene = gene, variant.c = coding, variant.p = protein,
      vartype = if (fusion) "fusion" else "SNV", fusion_genes = partners, vkey = key,
      tier = value(record, "Tier"), oncokb_tier_prev = value(record, "oncokb_tier_prev"),
      oncokb_tier_description_prev = value(record, "oncokb_tier_description_prev"),
      myeloseq_tier = NA_character_)
  })
  variants <- data.table::rbindlist(rows)
  n_events <- length(records)
  if (NROW(variants)) {
    # Duplicate exported events must not multiply historical observations.
    variants <- unique(variants)
    small <- variants$vartype != "fusion"
    if (!is.null(retier_tables$SMALL_RETIER)) variants$myeloseq_tier[small] <- as.character(retier_tables$SMALL_RETIER$tier[
      match(funse$stringkey(variants$gene[small], variants$variant.c[small]), retier_tables$SMALL_RETIER$ckey)])
    if (!is.null(retier_tables$FUS_RETIER)) variants$myeloseq_tier[!small] <- as.character(retier_tables$FUS_RETIER$tier[
      match(variants$vkey[!small], retier_tables$FUS_RETIER$vkey)])
  }
  out <- build_retier_trace(variants, retier_tables, pair)
  # Preserve raw matching truth in the RDS/raw TSV; only contract aggregates adapt.
  out$agg_by_user_tier <- data.table::copy(out$agg_by_user_tier)
  out$agg_by_tier <- data.table::copy(out$agg_by_tier)
  out <- adapt_fusion_history(out, records, data.table::rbindlist(rows), path)
  write_trace(out, pair, c(file.path(cohort_dir, pair, "retier_trace"), opt$trace_dir))
  matched <- out$matched_raw
  exact <- unique(matched[match_confidence == "exact", variant_key])
  loose <- unique(matched[match_confidence == "loose", variant_key])
  data.table::data.table(pair = pair, events = n_events, unique_events = NROW(variants),
    exact = length(exact), loose = length(loose), unmatched = NROW(variants) - length(unique(c(exact, loose))),
    history_rows = NROW(matched))
}

if (has_cohort) {
  inventory <- jsonlite::fromJSON(file.path(opt$cohort_dir, "datafiles.json"))
  samples <- unique(as.character(if ("pair" %in% names(inventory)) inventory$pair else inventory$sample))
  if (!length(samples) || anyNA(samples) || any(!nzchar(samples)) || any(grepl("[/\\\\]", samples)))
    stop("Invalid sample inventory")
  if (!is.null(opt$sample)) {
    if (!opt$sample %in% samples) stop("Sample not in datafiles.json: ", opt$sample)
    samples <- opt$sample
  }
  results <- parallel::mclapply(samples, trace_events, cohort_dir = opt$cohort_dir,
    mc.cores = min(opt$cores, length(samples)))
  if (any(vapply(results, inherits, logical(1), "try-error"))) stop("Retier trace failed")
  print(data.table::rbindlist(results))
  return(invisible(data.table::rbindlist(results)))
}


# ═══════════════════════════════════════════════════════════════════
# Per-pair trace: reconstruct oncokb_tier_prev, then call build_retier_trace()
# ═══════════════════════════════════════════════════════════════════

trace_one_pair <- function(pair_dir, trace_dirs) {
  pair <- basename(pair_dir)
  onco_path <- file.path(pair_dir, "oncotable.rds")
  orig_path <- paste0(onco_path, "___ORIGINAL")

  if (!file.exists(onco_path)) {
    return(list(pair = pair, status = "missing_oncotable", n_matched = 0L))
  }

  oncotab <- tryCatch(data.table::as.data.table(readRDS(onco_path)),
                       error = function(e) NULL)
  if (is.null(oncotab) || NROW(oncotab) == 0L) {
    return(list(pair = pair, status = "empty_oncotable", n_matched = 0L))
  }

  # ── reconstruct oncokb_tier_prev / oncokb_tier_description_prev ──
  #   Recovered for SNVs from oncotable.rds___ORIGINAL via the same
  #   Chromosome/vcf_pos/vcf_ref/vcf_alt key used elsewhere in the
  #   pipeline (see rewrite_myeloseqer_oncotable()). Left NA for
  #   fusions, since ORIGINAL fusion rows are not position-keyed.
  oncotab[, oncokb_tier_prev := NA_character_]
  oncotab[, oncokb_tier_description_prev := NA_character_]

  if (file.exists(orig_path)) {
    orig <- tryCatch(data.table::as.data.table(readRDS(orig_path)),
                      error = function(e) NULL)
    needed <- c("Chromosome", "vcf_pos", "vcf_ref", "vcf_alt")
    if (!is.null(orig) && all(needed %in% names(orig)) && all(needed %in% names(oncotab))) {
      orig[, .vk := paste(Chromosome, vcf_pos, vcf_ref, vcf_alt)]
      oncotab[, .vk := paste(Chromosome, vcf_pos, vcf_ref, vcf_alt)]
      ix <- match(oncotab$.vk, orig$.vk)
      is_small <- !grepl("fusion", oncotab$vartype)
      oncotab[is_small, oncokb_tier_prev := as.character(orig$tier[ix[is_small]])]
      oncotab[is_small, oncokb_tier_description_prev := as.character(orig$tier_description[ix[is_small]])]
      oncotab[, .vk := NULL]
    }
  }

  if (!("myeloseq_tier" %in% names(oncotab))) {
    oncotab[, myeloseq_tier := NA_character_]
  }

  # ── defensive vkey reconstruction ────────────────────────────────
  #   Rewritten oncotables normally already carry `vkey`, but if it's
  #   missing (e.g. an older oncotable), rebuild it per-type exactly as
  #   rewrite_myeloseqer_oncotable() does: small variants get the VCF
  #   coordinate anchor, fusions get the fusion-history join key
  #   ("geneA::geneB Exon x::Exon y"), which is required for fusions to
  #   trace back to FUS_RAW/FUS_RETIER.
  is_fus_row <- grepl("fusion", oncotab$vartype)
  if (!("vkey" %in% names(oncotab))) {
    oncotab[, vkey := NA_character_]
  }
  needed_small <- c("Chromosome", "vcf_pos", "vcf_ref", "vcf_alt")
  if (any(!is_fus_row) && all(needed_small %in% names(oncotab))) {
    oncotab[!is_fus_row & (is.na(vkey) | !nzchar(vkey)),
            vkey := paste(Chromosome, vcf_pos, vcf_ref, vcf_alt)]
  }
  if (any(is_fus_row) && all(c("fusion_genes", "variant.p") %in% names(oncotab))) {
    oncotab[is_fus_row & (is.na(vkey) | !nzchar(vkey)),
            vkey := paste(fusion_genes, variant.p)]
  }

  res <- build_retier_trace(oncotab, retier_tables, pair)
  write_trace(res, pair, trace_dirs)

  list(pair = pair, status = "ok",
       n_matched = if (is.null(res)) 0L else NROW(res$matched_raw))
}


# ═══════════════════════════════════════════════════════════════════
# Run across all builddirs, parallelized across pairs
# ═══════════════════════════════════════════════════════════════════

overall_summary <- list()

for (builddir in builddirs) {
  onco_root <- file.path(builddir, "oncotable")
  if (!dir.exists(onco_root)) {
    warning("No oncotable/ dir under builddir, skipping: ", builddir)
    next
  }
  pair_dirs <- list.dirs(onco_root, recursive = FALSE, full.names = TRUE)
  pairs     <- basename(pair_dirs)

  # ── resolve each pair's processed data (working) directory ────────
  #   via the builddir's inventory cache (data.rds), which carries a
  #   `workingdir` column keyed by `pair`. Falls back to NA (builddir-
  #   only) with a warning if data.rds is missing or lacks the pair.
  data_rds_path <- file.path(builddir, "data.rds")
  workingdir_by_pair <- setNames(rep(NA_character_, length(pairs)), pairs)
  if (file.exists(data_rds_path)) {
    inv <- tryCatch(readRDS(data_rds_path), error = function(e) NULL)
    if (!is.null(inv) && all(c("pair", "workingdir") %in% names(inv))) {
      ix <- match(pairs, inv$pair)
      wd <- inv$workingdir[ix]
      wd[!is.na(wd) & !dir.exists(wd)] <- NA_character_
      workingdir_by_pair[pairs] <- wd
    } else {
      warning("data.rds at ", data_rds_path,
              " missing pair/workingdir columns; skipping processed-data-dir copies")
    }
  } else {
    warning("No data.rds found at ", data_rds_path,
            "; skipping processed-data-dir copies for builddir: ", builddir)
  }
  n_missing_wd <- sum(is.na(workingdir_by_pair))
  if (n_missing_wd > 0) {
    warning(sprintf(
      "%d/%d pairs under %s have no resolvable processed data dir; builddir copy only",
      n_missing_wd, length(pairs), builddir
    ))
  }

  trace_dirs_by_pair <- lapply(pairs, function(p) {
    proc_trace <- if (!is.na(workingdir_by_pair[[p]])) {
      file.path(workingdir_by_pair[[p]], "retier_trace")
    } else {
      NA_character_
    }
    data_trace <- file.path(builddir, "data", p, "retier_trace")
    c(proc_trace, data_trace, opt$trace_dir)
  })

  message(sprintf("--- %s : %d pairs (cores=%d) ---",
                   builddir, length(pair_dirs), opt$cores))

  results <- parallel::mcmapply(
    FUN = trace_one_pair,
    pair_dir   = pair_dirs,
    trace_dirs = trace_dirs_by_pair,
    SIMPLIFY = FALSE,
    mc.cores = max(1L, min(opt$cores, length(pair_dirs)))
  )
  if (any(vapply(results, inherits, logical(1), "try-error"))) stop("Retier trace failed")

  summ <- data.table::rbindlist(lapply(results, function(r) {
    data.table::data.table(pair = r$pair, status = r$status, n_matched = r$n_matched)
  }))
  summ[, builddir := builddir]
  overall_summary[[builddir]] <- summ

  message(sprintf(
    "    done: %d ok, %d with >=1 matched row, %d missing/empty, %d matched rows total",
    sum(summ$status == "ok"),
    sum(summ$n_matched > 0L),
    sum(summ$status != "ok"),
    sum(summ$n_matched)
  ))
}

final_summary <- data.table::rbindlist(overall_summary)
message("\n=== Retier trace summary (all builddirs) ===")
print(final_summary[order(builddir, -n_matched)])

invisible(final_summary)

}

if (sys.nframe() == 0L && any(grepl("^--file=", commandArgs()))) {
  status <- tryCatch({ run_retier_trace_main(); 0L }, error = function(e) {
    message(conditionMessage(e))
    1L
  })
  quit(save = "no", status = status)
}
