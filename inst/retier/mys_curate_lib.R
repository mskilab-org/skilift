load_myeloseq_retier <- function(
  path = "/gpfs/data/imielinskilab/DB/MyeloSeq/heme_variant_tiering_history_2021-2026.csv"
) {
  if (!file.exists(path)) {
    warning("MyeloSeq retier CSV not found: ", path)
    return(list(FUS_RETIER = NULL, SMALL_RETIER = NULL, FUS_RAW = NULL, SMALL_RAW = NULL))
  }
  retiering_pmkb <- data.table::fread(path)

  raw_cols <- intersect(c("user", "runid", "sample"), names(retiering_pmkb))

  # Fusion retiering
  fus_retier <- retiering_pmkb[is.na(variants)][tier > 0]
  if (NROW(fus_retier) > 0) {
    mat_fus <- stringr::str_split_fixed(fus_retier$genes, "( - )|(::)", n = 2)
    exon1 <- gsub(".*\\(([0-9]+)\\)", "\\1", mat_fus[, 1], perl = TRUE)
    exon2 <- gsub(".*\\(([0-9]+)\\)", "\\1", mat_fus[, 2], perl = TRUE)
    gene1 <- gsub("\\(.*", "", mat_fus[, 1], perl = TRUE)
    gene2 <- gsub("\\(.*", "", mat_fus[, 2], perl = TRUE)
    fus_retier[["gene1"]] <- gene1
    fus_retier[["gene2"]] <- gene2
    fus_retier[["exon1"]] <- exon1
    fus_retier[["exon2"]] <- exon2
    fus_retier[, vkey := paste(gene1, "::", gene2, " ", "Exon ", exon1, "::", "Exon ", exon2, sep = "")]
    FUS_RETIER <- data.table::copy(
      fus_retier[, .(nconsensus = NROW(unique(user))), by = .(vkey, tier)][
        order(stringr::str_rank(vkey, numeric = TRUE), -rank(nconsensus))
      ][!duplicated(vkey)]
    )
    # raw per-user history rows, keyed the same way as FUS_RETIER, for traceability
    FUS_RAW <- data.table::copy(
      fus_retier[, c("vkey", "gene1", "gene2", "exon1", "exon2", "genes", "variants", "tier", raw_cols), with = FALSE]
    )
  } else {
    FUS_RETIER <- NULL
    FUS_RAW <- NULL
  }

  # Small variant retiering
  small_retier <- retiering_pmkb[tier > 0][!is.na(variants)]
  if (NROW(small_retier) > 0) {
    mat_var <- stringr::str_split_fixed(small_retier$variants, ", ", 3)
    colnames(mat_var) <- c("gene", "variant.c", "variant.p")
    small_retier <- funse$forcbind(small_retier, mat_var)
    small_retier[["ckey"]] <- funse$stringkey(small_retier$gene, small_retier$variant.c)
    SMALL_RETIER <- data.table::copy(small_retier)
    # raw per-user history rows, keyed the same way as SMALL_RETIER, for traceability
    SMALL_RAW <- data.table::copy(
      small_retier[, c("ckey", "gene", "variant.c", "variant.p", "tier", raw_cols), with = FALSE]
    )
  } else {
    SMALL_RETIER <- NULL
    SMALL_RAW <- NULL
  }

  list(FUS_RETIER = FUS_RETIER, SMALL_RETIER = SMALL_RETIER,
       FUS_RAW = FUS_RAW, SMALL_RAW = SMALL_RAW)
}


# ── 4b. retier-history traceability dump ──────────────────────────
#   Builds (and optionally writes) three tables documenting exactly
#   which raw MyeloSeq retier-history rows matched which provenance table
#   variants, the matching key actually used (raw HGVSc vs. the
#   transformed gene+HGVSc `stringkey` / fusion `vkey` — shown both
#   with the real separator AND as a human-readable form), the prior
#   OncoKB-derived tier and the retier-consensus tier (both cached for
#   debugging), and two frequency aggregations (user×tier, tier-only).
#
#   When the exact key (stringkey(gene,variant.c) / fusion vkey) finds
#   no history rows for a small variant, a LOOSE fallback is attempted
#   ONLY when the provenance table variant is itself an indel (ins/del/dup):
#   same gene + same indel class in history + HGVSp codon position
#   within `loose_codon_window` codons (handles differing HGVSc
#   left-alignment/padding for the same biological indel, e.g. NPM1
#   exon-12 frameshifts). Missense substitutions are never loosely
#   matched to a nearby indel (or vice versa) to avoid pairing
#   biologically unrelated variants. Loose matches are explicitly
#   labeled (`match_confidence = "loose"`, `key_kind =
#   "loose:protein_pos_window"`, `codon_distance`) so they can be
#   filtered out of strict-provenance views.
.retier_codon_pos <- function(hgvsp) {
  suppressWarnings(as.integer(gsub("^p\\.[^0-9]*([0-9]+).*", "\\1", as.character(hgvsp), perl = TRUE)))
}

# Indel classifier used to gate the loose fallback: only indel-vs-indel
# (ins/del/dup) HGVSc are considered for the protein-position-window
# fallback, so a missense substitution is never loosely paired with an
# unrelated frameshift/insertion just because the codon is nearby.
.retier_is_indel <- function(hgvsc) {
  grepl("ins|del|dup", as.character(hgvsc), ignore.case = TRUE)
}

# Additional protein-level consequence gates for the loose fallback:
#   - never match a synonymous HGVSp (e.g. "p.[T230=;P231=]") to a
#     protein-changing variant, even if the underlying HGVSc contains
#     ins/del/dup text.
#   - require frameshift-ness to agree between the provenance table variant
#     and the candidate history row (frameshift only matches
#     frameshift; in-frame indel only matches in-frame indel), so an
#     NPM1/TET2-style frameshift re-alignment is recovered while an
#     unrelated in-frame event at a nearby codon is not.
.retier_is_synonymous_p <- function(hgvsp) {
  grepl("=", as.character(hgvsp), fixed = TRUE)
}
.retier_is_frameshift_p <- function(hgvsp) {
  grepl("fs", as.character(hgvsp), ignore.case = TRUE)
}

build_retier_trace <- function(variants, retier_tables, pair,
                                trace_dirs = NULL,
                                loose_codon_window = 2L) {
  empty <- list(
    matched_raw = data.table::data.table(
      pair = character(0), gene = character(0), hgvsc = character(0),
      match_type = character(0), key_kind = character(0),
      match_key = character(0), match_key_readable = character(0),
      variant_key = character(0), variant_key_readable = character(0),
      onco_gene = character(0), onco_variant_c = character(0),
      onco_variant_p = character(0), onco_fusion_genes = character(0),
      onco_vartype = character(0), onco_vkey = character(0),
      onco_vkey_kind = character(0),
      match_confidence = character(0), codon_distance = integer(0),
      oncokb_tier_prev = character(0), oncokb_tier_description_prev = character(0),
      myeloseq_tier = character(0),
      user = character(0), runid = character(0), sample = character(0),
      history_variant_c = character(0), history_variant_p = character(0),
      history_fusion_genes = character(0), history_exon1 = character(0),
      history_exon2 = character(0), history_genes = character(0),
      history_tier = numeric(0), applied_tier = character(0)
    ),
    agg_by_user_tier = data.table::data.table(
      pair = character(0), match_key = character(0), match_key_readable = character(0),
      variant_key = character(0), variant_key_readable = character(0),
      onco_vkey = character(0), onco_vkey_kind = character(0),
      onco_variant_p = character(0), onco_fusion_genes = character(0),
      match_confidence = character(0), gene = character(0), hgvsc = character(0),
      myeloseq_tier = character(0),
      user = character(0), tier = numeric(0), freq = integer(0)
    ),
    agg_by_tier = data.table::data.table(
      pair = character(0), match_key = character(0), match_key_readable = character(0),
      variant_key = character(0), variant_key_readable = character(0),
      onco_vkey = character(0), onco_vkey_kind = character(0),
      onco_variant_p = character(0), onco_fusion_genes = character(0),
      match_confidence = character(0), gene = character(0), hgvsc = character(0),
      myeloseq_tier = character(0),
      tier = numeric(0), freq = integer(0)
    )
  )

  if (is.null(variants) || NROW(variants) == 0L) return(empty)
  if (!("oncokb_tier_prev" %in% names(variants))) return(empty)

  is_fus_row <- grepl("fusion", variants$vartype)
  has_fusion_genes_col <- "fusion_genes" %in% names(variants)

  small_raw_pos <- NULL
  if (!is.null(retier_tables$SMALL_RAW) && "variant.p" %in% names(retier_tables$SMALL_RAW)) {
    small_raw_pos <- data.table::copy(retier_tables$SMALL_RAW)
    small_raw_pos[, .pos := .retier_codon_pos(variant.p)]
    small_raw_pos[, .gene_n := toupper(trimws(gene))]
  }

  rows <- vector("list", NROW(variants))

  for (i in seq_len(NROW(variants))) {
    is_fus <- isTRUE(is_fus_row[i])
    match_confidence <- "exact"
    codon_distance_vec <- NA_integer_

    # ── provenance table-side identity, ALWAYS populated regardless of match
    #    confidence, so the reported variant can be recovered even when
    #    the matching key itself is a lossy/loose label. ─────────────
    onco_gene_i    <- variants$gene[i]
    onco_variant_c_i <- if ("variant.c" %in% names(variants)) as.character(variants$variant.c[i]) else NA_character_
    onco_variant_p_i <- if ("variant.p" %in% names(variants)) as.character(variants$variant.p[i]) else NA_character_
    onco_fusion_genes_i <- if (has_fusion_genes_col) as.character(variants$fusion_genes[i]) else NA_character_
    onco_vartype_i <- as.character(variants$vartype[i])
    onco_vkey_i    <- as.character(variants$vkey[i])
    onco_vkey_kind_i <- if (is_fus) "fusion_exon_key" else "vcf_coord"

    if (is_fus) {
      # variant_key: always-exact fusion identity. Identical to the
      # fusion vkey ("geneA::geneB Exon x::Exon y"), which is also the
      # join key into FUS_RAW/FUS_RETIER, so fusions are always
      # traceable back to retier history via this field.
      variant_key_i <- onco_vkey_i
      variant_key_readable_i <- onco_vkey_i

      raw <- retier_tables$FUS_RAW
      if (is.null(raw)) next
      mk <- variants$vkey[i]
      matched <- raw[vkey == mk]
      if (NROW(matched) == 0L) next
      key_kind <- "fusion_vkey"
      hgvsc_i  <- NA_character_
      # fusion vkey ("geneA::geneB Exon x::Exon y") is already human-readable
      mk_readable <- mk
      codon_distance_vec <- rep(NA_integer_, NROW(matched))
    } else {
      # variant_key: always-exact small-variant identity (gene +
      # variant.c stringkey), independent of whether the ACTUAL match
      # below ends up exact or loose.
      variant_key_i <- funse$stringkey(onco_gene_i, onco_variant_c_i)
      variant_key_readable_i <- paste(onco_gene_i, onco_variant_c_i, onco_variant_p_i, sep = "|")

      raw <- retier_tables$SMALL_RAW
      if (is.null(raw)) next
      mk <- variant_key_i
      matched <- raw[ckey == mk]
      key_kind <- "stringkey(gene,variant.c)"
      hgvsc_i  <- onco_variant_c_i
      # human-readable form without the internal stringkey separator
      mk_readable <- paste(onco_gene_i, onco_variant_c_i, sep = "|")

      if (NROW(matched) == 0L) {
        # ── loose fallback: same gene, same indel class, same
        #    frameshift-ness, HGVSp codon within window. Restricted to
        #    indels on BOTH sides, non-synonymous on BOTH sides, and
        #    matching frameshift-vs-in-frame status, so a substitution
        #    (or a synonymous/in-frame HGVSp) is never loosely paired
        #    with an unrelated nearby frameshift/insertion.
        #
        #    NOTE: match_key/match_key_readable below become the
        #    gene+codon-window label (how it matched); the exact
        #    provenance table variant identity is preserved separately in
        #    variant_key/variant_key_readable/onco_* (what it is), so
        #    the mapping back to the exact provenance table/filtered-events
        #    variant is never lost even when matching is loose.
        target_p <- onco_variant_p_i
        if (!isTRUE(.retier_is_indel(onco_variant_c_i))) next
        if (isTRUE(.retier_is_synonymous_p(target_p))) next
        target_pos <- .retier_codon_pos(target_p)
        if (is.null(small_raw_pos) || is.na(target_pos)) next
        target_fs <- .retier_is_frameshift_p(target_p)
        gene_n <- toupper(trimws(onco_gene_i))
        cand <- small_raw_pos[.gene_n == gene_n & !is.na(.pos) &
                                abs(.pos - target_pos) <= loose_codon_window &
                                .retier_is_indel(variant.c) &
                                !.retier_is_synonymous_p(variant.p) &
                                .retier_is_frameshift_p(variant.p) == target_fs]
        if (NROW(cand) == 0L) next
        matched <- cand
        match_confidence <- "loose"
        codon_distance_vec <- as.integer(cand$.pos - target_pos)
        key_kind <- "loose:protein_pos_window"
        mk_readable <- paste0(onco_gene_i, "|protein_pos~", target_pos,
                               "(+/-", loose_codon_window, ")")
        mk <- mk_readable
      } else {
        codon_distance_vec <- rep(NA_integer_, NROW(matched))
      }
    }

    rows[[i]] <- data.table::data.table(
      pair          = pair,
      gene          = variants$gene[i],
      hgvsc         = hgvsc_i,
      match_type    = if (is_fus) "fusion" else "small",
      key_kind      = key_kind,
      match_key           = mk,
      match_key_readable  = mk_readable,
      variant_key           = variant_key_i,
      variant_key_readable  = variant_key_readable_i,
      onco_gene          = onco_gene_i,
      onco_variant_c     = onco_variant_c_i,
      onco_variant_p     = onco_variant_p_i,
      onco_fusion_genes  = onco_fusion_genes_i,
      onco_vartype       = onco_vartype_i,
      onco_vkey          = onco_vkey_i,
      onco_vkey_kind     = onco_vkey_kind_i,
      match_confidence    = match_confidence,
      codon_distance      = codon_distance_vec,
      oncokb_tier_prev             = as.character(variants$oncokb_tier_prev[i]),
      oncokb_tier_description_prev = as.character(variants$oncokb_tier_description_prev[i]),
      myeloseq_tier = as.character(variants$myeloseq_tier[i]),
      user          = if ("user" %in% names(matched)) matched$user else NA_character_,
      runid         = if ("runid" %in% names(matched)) matched$runid else NA_character_,
      sample        = if ("sample" %in% names(matched)) matched$sample else NA_character_,
      history_variant_c = if ("variant.c" %in% names(matched)) as.character(matched$variant.c) else NA_character_,
      history_variant_p = if ("variant.p" %in% names(matched)) as.character(matched$variant.p) else NA_character_,
      history_fusion_genes = if (is_fus && all(c("gene1", "gene2") %in% names(matched))) {
        paste(matched$gene1, matched$gene2, sep = "::")
      } else NA_character_,
      history_exon1 = if (is_fus && "exon1" %in% names(matched)) as.character(matched$exon1) else NA_character_,
      history_exon2 = if (is_fus && "exon2" %in% names(matched)) as.character(matched$exon2) else NA_character_,
      history_genes = if (is_fus && "genes" %in% names(matched)) as.character(matched$genes) else NA_character_,
      history_tier  = suppressWarnings(as.numeric(matched$tier)),
      applied_tier  = as.character(variants$tier[i])
    )
  }

  matched_raw <- data.table::rbindlist(rows[!vapply(rows, is.null, logical(1))])
  if (NROW(matched_raw) == 0L) return(empty)

  agg_by_user_tier <- matched_raw[
    , .(freq = .N),
    by = .(pair, match_key, match_key_readable,
           variant_key, variant_key_readable,
           onco_vkey, onco_vkey_kind, onco_variant_p, onco_fusion_genes,
           match_confidence, gene, hgvsc,
           myeloseq_tier, user, tier = history_tier)
  ]

  agg_by_tier <- matched_raw[
    , .(freq = .N),
    by = .(pair, match_key, match_key_readable,
           variant_key, variant_key_readable,
           onco_vkey, onco_vkey_kind, onco_variant_p, onco_fusion_genes,
           match_confidence, gene, hgvsc,
           myeloseq_tier, tier = history_tier)
  ]

  out <- list(matched_raw = matched_raw,
              agg_by_user_tier = agg_by_user_tier,
              agg_by_tier = agg_by_tier)

  trace_dirs <- unique(trace_dirs[!is.na(trace_dirs) & nzchar(trace_dirs)])
  for (trace_dir in trace_dirs) {
    tryCatch({
      dir.create(trace_dir, showWarnings = FALSE, recursive = TRUE)
      saveRDS(out, file.path(trace_dir, paste0("retier_trace_", pair, ".rds")))
      data.table::fwrite(out$matched_raw,
        file.path(trace_dir, paste0("retier_matched_raw_", pair, ".tsv")), sep = "\t")
      data.table::fwrite(out$agg_by_user_tier,
        file.path(trace_dir, paste0("retier_agg_user_tier_", pair, ".tsv")), sep = "\t")
      data.table::fwrite(out$agg_by_tier,
        file.path(trace_dir, paste0("retier_agg_tier_", pair, ".tsv")), sep = "\t")
    }, error = function(e) {
      warning("Failed to write retier trace for pair ", pair, " to ", trace_dir,
              ": ", conditionMessage(e))
    })
  }

  out
}
