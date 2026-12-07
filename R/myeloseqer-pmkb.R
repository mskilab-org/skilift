# Category parsing and specificity selection ported from gos-myeloseqer-processing-pipeline/scripts/pmkb_curation.R.
.MYELOSEQER_PMKB_SPEC <- c(
  any_mutation = 0L,
  consequence  = 1L,
  exon         = 2L,
  codon        = 3L,
  protein      = 4L,
  fusion       = 5L
)

.myeloseqer_pmkb_norm_consequence <- function(x) {
  x <- tolower(paste(x, collapse = " "))
  if (grepl("frameshift|frame_shift", x)) return("frameshift")
  if (grepl("stop_gain|nonsense|stopgain", x)) return("nonsense")
  if (grepl("missense", x)) return("missense")
  if (grepl("inframe_ins|insertion|_ins\\b|in_frame_ins", x)) return("insertion")
  if (grepl("inframe_del|deletion|_del\\b|in_frame_del", x)) return("deletion")
  if (grepl("splice", x)) return("splice")
  "other"
}

.myeloseqer_pmkb_desc_consequence <- function(tok) {
  tok <- tolower(tok)
  if (grepl("frameshift", tok)) return("frameshift")
  if (grepl("nonsense", tok))   return("nonsense")
  if (grepl("missense", tok))   return("missense")
  if (grepl("insertion", tok))  return("insertion")
  if (grepl("deletion", tok))   return("deletion")
  if (grepl("splice", tok))     return("splice")
  NA_character_
}

.myeloseqer_pmkb_norm_protein <- function(x) {
  x <- gsub("^p\\.", "", x)
  toupper(trimws(x))
}

.myeloseqer_pmkb_parse_row <- function(row) {
  gene_col <- trimws(as.character(row$gene))
  vraw     <- trimws(as.character(row$variant))
  tier     <- suppressWarnings(as.integer(row$tier))
  interp   <- as.character(row$interpretations)
  cites    <- as.character(row$citations)

  mk <- function(type, gene, ...) {
    args <- list(...)
    list(
      type          = type,
      gene          = gene,
      consequence   = args$consequence %|||% NA_character_,
      protein       = args$protein %|||% NA_character_,
      codon         = args$codon %|||% NA_integer_,
      exon_lo       = args$exon_lo %|||% NA_integer_,
      exon_hi       = args$exon_hi %|||% NA_integer_,
      partner       = args$partner %|||% NA_character_,
      tier          = tier,
      interpretations = interp,
      citations     = cites,
      specificity   = .MYELOSEQER_PMKB_SPEC[[type]]
    )
  }

  if (is.na(vraw) || vraw == "" || toupper(vraw) == "NA") {
    return(list(mk("any_mutation", gene_col)))
  }

  rules <- list()
  toks <- trimws(strsplit(vraw, ",")[[1]])
  toks <- toks[nzchar(toks)]

  for (tok in toks) {
    tl <- tolower(tok)

    if (grepl("fusion", tl)) {
      mpair <- regmatches(
        tok,
        regexec("([A-Za-z0-9]+)\\s*(?:-|::)\\s*([A-Za-z0-9]+)\\s+(?:gene\\s+)?fusion", tok)
      )[[1]]
      if (length(mpair) == 3) {
        rules <- c(rules, list(mk("fusion", mpair[2], partner = mpair[3])))
      } else {
        rules <- c(rules, list(mk("fusion", gene_col)))
      }
      next
    }

    gtok <- gene_col
    rest <- tok
    m_lead <- regmatches(tok, regexec("^([A-Za-z0-9]+)\\s+(.*)$", tok))[[1]]
    if (length(m_lead) == 3 && grepl("[A-Za-z]", m_lead[2]) &&
        m_lead[2] == gene_col) {
      rest <- m_lead[3]
    }
    restl <- tolower(rest)

    if (grepl("any mutation", restl)) {
      ex <- .myeloseqer_pmkb_extract_exon(restl)
      if (!is.null(ex)) {
        rules <- c(rules, list(mk("exon", gtok,
          exon_lo = ex[1], exon_hi = ex[2], consequence = NA_character_)))
      } else {
        rules <- c(rules, list(mk("any_mutation", gtok)))
      }
      next
    }

    if (grepl("exon\\(s\\)", restl)) {
      ex <- .myeloseqer_pmkb_extract_exon(restl)
      cons <- .myeloseqer_pmkb_desc_consequence(restl)
      if (!is.null(ex)) {
        rules <- c(rules, list(mk("exon", gtok,
          exon_lo = ex[1], exon_hi = ex[2], consequence = cons)))
      }
      next
    }

    if (grepl("codon\\(s\\)", restl)) {
      codons <- as.integer(regmatches(restl, gregexpr("[0-9]+", restl))[[1]])
      cons <- .myeloseqer_pmkb_desc_consequence(restl)
      for (cn in codons[!is.na(codons)]) {
        rules <- c(rules, list(mk("codon", gtok, codon = cn, consequence = cons)))
      }
      next
    }

    m_pt <- regmatches(rest, regexec("\\b([A-Z][0-9]+[A-Z*]|[A-Z][0-9]+fs?)\\b", rest))[[1]]
    if (length(m_pt) >= 2) {
      rules <- c(rules, list(mk("protein", gtok,
        protein = .myeloseqer_pmkb_norm_protein(m_pt[2]))))
      next
    }

    cons <- .myeloseqer_pmkb_desc_consequence(restl)
    if (!is.na(cons)) {
      rules <- c(rules, list(mk("consequence", gtok, consequence = cons)))
      next
    }

    if (grepl("^[0-9]+", trimws(restl))) {
      codons <- as.integer(regmatches(restl, gregexpr("[0-9]+", restl))[[1]])
      cons <- .myeloseqer_pmkb_desc_consequence(restl)
      for (cn in codons[!is.na(codons)]) {
        rules <- c(rules, list(mk("codon", gtok, codon = cn, consequence = cons)))
      }
      next
    }

  }

  if (length(rules) == 0L) {
    rules <- list(mk("any_mutation", gene_col))
  }
  rules
}

.myeloseqer_pmkb_extract_exon <- function(restl) {
  m <- regmatches(restl, regexec("exon\\(s\\)\\s*([0-9]+)(?:\\s*-\\s*([0-9]+))?", restl))[[1]]
  if (length(m) < 2 || m[2] == "") return(NULL)
  lo <- as.integer(m[2])
  hi <- if (length(m) >= 3 && nzchar(m[3])) as.integer(m[3]) else lo
  c(lo, hi)
}

.myeloseqer_match_pmkb <- function(rules, gene = NA, hgvsp_short = NA, protein_pos = NA,
                       consequence = NA, exon_rank = NA,
                       is_fusion = FALSE, fusion_5p = NA, fusion_3p = NA) {
  if (is.null(rules) || nrow(rules) == 0L) return(NULL)

  cand_idx <- integer(0)

  if (isTRUE(is_fusion)) {
    fr <- rules[type == "fusion"]
    if (nrow(fr) == 0L) return(NULL)
    partners <- toupper(c(fusion_5p, fusion_3p))
    partners <- partners[!is.na(partners)]
    for (i in seq_len(nrow(fr))) {
      g <- toupper(fr$gene[i]); p <- toupper(fr$partner[i])
      if (!is.na(p)) {
        if (all(c(g, p) %in% partners)) cand_idx <- c(cand_idx, which(rules$type == "fusion")[i])
      } else {
        if (g %in% partners) cand_idx <- c(cand_idx, which(rules$type == "fusion")[i])
      }
    }
  } else {
    g <- toupper(gene)
    if (is.na(g)) return(NULL)
    gr_idx <- which(toupper(rules$gene) == g & rules$type != "fusion")
    hp <- if (!is.na(hgvsp_short)) .myeloseqer_pmkb_norm_protein(hgvsp_short) else NA_character_
    cons <- if (!is.na(consequence)) .myeloseqer_pmkb_norm_consequence(consequence) else NA_character_
    pp <- suppressWarnings(as.integer(protein_pos))
    ex <- suppressWarnings(as.integer(exon_rank))

    for (i in gr_idx) {
      r <- rules[i]
      ok <- FALSE
      if (r$type == "any_mutation") {
        ok <- TRUE
      } else if (r$type == "protein") {
        ok <- !is.na(hp) && identical(hp, r$protein)
      } else if (r$type == "codon") {
        ok <- !is.na(pp) && !is.na(r$codon) && pp == r$codon &&
              (is.na(r$consequence) || identical(cons, r$consequence))
      } else if (r$type == "exon") {
        ok <- !is.na(ex) && !is.na(r$exon_lo) &&
              ex >= r$exon_lo && ex <= r$exon_hi &&
              (is.na(r$consequence) || identical(cons, r$consequence))
      } else if (r$type == "consequence") {
        ok <- !is.na(cons) && identical(cons, r$consequence)
      }
      if (isTRUE(ok)) cand_idx <- c(cand_idx, i)
    }
  }

  if (length(cand_idx) == 0L) return(NULL)
  cand <- rules[cand_idx]
  cand <- cand[order(-specificity, tier)]
  cand[1]
}
