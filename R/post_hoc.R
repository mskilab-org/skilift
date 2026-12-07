#' Add heme-reporter annotations to direct events
#'
#' @param events A data.frame or data.table of projected gOS events.
#' @param export_dir Directory containing the July 28, 2026 heme application exports.
#' @param coding_column Event column containing the coding HGVS change.
#' @param protein_column Event column containing the protein HGVS change.
#' @return A data.table with category-matched Tier and variant_summary annotations,
#'   followed by exact-variant local overrides. Input rows and order are preserved.
#' @details Uses heme_pmkbdb_July28_2026.csv and
#'   heme_variantspecificcomment_history_July28_2026.csv, not case or tiering
#'   histories. PMKB categories match any mutation, consequence, exon/range,
#'   codon, protein change, or fusion. Highest specificity wins (in that order),
#'   then lowest tier, then export order. Missing or wholly unparseable categories
#'   fall back to any mutation, as in the processing pipeline. Tumor/tissue types
#'   are ignored. No event rows are duplicated or removed.
#'
#'   Protein comes from protein_column; codon uses protein_pos or Protein_position
#'   when supplied, otherwise the first position in protein HGVS. Consequences
#'   combine Consequence, Variant_Classification, vartype and type. Exon uses
#'   exon_rank, Exon or EXON (the rank before a slash). Retain these fields through
#'   the event schema for qualified rules; missing evidence cannot match them.
#'   Comma-separated genes compete for one winner. Fusion partners accept
#'   " - ", "::", or comma separators with optional parenthesized exon labels;
#'   explicit fusion pairs require both partners, independent of orientation.
#'
#'   Local overrides require the complete "gene, coding, protein" key. Protein
#'   three-letter amino acids are converted to one-letter notation for matching
#'   only; predicted-change parentheses are removed. Other HGVS differences
#'   are not reconciled. Missing coding/protein columns skip local matching;
#'   fusions have no local variant key. The first local record wins.
#'
#'   variant_summary contains Comments followed by References, retaining their
#'   internal text order. Missing local text clears the PMKB summary to NA
#'   (JSON null). Events unmatched by PMKB and local rules receive Tier 3,
#'   replacing any supplied tier; their existing summary is retained.
#'   Missing annotation columns are added. effect_description is unchanged.
#'   Variant displays protein HGVS followed by coding HGVS separated by " / "
#'   when both are present, otherwise the available HGVS change. Original protein
#'   notation is retained; display formatting runs after annotation matching.
#'   When neither is present, an existing Variant fallback is retained.
#' @examples
#' \dontrun{
#' create_filtered_events_direct(variants,
#'   schema = c(Genes = "gene", Coding = "variant_c", AA = "Variant"),
#'   post_hoc_modification = post_hoc_myeloseqer)
#' }
#' @export
post_hoc_myeloseqer <- function(
    events,
    export_dir = "/gpfs/data/molecpathlab-research/data_transfer/heme_app_exports",
    coding_column = "variant_c",
    protein_column = "Variant"
) {
  if (!is.data.frame(events)) stop("events must be a data.frame or data.table")
  if (!"gene" %in% names(events)) stop("events must contain gene")
  for (column in c(coding_column, protein_column)) {
    if (!is.character(column) || length(column) != 1L || is.na(column) || !nzchar(column)) {
      stop("coding_column and protein_column must be single column names")
    }
  }
  events <- data.table::as.data.table(events)
  absent <- function(x) is.na(x) | !nzchar(trimws(x)) | trimws(x) == "NA"
  read_knowledge <- function(file, columns) {
    data.table::fread(file.path(export_dir, file), select = columns,
      na.strings = c("", "NA"), colClasses = list(integer = "tier",
        character = setdiff(columns, "tier")))
  }
  pmkb <- read_knowledge("heme_pmkbdb_July28_2026.csv",
    c("gene", "variant", "tier", "interpretations", "citations"))
  local <- read_knowledge("heme_variantspecificcomment_history_July28_2026.csv",
    c("variants", "tier", "interpretations", "citations"))
  summary_text <- function(interpretations, citations) {
    comments <- !absent(interpretations)
    references <- !absent(citations)
    result <- rep(NA_character_, length(interpretations))
    result[comments] <- paste0("Comments: ", trimws(interpretations[comments]))
    result[references & !comments] <- paste0("References: ", trimws(citations[references & !comments]))
    both <- comments & references
    result[both] <- paste0(result[both], "\n\nReferences: ", trimws(citations[both]))
    result
  }
  data.table::set(local, j = ".summary", value = summary_text(local$interpretations, local$citations))
  rules <- data.table::rbindlist(unlist(lapply(seq_len(nrow(pmkb)), function(i) {
    .myeloseqer_pmkb_parse_row(as.list(pmkb[i]))
  }), recursive = FALSE), use.names = TRUE)
  rules <- rules[!is.na(rules$gene) & nzchar(rules$gene)]
  result <- data.table::copy(events)
  tiers <- rep(3L, nrow(result))
  summaries <- if ("variant_summary" %in% names(result)) as.character(result$variant_summary) else rep(NA_character_, nrow(result))
  column_values <- function(columns) {
    value <- rep(NA_character_, nrow(events))
    for (column in intersect(columns, names(events))) {
      fill <- absent(value)
      value[fill] <- as.character(events[[column]][fill])
    }
    value[absent(value)] <- NA_character_
    value
  }
  protein <- column_values(protein_column)
  protein_display <- protein
  amino_acids <- c(Ala = "A", Arg = "R", Asn = "N", Asp = "D", Cys = "C",
    Gln = "Q", Glu = "E", Gly = "G", His = "H", Ile = "I", Leu = "L",
    Lys = "K", Met = "M", Phe = "F", Pro = "P", Ser = "S", Thr = "T",
    Trp = "W", Tyr = "Y", Val = "V", Ter = "*", Sec = "U", Pyl = "O",
    Asx = "B", Glx = "Z", Xaa = "X")
  protein <- sub("^p\\.\\((.*)\\)$", "p.\\1", trimws(protein))
  present <- which(!is.na(protein))
  normalized <- protein[present]
  positions <- gregexpr(paste(names(amino_acids), collapse = "|"), normalized, perl = TRUE)
  tokens <- regmatches(normalized, positions)
  regmatches(normalized, positions) <- lapply(tokens, function(x) unname(amino_acids[x]))
  protein[present] <- normalized
  coding <- column_values(coding_column)
  codon <- suppressWarnings(as.integer(sub("/.*$", "", column_values(c("protein_pos", "Protein_position")))))
  derive <- which(is.na(codon) & !is.na(protein) & grepl("[0-9]+", protein))
  codon[derive] <- as.integer(sub("^[^0-9]*([0-9]+).*$", "\\1", protein[derive]))
  exon <- suppressWarnings(as.integer(sub("/.*$", "", column_values(c("exon_rank", "Exon", "EXON")))))
  consequence_columns <- intersect(c("Consequence", "Variant_Classification", "vartype", "type"), names(events))
  fusion <- rep(FALSE, nrow(events))
  for (column in intersect(c("type", "vartype"), names(events))) {
    fusion <- fusion | tolower(as.character(events[[column]])) %in% "fusion"
  }
  fusion_genes <- column_values("fusion_genes")
  fusion <- fusion | !is.na(fusion_genes)
  for (i in seq_len(nrow(events))) {
    gene <- as.character(events$gene[i])
    if (fusion[i] && !is.na(fusion_genes[i])) gene <- fusion_genes[i]
    partners <- if (absent(gene)) NA_character_ else unique(trimws(strsplit(
      gsub(" ?\\([^)]+\\)", "", gene), if (fusion[i]) "\\s*(?:::| - |,)\\s*" else ",", perl = TRUE)[[1L]]))
    consequence <- paste(vapply(consequence_columns, function(column) as.character(events[[column]][i]), character(1)), collapse = " ")
    winners <- lapply(partners, function(partner) .myeloseqer_match_pmkb(rules,
      gene = partner, hgvsp_short = protein[i], protein_pos = codon[i],
      consequence = consequence, exon_rank = exon[i], is_fusion = fusion[i],
      fusion_5p = partners[1L], fusion_3p = if (length(partners) > 1L) partners[2L] else NA_character_))
    winners <- data.table::rbindlist(winners)
    if (nrow(winners)) {
      winner <- winners[order(-winners$specificity, winners$tier)][1L]
      tiers[i] <- winner$tier
      summaries[i] <- summary_text(winner$interpretations, winner$citations)
    }
    if (!fusion[i] && !is.na(coding[i]) && !is.na(protein[i])) {
      keys <- paste(partners, coding[i], protein[i], sep = ", ")
      local_rows <- match(keys, local$variants)
      found <- which(!is.na(partners) & !is.na(local_rows))
      if (length(found)) {
        local_row <- local_rows[found[1L]]
        tiers[i] <- local$tier[local_row]
        summaries[i] <- local$.summary[local_row]
      }
    }
  }
  data.table::set(result, j = "Tier", value = tiers)
  data.table::set(result, j = "variant_summary", value = summaries)
  display <- column_values("Variant")
  has_protein <- !is.na(protein_display) & grepl("^p\\.", protein_display)
  has_coding <- !is.na(coding)
  display[has_protein] <- protein_display[has_protein]
  display[has_coding & !has_protein] <- coding[has_coding & !has_protein]
  both <- has_protein & has_coding
  display[both] <- paste(protein_display[both], coding[both], sep = " / ")
  data.table::set(result, j = "Variant", value = display)
  result
}
