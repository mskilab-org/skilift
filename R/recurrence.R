#' @title Lift cohort recurrence
#' @description
#' Optional cohort-level summary of events seen in more than one case. Reads the
#' per-case filtered.events.json files already written under `output_data_dir`
#' and writes a single recurrence.json beside them. Nothing else reads or
#' depends on this file; a gOS dataset opts in by pointing `recurrencePath` at it.
#'
#' Two tables are written. `variants` counts exact events: a small variant by
#' its genomic change, a copy-number event by gene and direction, a fusion by
#' its gene pair, a complex SV by its class. `genes` counts cases per gene and
#' event type regardless of the exact change. Each row lists its cases as
#' 0-based indices into the top-level `cases` vector, so a viewer can recount
#' within any subset of cases. Small variants carry their median variant allele
#' fraction across cases as `vaf`. Class annotations found on the events (for
#' example AlphaMissense) are carried through as given; none is required.
#'
#' @param output_data_dir Directory holding one sub-directory per case.
#' @param min_cases Fewest cases an event must appear in to be kept (default 2).
#' @param events_filename Per-case events file name.
#' @param out_file Output path. Defaults to recurrence.json in `output_data_dir`.
#' @param cores Number of cores used to read the per-case files.
#' @return The output path, invisibly.
#' @export
lift_recurrence <- function(
    output_data_dir,
    min_cases = 2L,
    events_filename = "filtered.events.json",
    out_file = file.path(output_data_dir, "recurrence.json"),
    cores = 1) {
  files <- Sys.glob(file.path(output_data_dir, "*", events_filename))
  if (!length(files)) stop("No ", events_filename, " files found under ", output_data_dir)
  cases <- basename(dirname(files))

  read_one <- function(i) {
    ev <- tryCatch(jsonlite::fromJSON(files[i], flatten = TRUE), error = function(e) NULL)
    if (is.null(ev) || !is.data.frame(ev) || !nrow(ev)) return(NULL)
    ev <- data.table::as.data.table(ev)
    get <- function(name) if (name %in% names(ev)) as.character(ev[[name]]) else rep(NA_character_, nrow(ev))
    type <- get("type"); vartype <- get("vartype"); gene <- get("gene")
    is_small <- !is.na(vartype) & vartype == "SNV"
    is_complex <- !is.na(type) & type == "Complex SV"
    change <- data.table::fifelse(is_small, get("Variant"),
      data.table::fifelse(is_complex, sub(":.*$", "", vartype), vartype))
    gene <- data.table::fifelse(is_complex, NA_character_, gene)
    fusion <- get("fusion_genes")
    gene <- data.table::fifelse(is.na(gene) & !is.na(fusion) & nzchar(fusion), fusion, gene)
    locus <- data.table::fifelse(is_small, get("Variant_g"), NA_character_)
    out <- data.table::data.table(
      case = i - 1L, gene = gene, type = type, variant = change, location = locus,
      tier = suppressWarnings(as.integer(get("Tier"))),
      vaf = suppressWarnings(as.numeric(get("VAF"))),
      event_key = data.table::fifelse(is_small, paste(gene, locus), paste(type, gene, change)))
    for (col in grep("\\.class$", names(ev), value = TRUE)) {
      name <- sub("\\.class$", "", col)
      out[[paste0("ann_class__", name)]] <- as.character(ev[[col]])
      desc <- paste0(name, ".desc"); score <- paste0(name, ".score")
      out[[paste0("ann_desc__", name)]] <- if (desc %in% names(ev)) as.character(ev[[desc]]) else NA_character_
      out[[paste0("ann_score__", name)]] <- if (score %in% names(ev)) suppressWarnings(as.numeric(ev[[score]])) else NA_real_
    }
    out[!is.na(variant) & !is.na(type)]
  }
  events <- data.table::rbindlist(parallel::mclapply(seq_along(files), read_one, mc.cores = cores), fill = TRUE)
  if (!nrow(events)) stop("No events could be read under ", output_data_dir)
  # A case counts once per event, however many rows describe it.
  events <- unique(events, by = c("case", "event_key"))
  annotation_names <- sub("^ann_class__", "", grep("^ann_class__", names(events), value = TRUE))

  first_known <- function(x) x[!is.na(x)][1]  # typed NA when a group has none
  summarise <- function(dt, by) {
    res <- dt[, c(
      list(n = data.table::uniqueN(case), cases = list(sort(unique(case))),
        tier = sort(tier)[1],  # best tier seen; NA when none carries one
        vaf = if ("vaf" %in% names(dt) && any(!is.na(vaf))) stats::median(vaf, na.rm = TRUE) else NA_real_),
      lapply(.SD, first_known)), by = by, .SDcols = setdiff(names(dt), c(by, "case", "tier", "vaf", "event_key"))]
    res[n >= min_cases][order(-n)]
  }
  variants <- summarise(events, "event_key")
  gene_events <- events[!is.na(gene)]
  keep <- intersect(c("case", "gene", "type", "tier"), names(gene_events))
  genes <- summarise(gene_events[, ..keep], c("gene", "type"))

  as_rows <- function(dt, with_annotations) {
    lapply(seq_len(nrow(dt)), function(i) {
      row <- list(gene = dt$gene[i], type = dt$type[i], n = dt$n[i], tier = dt$tier[i], cases = I(dt$cases[[i]]))
      if ("variant" %in% names(dt)) { row$variant <- dt$variant[i]; row$location <- dt$location[i]; row$vaf <- dt$vaf[i] }
      if (with_annotations) {
        ann <- list()
        for (name in annotation_names) {
          cls <- dt[[paste0("ann_class__", name)]][i]
          if (is.na(cls)) next
          ann[[name]] <- Filter(function(v) !is.na(v), list(
            class = cls, desc = dt[[paste0("ann_desc__", name)]][i], score = dt[[paste0("ann_score__", name)]][i]))
        }
        if (length(ann)) row$annotations <- ann
      }
      Filter(function(v) is.list(v) || length(v) > 1 || !is.na(v), row)
    })
  }
  payload <- list(
    version = 1L, min_cases = as.integer(min_cases), total_cases = length(cases), cases = cases,
    annotations = as.list(annotation_names),
    variants = as_rows(variants, TRUE), genes = as_rows(genes, FALSE))
  jsonlite::write_json(payload, out_file, auto_unbox = TRUE, digits = 4, na = "null")
  invisible(out_file)
}
