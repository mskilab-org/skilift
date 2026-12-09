#' Read a Myeloseqer batch workbook as a lifting cohort
#'
#' @param workbook Path to an XLSM or XLSX batch workbook.
#' @param sheet EPIC metadata worksheet name (default "EPIC").
#' @return A data.table with character columns sample (TM number), patient
#'   (MRN), primary_site, and sample_alias, in DNA worksheet order.
#' @details Cohort membership follows the DNA worksheet, not EPIC or DNA RNA
#'   Input. DNA specimen identifiers are Accession # joined to DNA #. EPIC
#'   supplies MRN and specimen source; PB maps to Peripheral blood and BM/BMA
#'   to Bone marrow aspirate. Missing or conflicting sites are NA. Missing
#'   MRNs are NA and must be resolved before passing the cohort to lift_cli().
#'   EPIC-only samples and conflicting DNA identifiers produce warnings.
#'   Shared/inline strings and cached formula values are read without running
#'   macros or evaluating formulas. A missing EPIC sheet leaves metadata missing;
#'   the DNA sheet is required. Repeated DNA TMs use their first worksheet row;
#'   repeated EPIC blocks use the last block, matching parse_batch_workbook.py.
#' @export
read_batch_workbook <- function(workbook, sheet = "EPIC") {
  scalar <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
  if (!scalar(workbook) || !file.exists(path.expand(workbook))) {
    stop("workbook must be an existing workbook path")
  }
  if (!scalar(sheet)) stop("sheet must be a single worksheet name")
  workbook <- path.expand(workbook)
  members <- utils::unzip(workbook, list = TRUE)$Name
  read_xml <- function(member) {
    if (!member %in% members) stop("Workbook member not found: ", member)
    con <- unz(workbook, member, open = "rb")
    on.exit(close(con))
    xml2::read_xml(con)
  }
  ns <- c(m = "http://schemas.openxmlformats.org/spreadsheetml/2006/main",
    r = "http://schemas.openxmlformats.org/officeDocument/2006/relationships")
  shared <- character()
  if ("xl/sharedStrings.xml" %in% members) {
    nodes <- xml2::xml_find_all(read_xml("xl/sharedStrings.xml"), ".//m:si", ns)
    shared <- vapply(nodes, function(node) {
      paste0(xml2::xml_text(xml2::xml_find_all(node, ".//m:t", ns)), collapse = "")
    }, character(1))
  }
  sheets <- xml2::xml_find_all(read_xml("xl/workbook.xml"), ".//m:sheets/m:sheet", ns)
  relationships <- xml2::xml_find_all(read_xml("xl/_rels/workbook.xml.rels"),
    "//*[local-name()='Relationship']")
  targets <- stats::setNames(xml2::xml_attr(relationships, "Target"),
    xml2::xml_attr(relationships, "Id"))
  read_sheet <- function(name, required = TRUE) {
    index <- match(name, xml2::xml_attr(sheets, "name"))
    if (is.na(index)) {
      if (required) stop("Worksheet not found: ", name)
      return(list())
    }
    id <- xml2::xml_attr(sheets[[index]], "r:id", ns = ns)
    target <- unname(targets[id])
    if (is.na(target)) stop("Worksheet relationship not found: ", name)
    target <- sub("^/", "", target)
    if (!startsWith(target, "xl/")) target <- paste0("xl/", target)
    cells <- xml2::xml_find_all(read_xml(target), ".//m:c[@r]", ns)
    refs <- xml2::xml_attr(cells, "r")
    values <- vapply(cells, function(cell) {
      value <- xml2::xml_text(xml2::xml_find_first(cell, "m:v", ns))
      inline <- xml2::xml_find_all(cell, "m:is//m:t", ns)
      if (length(inline)) return(paste0(xml2::xml_text(inline), collapse = ""))
      if (identical(xml2::xml_attr(cell, "t"), "s") && !is.na(value)) {
        index <- as.integer(value) + 1L
        if (is.na(index) || index < 1L || index > length(shared)) return("")
        return(shared[index])
      }
      if (is.na(value)) "" else value
    }, character(1))
    row_numbers <- as.integer(sub("^[A-Za-z]+", "", refs))
    columns <- sub("[0-9]+$", "", refs)
    ordered_rows <- sort(unique(row_numbers))
    lapply(ordered_rows, function(row) {
      indices <- which(row_numbers == row)
      stats::setNames(values[indices], columns[indices])
    })
  }
  get_cell <- function(row, column) {
    value <- row[column]
    if (!length(value) || is.na(value)) "" else trimws(unname(value))
  }
  capture <- function(pattern, text, ignore.case = FALSE) {
    match <- regexec(pattern, text, perl = TRUE, ignore.case = ignore.case)
    parts <- regmatches(text, match)[[1L]]
    if (length(parts) > 1L) parts[2L] else ""
  }
  tm_pattern <- "^TM[0-9]+-[0-9]+-[0-9]+$"
  epic <- list()
  pending <- NULL
  save_block <- function() {
    if (!is.null(pending)) epic[[pending$sample]] <<- pending
  }
  for (row in read_sheet(sheet, required = FALSE)) {
    tm <- get_cell(row, "A")
    if (!grepl(tm_pattern, tm)) {
      tm <- ""
      for (value in row) {
        tm <- capture("TM\\s*#\\s*:?\\s*(TM[0-9]+-[0-9]+-[0-9]+)", value, TRUE)
        if (nzchar(tm)) break
      }
    }
    if (nzchar(tm)) {
      save_block()
      pending <- list(sample = tm, patient = "", sites = character(), dna = "")
    }
    if (is.null(pending)) next
    for (value in row) {
      if (!nzchar(pending$patient)) {
        pending$patient <- capture("MRN:\\s*\\(?([0-9]+)\\)?", value)
      }
      if (!nzchar(pending$dna)) {
        pending$dna <- capture("DNA\\s*#\\s*:?\\s*([A-Za-z0-9][A-Za-z0-9-]*)", value, TRUE)
      }
      matches <- gregexpr("\\bSource\\s*:\\s*[^\\r\\n(]+", value,
        perl = TRUE, ignore.case = TRUE)
      sources <- regmatches(value, matches)[[1L]]
      for (source in sources) {
        source <- sub("^.*?Source\\s*:\\s*", "", source, perl = TRUE, ignore.case = TRUE)
        source <- trimws(gsub("[^a-z0-9]+", " ", tolower(source)))
        site <- NA_character_
        if (grepl("^(pb|peripheral blood( specimen| sample)?)$", source)) {
          site <- "Peripheral blood"
        } else if (grepl("^(bm|bma|bone marrow( aspirate)?( specimen| sample)?)$", source)) {
          site <- "Bone marrow aspirate"
        }
        if (!is.na(site)) pending$sites <- union(pending$sites, site)
      }
    }
  }
  save_block()
  result <- list()
  seen <- character()
  for (row in read_sheet("DNA")) {
    tm <- get_cell(row, "B")
    dna <- get_cell(row, "C")
    if (!grepl(tm_pattern, tm) || !nzchar(dna) || dna == "DNA #" || tm %in% seen) next
    seen <- c(seen, tm)
    block <- epic[[tm]]
    patient <- if (!is.null(block) && nzchar(block$patient)) block$patient else NA_character_
    site <- if (!is.null(block) && length(block$sites) == 1L) block$sites else NA_character_
    dna_id <- paste(tm, dna, sep = "-")
    if (!is.null(block) && nzchar(block$dna) && block$dna != dna) {
      warning("EPIC DNA # differs from DNA sheet for ", tm, "; using DNA sheet identifier", call. = FALSE)
    }
    result[[length(result) + 1L]] <- list(sample = tm, patient = patient,
      primary_site = site, sample_alias = dna_id)
  }
  for (tm in setdiff(names(epic), seen)) {
    warning("EPIC TM ", tm, " is not on the DNA sheet; skipping", call. = FALSE)
  }
  if (!length(result)) {
    return(data.table::data.table(sample = character(), patient = character(),
      primary_site = character(), sample_alias = character()))
  }
  data.table::rbindlist(result)
}
