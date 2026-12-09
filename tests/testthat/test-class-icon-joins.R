class_icon_mapping <- function() {
  list(inputs = list(pred = "prediction", ref = "REF", alt = "ALT", score = "confidence"),
    require_snv = TRUE, score = list(input = "score"), rules = list(
      list(when = list(list(input = "pred", equals = c("LP", "P"))),
        class = "pathogenic", desc = "Pathogenic"),
      list(when = list(list(input = "pred", equals = c("B", "LB"))),
        class = "benign", desc = "Benign"),
      list(when = list(list(input = "pred", equals = "A")),
        class = "na", desc = "Ambiguous")))
}

icon_records <- function(out) jsonlite::fromJSON(jsonlite::toJSON(out,
  dataframe = "rows", auto_unbox = TRUE, na = "null"), simplifyVector = FALSE)


test_that("class-icon maps exact AlphaMissense, SIFT and Polyphen codes without splitting values", {
  left <- data.table::data.table(chr = "1", pos = seq_len(10L), REF = "A",
    ALT = "T", Transcript = "TX1")
  right <- data.table::data.table(seqnames = rep("1", 10L), start = seq_len(10L),
    REF = "A", ALT = "T", Transcript = "TX1",
    am = c("LP", "P", "B", "LB", "A", "unknown", NA, "LP;P", "[\"LP\",\"P\"]", ""),
    sift = c("T", "D", "T", "D", "T", "D", NA, "T", "D", "T"),
    poly = c("B", "D", "P", "B", "D", "P", NA, "B", "D", "P"), confidence = seq(0.1, 1, .1))
  columns <- list(AlphaMissense = list(viewType = "class-icon",
      inputs = list(pred = "am", score = "confidence")),
    SIFT = list(viewType = "class-icon", inputs = list(pred = "sift")),
    Polyphen2_HVAR = list(viewType = "class-icon", inputs = list(pred = "poly")))
  out <- left_join_events(left, right, columns = columns)
  icons <- icon_records(out)
  expect_identical(icons[[1]]$AlphaMissense$class, "pathogenic")
  expect_identical(vapply(icons[1:5], function(x) x$AlphaMissense$desc, character(1)),
    c("Likely Pathogenic", "Pathogenic", "Benign", "Likely Benign", "Ambiguous"))
  expect_equal(icons[[1]]$AlphaMissense$score, .1)
  expect_identical(icons[[2]]$AlphaMissense$class, "pathogenic")
  expect_identical(icons[[3]]$AlphaMissense$class, "benign")
  expect_identical(icons[[4]]$AlphaMissense$class, "benign")
  expect_identical(icons[[5]]$AlphaMissense$class, "na")
  for (i in 6:10) expect_identical(icons[[i]]$AlphaMissense, structure(list(), names = character()))
  expect_identical(icons[[1]]$SIFT$class, "benign")
  expect_identical(icons[[2]]$SIFT$class, "pathogenic")
  expect_null(icons[[2]]$SIFT$score)
  expect_identical(icons[[7]]$SIFT, structure(list(), names = character()))
  expect_identical(icons[[1]]$Polyphen2_HVAR$class, "benign")
  expect_identical(icons[[2]]$Polyphen2_HVAR$desc, "Damaging")
  expect_identical(icons[[3]]$Polyphen2_HVAR$desc, "Likely Damaging")
  expect_identical(icons[[7]]$Polyphen2_HVAR, structure(list(), names = character()))
  text <- create_filtered_events_direct(left, annotations = list(echtvar = list(input = right, columns = columns)))
  expect_match(text, '"AlphaMissense": \\{\\}')
  expect_identical(jsonlite::fromJSON(text, simplifyVector = FALSE)[[1]]$AlphaMissense, icons[[1]]$AlphaMissense)
})

test_that("ordered regex rules honor first match and missing conditions consume output", {
  left <- data.table::data.table(chr = "1", pos = 1:3, REF = "A", ALT = "C", Transcript = "T")
  right <- data.table::data.table(seqnames = "1", start = 1:3, REF = "A", ALT = "C", Transcript = "T",
    text = c("benign and pathogenic", NA, "unrelated"))
  mapping <- list(inputs = list(label = "text"), rules = list(
    list(when = list(list(input = "label", regex = "benign")), class = "benign", desc = "First"),
    list(when = list(list(input = "label", regex = "pathogenic")), class = "pathogenic", desc = "Second"),
    list(when = list(list(input = "label", missing = TRUE)), missing = TRUE)))
  out <- left_join_events(left, right, columns = list(Icon = list(viewType = "class-icon", mapping = mapping)))
  icons <- icon_records(out)
  expect_identical(icons[[1]]$Icon$desc, "First")
  expect_identical(icons[[2]]$Icon, structure(list(), names = character()))
  expect_identical(icons[[3]]$Icon, structure(list(), names = character()))
})

test_that("Clinvar rules preserve ONC priority, cancer gating, conflict and missing semantics", {
  left <- data.table::data.table(chr = "1", pos = 1:8, REF = "A", ALT = "G", Transcript = "T")
  right <- data.table::data.table(seqnames = "1", start = 1:8, REF = "A", ALT = "G", Transcript = "T",
    onc = c("Benign", "Pathogenic", NA, NA, NA, NA, NA, "Pathogenic"),
    disease = c("cancer", "cancer", "MISSING", "UNKNOWN", "epilepsy", "cancer", "cancer", "cancer"),
    significance = c("Pathogenic", "Conflicting interpretations of pathogenicity", "Pathogenic", "Benign", "Conflicting interpretations", "Conflicting interpretations of pathogenicity", "Benign", "unknown"))
  out <- left_join_events(left, right, columns = list(Clinvar = list(viewType = "class-icon", mapping = "Clinvar",
    inputs = list(onc = "onc", disease = "disease", sig = "significance"))))
  icons <- icon_records(out)
  expect_identical(icons[[1]]$Clinvar$desc, "Benign (Onc)")
  expect_identical(icons[[2]]$Clinvar$desc, "Oncogenic")
  expect_identical(icons[[3]]$Clinvar, structure(list(), names = character()))
  expect_identical(icons[[4]]$Clinvar, structure(list(), names = character()))
  expect_identical(icons[[5]]$Clinvar$desc, "Not Cancer Related")
  expect_identical(icons[[6]]$Clinvar$desc, "Conflicting pathogenicity")
  expect_identical(icons[[7]]$Clinvar$class, "benign")
  expect_identical(icons[[8]]$Clinvar$class, "pathogenic")
})

test_that("class-icon scoring, custom input mapping and SNV requirement are explicit", {
  left <- data.table::data.table(chr = "1", pos = 1:3, REF = c("A", "AT", "N"),
    ALT = c("G", "A", "T"), Transcript = "T")
  right <- data.table::data.table(seqnames = "1", start = 1:3, REF = left$REF, ALT = left$ALT,
    Transcript = "T", caller = c("LP", "LP", "P"), numeric_score = c("0.25", "", NA))
  schema <- list(AlphaMissense = list(viewType = "class-icon", mapping = class_icon_mapping(),
      inputs = list(pred = "caller", score = "numeric_score")),
    Fixed = list(viewType = "class-icon", mapping = list(inputs = list(pred = "caller", ref = "REF", alt = "ALT"),
      require_snv = TRUE, score = list(value = -1), rules = list(list(when = list(list(input = "pred", equals = "LP")), class = "pathogenic", desc = "LP")))))
  out <- left_join_events(left, right, columns = schema)
  icons <- icon_records(out)
  expect_equal(icons[[1]]$AlphaMissense$score, .25)
  expect_equal(icons[[1]]$Fixed$score, -1)
  expect_identical(icons[[2]]$AlphaMissense, structure(list(), names = character()))
  expect_identical(icons[[2]]$Fixed, structure(list(), names = character()))
  expect_null(icons[[3]]$AlphaMissense$score)
  expect_true("score" %in% names(icons[[3]]$AlphaMissense))
  expect_identical(icons[[3]]$AlphaMissense$class, "pathogenic")
  right$numeric_score[1] <- "bad"
  expect_error(left_join_events(left, right, columns = schema), "score is not numeric")
})

test_that("class-icon annotations retain duplicate join expansion, order, and non-mutation", {
  left <- data.table::data.table(chr = "1", pos = c(2L, 1L, 3L), REF = "A", ALT = "G", Transcript = "T", id = 1:3)
  right <- data.table::data.table(seqnames = "1", start = c(1L, 1L, 2L), REF = "A", ALT = "G",
    Transcript = "T", pred = c("B", "P", "LP"), confidence = c(.1, .9, .8))
  before_left <- data.table::copy(left); before_right <- data.table::copy(right)
  schema <- list(AlphaMissense = list(viewType = "class-icon", mapping = class_icon_mapping(),
    inputs = list(pred = "pred")))
  out <- left_join_events(left, right, columns = schema)
  expect_identical(out$id, c(1L, 2L, 2L, 3L))
  expect_identical(left, before_left)
  expect_identical(right, before_right)
  empty_left <- left[0]
  expect_identical(nrow(left_join_events(empty_left, right, columns = schema)), 0L)
  expect_identical(nrow(left_join_events(left, right[0], columns = schema)), nrow(left))
  icons <- icon_records(out)
  expect_identical(icons[[2]]$AlphaMissense$class, "benign")
  expect_identical(icons[[3]]$AlphaMissense$class, "pathogenic")
  expect_length(icons[[4]]$AlphaMissense, 0L)
})

test_that("class-icon mapping JSON paths are resolved relative to CLI schema and coexist with numeric columns", {
  directory <- tempfile(); dir.create(directory)
  on.exit(unlink(directory, recursive = TRUE))
  schema_dir <- file.path(directory, "schemas"); dir.create(schema_dir)
  data_dir <- file.path(directory, "catalog"); dir.create(data_dir)
  writeLines(jsonlite::toJSON(list(AlphaMissense = class_icon_mapping(),
    Other = list(inputs = list(pred = "unused"))), auto_unbox = TRUE), file.path(schema_dir, "rules.json"))
  variants <- data.frame(sample = c("S1", "S1"), chr = "1", pos = 1:2, REF = "A", ALT = "G",
    Transcript = c("TX1", "TX2"), dbNSFP_AlphaMissense_pred = c("LP", "B"),
    confidence = c(.9, .1), echtvar_gnomad_211_af = c(-1, 0.125), stringsAsFactors = FALSE)
  cohort_path <- file.path(directory, "cohort.csv"); variants_path <- file.path(directory, "variants.csv")
  data.table::fwrite(data.frame(sample = "S1", patient = "P1"), cohort_path)
  data.table::fwrite(variants, variants_path)
  right_path <- file.path(directory, "right.tsv")
  data.table::fwrite(variants, right_path, sep = "\t")
  catalog_path <- file.path(data_dir, "datasets.json")
  writeLines("[]", catalog_path)
  descriptor <- list(schema = list(seqnames = "seqnames", start = "start", end = "end",
    REF = "REF", ALT = "ALT", Transcript = "transcript"),
    columns = list(AlphaMissense = list(viewType = "class-icon", mapping = "rules.json",
        inputs = list(pred = "dbNSFP_AlphaMissense_pred")),
      dbNSFP_AlphaMissense_pred = "raw_prediction",
      `gnomAD AF` = list(column = "echtvar_gnomad_211_af", viewType = "formatted-number", missing = -1)))
  descriptor_path <- file.path(schema_dir, "annotation.json")
  jsonlite::write_json(descriptor, descriptor_path, auto_unbox = TRUE)
  suppressWarnings(lift_cli_main(c("--cohort", cohort_path, "--direct-input", variants_path,
    "--output-data-prefix", data_dir, "--cohort-name", "trial", "--event-schema",
    '{"Transcript":"transcript_id"}', "--datasets-json", catalog_path,
    "--input", right_path, "--schema", descriptor_path)))
  events <- jsonlite::fromJSON(file.path(data_dir, "trial", "S1", "filtered.events.json"), simplifyVector = FALSE)
  expect_identical(events[[1]]$AlphaMissense$class, "pathogenic")
  expect_identical(events[[1]]$transcript_id, "TX1")
  expect_identical(events[[1]]$`gnomAD AF`, NULL)
  expect_identical(events[[1]]$raw_prediction, "LP")
  expect_equal(events[[2]]$`gnomAD AF`, .125)
  catalog <- jsonlite::fromJSON(catalog_path, simplifyVector = FALSE)
  columns <- catalog[[1]]$optionalFilteredEventsColumns
  frequency <- columns[[which(vapply(columns, `[[`, character(1), "id") == "gnomad_af")]]
  expect_identical(frequency$dataIndex, "echtvar_gnomad_211_af")
  expect_identical(frequency$rendererProps$format, ".2%")
})

test_that("numeric defaults fill missing tokens and unmatched annotations without replacing frequencies", {
  left <- data.table::data.table(chr = "1", pos = 1:6, ALT = "T", Transcript = "TX")
  right <- data.table::data.table(chr = "1", pos = 1:5, ALT = "T", Transcript = "TX",
    af = c("-1", "", NA_character_, "0", "0.125"))
  descriptor <- list(column = "af", viewType = "formatted-number", missing = list(-1, ""), default = 0)
  out <- left_join_events(left, right, columns = list(gnomad_af = descriptor, af = "raw_af"))
  expect_identical(out$gnomad_af, c(0, 0, 0, 0, 0.125, 0))
  expect_identical(out$raw_af, c(right$af, NA_character_))
  descriptor$default <- NULL
  expect_identical(left_join_events(left, right, columns = list(gnomad_af = descriptor))$gnomad_af,
    c(NA_real_, NA_real_, NA_real_, 0, 0.125, NA_real_))
  for (invalid in list("0", NA_real_, Inf, c(0, 1))) {
    descriptor$default <- invalid
    expect_error(left_join_events(left, right, columns = list(gnomad_af = descriptor)), "default")
  }
})

test_that("invalid class-icon rule schemas, regexes, inputs, and output collisions fail", {
  left <- data.table::data.table(chr = "1", pos = 1L, REF = "A", ALT = "G", Transcript = "T")
  right <- data.table::data.table(seqnames = "1", start = 1L, REF = "A", ALT = "G", Transcript = "T", pred = "LP")
  bad_mappings <- list(
    list(inputs = list(pred = "pred"), rules = list(list(when = list(list(input = "pred", regex = "[")), class = "x"))),
    list(inputs = list(pred = "missing"), rules = list(list(when = list(list(input = "pred", equals = "LP")), class = "pathogenic", desc = "P"))),
    list(inputs = list(pred = "pred"), rules = list(list(when = list(list(input = "pred", equals = "LP")))))
  )
  for (mapping in bad_mappings) expect_error(suppressWarnings(left_join_events(left, right[0],
    columns = list(X = list(viewType = "class-icon", mapping = mapping)))))
  expect_error(left_join_events(left, right, columns = list(
    pred = "X", X = list(viewType = "class-icon", mapping = "SIFT", inputs = list(pred = "pred")))), "unique")
  duplicate_outputs <- stats::setNames(list("pred", "pred"), c("raw", "raw"))
  expect_error(left_join_events(left, right, columns = duplicate_outputs))
  expect_error(left_join_events(left, right, columns = list(Unknown = list(viewType = "class-icon"))), "key or file not found")
  catalog <- tempfile(fileext = ".json"); on.exit(unlink(catalog))
  jsonlite::write_json(list(Other = class_icon_mapping()), catalog, auto_unbox = TRUE)
  expect_error(left_join_events(left, right, columns = list(Absent = list(viewType = "class-icon", mapping = catalog))), "rule key not found")
})

test_that("legacy echtvar parser uses shared objects and preserves optional scores", {
  table <- data.table::as.data.table(stats::setNames(rep(list("UNKNOWN"), length(echtvar_vcf_fields)), echtvar_vcf_fields))
  table[, `:=`(vcf_ref = "A", vcf_alt = "T", dbNSFP_AlphaMissense_pred = "LP", dbNSFP_AlphaMissense_score = .9971,
    dbNSFP_SIFT_pred = "D", dbNSFP_Polyphen2_HVAR_pred = "P", clinvar_CLNDN = "leukemia", clinvar_CLNSIG = "Pathogenic")]
  out <- icon_records(parse_echtvar_oncotable(data.table::copy(table)))[[1]]
  expect_identical(out$AlphaMissense, list(class = "pathogenic", score = .9971, desc = "Likely Pathogenic"))
  expect_identical(out$SIFT, list(class = "pathogenic", desc = "Damaging"))
  expect_identical(out$Polyphen2_HVAR, list(class = "pathogenic", desc = "Likely Damaging"))
  expect_equal(out$Clinvar, list(class = "pathogenic", score = -1, desc = "Pathogenic"))
  table[, dbNSFP_SIFT_score := .02]
  expect_equal(parse_echtvar_oncotable(table)$SIFT[[1]]$score, .02)
})

test_that("generic packaged annotation schema resolves all catalog records", {
  descriptor <- jsonlite::fromJSON(system.file("extdata", "annotation-schema.json",
    package = "Skilift", mustWork = TRUE), simplifyVector = FALSE)
  right <- data.table::data.table(chr = "1", pos = 1L, REF = "A", ALT = "T", transcript = "TX",
    dbNSFP_AlphaMissense_pred = "LP", dbNSFP_AlphaMissense_score = .9,
    dbNSFP_SIFT_pred = "D", dbNSFP_Polyphen2_HVAR_pred = "P", clinvar_ONC = "UNKNOWN",
    clinvar_CLNDN = "leukemia", clinvar_CLNSIG = "Pathogenic", gnomad_211_af = -1)
  left <- right[, .(chr, pos, REF, ALT, transcript)]
  out <- left_join_events(left, right, columns = descriptor$columns)
  expect_identical(out$AlphaMissense[[1]]$desc, "Likely Pathogenic")
  expect_identical(out$SIFT[[1]]$desc, "Damaging")
  expect_identical(out$Polyphen2_HVAR[[1]]$desc, "Likely Damaging")
  expect_identical(out$Clinvar[[1]]$desc, "Pathogenic")
  expect_true(is.na(out$echtvar_gnomad_211_af))
  expect_equal(out$echtvar_gnomad_211_af_raw, -1)
  renamed <- left_join_events(left, right, columns = list(Custom = list(viewType = "class-icon", mapping = "SIFT")))
  expect_identical(renamed$Custom, out$SIFT)
})
