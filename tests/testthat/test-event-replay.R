test_that("replay recovers omitted coordinates without changing display fields", {
  schema <- list(format = "skilift-events-v1", columns = list(
    sample = list(column = "Sample", type = "character"),
    Variant_g = list(column = "change", type = "character"),
    Genome_Location = list(column = "location", type = "character")))
  mapping <- .event_replay_schema(schema)
  input <- data.frame(Sample = c("S1", "S2", "S3", "S4"),
    change = c("chr12:111885984-111885984 G>A", "22:23631808, 9:133729451",
      "\\N", "chr22:23631808-chr9:133729451"),
    location = c("12:1-2", "22:23631558-23632058,9:133729201-133729701",
      "chr1:10-20", "22:23631558-23632058,9:133729201-133729701"))
  events <- .event_replay_project(.event_replay_read(input, mapping), mapping)
  expect_identical(events$seqnames, c("12", "22", "1", "22"))
  expect_identical(events$start, c(111885984L, 23631808L, 10L, 23631808L))
  expect_identical(events$end, c(111885984L, 23631808L, 20L, 23631808L))
  expect_identical(events$Genome_Location, input$location)
  expect_identical(events$Variant_g[c(1, 2, 4)], input$change[c(1, 2, 4)])
  expect_identical(.event_replay_read(input[FALSE, ], mapping)[[".replay_start"]], integer())
})

test_that("replay fills only missing explicit coordinates and rejects invalid rescue", {
  schema <- list(format = "skilift-events-v1", columns = list(
    sample = list(column = "sample", type = "character"),
    seqnames = list(column = "seqnames", type = "character"),
    start = list(column = "start", type = "integer"),
    end = list(column = "end", type = "integer"),
    Variant_g = list(column = "Variant_g", type = "character"),
    Genome_Location = list(column = "Genome_Location", type = "character")))
  mapping <- .event_replay_schema(schema)
  input <- data.frame(sample = "S1", seqnames = "2", start = "11", end = "\\N",
    Variant_g = "1:10-20 A>T", Genome_Location = "3:30-40")
  events <- .event_replay_project(.event_replay_read(input, mapping), mapping)
  expect_identical(events$seqnames, "2")
  expect_identical(events$start, 11L)
  expect_identical(events$end, 20L)
  input$end <- "12"
  input$Variant_g <- "invalid"
  expect_identical(.event_replay_read(input, mapping)$end, 12L)
  input$end <- "\\N"
  expect_identical(.event_replay_read(input, mapping)$end, 40L)
  for (bad in c("1:0-1", "1:20-10", "1:2147483648-2147483648", "invalid", "\\N", "\\A")) {
    input$Genome_Location <- bad
    expect_error(.event_replay_read(input, mapping), "Cannot recover replay coordinates")
  }
  input$Genome_Location <- "1:1-2"
  expect_error(.event_replay_read(input, mapping), "Invalid recovered replay interval")
  schema$columns[c("seqnames", "start", "end", "Variant_g", "Genome_Location")] <- NULL
  expect_error(.event_replay_schema(schema), "coordinates or Variant_g/Genome_Location")
})

test_that("explicit events direct schema selects replay without a format marker", {
  root <- tempfile()
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  schema <- list(columns = list(
    sample = list(column = "sample", type = "character"),
    Variant_g = list(column = "Variant_g", type = "character"),
    type = list(column = "type", type = "character")))
  input <- data.frame(sample = "S1", Variant_g = "1:10-10 A>T", type = "SNV")
  cohort <- data.frame(sample = "S1", patient = "P1")
  input_path <- file.path(root, "arbitrary.csv")
  cohort_path <- file.path(root, "cohort.tsv")
  schema_path <- file.path(root, "arbitrary.json")
  data.table::fwrite(input, input_path)
  data.table::fwrite(cohort, cohort_path, sep = "\t")
  jsonlite::write_json(schema, schema_path, auto_unbox = TRUE)
  for (flag in c("--events_direct_schema", "--events-direct-schema")) {
    suppressWarnings(lift_cli_main(c("--cohort", cohort_path, "--direct-input", input_path,
      flag, schema_path, "--output-data-prefix", root, "--cohort-name", sub("^--", "", flag))))
    event <- jsonlite::fromJSON(file.path(root, sub("^--", "", flag), "S1", "filtered.events.json"))
    expect_identical(event$Variant_g, input$Variant_g)
    expect_identical(event$start, 10L)
  }
  expect_error(lift_cli(cohort, input, root, schema = schema, events_direct_schema = schema),
    "either schema or events_direct_schema")
  expect_error(lift_cli(cohort, input, root, events_direct_schema = schema, metadata_only = TRUE),
    "metadata-only")
  expect_error(lift_cli(cohort, input, root, events_direct_schema = schema, tier = "myeloseqer"),
    "replay cannot apply")
  expect_error(lift_cli(cohort, input, root, events_direct_schema = list(format = "other", columns = schema$columns)),
    "Unsupported")
  expect_error(lift_cli(cohort, input, root, events_direct_schema = list(sample = "sample")),
    "columns schema")
})

test_that("CLI exports replayable final events with fields and sample order intact", {
  root <- tempfile()
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE))

  cohort <- data.frame(sample = c("S1", "S2", "S3"), patient = c("P1", "P2", "P3"),
    stringsAsFactors = FALSE)
  variants <- data.frame(
    sample = c("S1", "S1", "S2"),
    Locus = c("chr1:10", "chr22:23631808-chr9:133729451", "chr1:20"),
    REF = c("A", "A", "A"), ALT = c("T", "T", "T"),
    Genes = c("G1", "BCR(13)::ABL1(2)", "G2"), Transcript = rep("TX1", 3),
    icon_class = c("pathogenic", NA_character_, NA_character_),
    icon_desc = c("Dotted annotation", NA_character_, NA_character_),
    icon_score = c(0.5, NA_real_, NA_real_),
    flag = FALSE, amount = 0, empty_text = "", na_text = "NA", slash_sentinel = "\\N",
    comment = c("comma, quote \" and\nembedded newline", "fusion detail", "second sample"),
    shared = c("left-SNV", "left-fusion", "left-S2"), check.names = FALSE)
  event_schema_path <- file.path(root, "input-event-schema.json")
  jsonlite::write_json(list(
    sample = "sample", Locus = "Variant_g", Genes = "gene",
    icon_class = "DottedIcon.class", icon_desc = "DottedIcon.desc",
    icon_score = "DottedIcon.score", flag = "flag", amount = "amount",
    empty_text = "empty_text", na_text = "na_text", slash_sentinel = "slash_sentinel",
    comment = "comment", REF = "REF", ALT = "ALT"), event_schema_path, auto_unbox = TRUE)

  description <- "comma, quoted \" description\nwith a second line"
  annotation <- data.frame(seqnames = "1", start = 10L, end = 10L, REF = "A", ALT = "T",
    Transcript = "TX1", pred = "P", confidence = NA_real_, shared = "right-S1",
    description = description, stringsAsFactors = FALSE)
  annotation_schema <- list(
    schema = list(seqnames = "seqnames", start = "start", end = "end", REF = "REF",
      ALT = "ALT", Transcript = "transcript"),
    left_schema = list(Transcript = "transcript"),
    columns = list(
      NativeIcon = list(viewType = "class-icon", inputs = list(pred = "pred", ref = "REF",
        alt = "ALT", score = "confidence"), mapping = list(
          inputs = list(pred = "prediction", ref = "REF", alt = "ALT", score = "confidence"),
          score = list(input = "score"), rules = list(list(
            when = list(list(input = "pred", equals = "P")), class = "pathogenic", desc = description)))),
      shared = "shared", description = "annotation_description"))

  first <- file.path(root, "first")
  suppressWarnings(lift_cli(cohort, variants, first, schema = event_schema_path,
    annotations = list(list(input = annotation, schema = annotation_schema))))
  event_csv <- file.path(first, "output_events.csv")
  generated_schema <- file.path(first, "output_events.schema.json")
  expect_true(file.exists(event_csv))
  expect_true(file.exists(generated_schema))

  replay_prefix <- file.path(root, "replay-prefix")
  replay_cohort <- file.path(first, "output_cohort.tsv")
  suppressWarnings(lift_cli_main(c("--cohort", replay_cohort,
    "--direct-input", event_csv, "--output-data-prefix", replay_prefix,
    "--cohort-name", "replay", "--sample-column", "sample",
    "--event-schema", generated_schema)))
  replay <- file.path(replay_prefix, "replay")
  read_events <- function(directory, sample) {
    jsonlite::fromJSON(file.path(directory, sample, "filtered.events.json"), simplifyVector = FALSE)
  }
  for (sample in cohort$sample) {
    expect_identical(read_events(replay, sample), read_events(first, sample), info = sample)
  }

  events <- read_events(first, "S1")
  expect_length(events, 2L)
  expect_identical(vapply(events, `[[`, character(1), "sample"), c("S1", "S1"))
  expect_identical(events[[1]]$gene, "G1")
  expect_identical(events[[1]]$flag, FALSE)
  expect_equal(events[[1]]$amount, 0)
  expect_identical(events[[1]]$empty_text, "")
  expect_identical(events[[1]]$na_text, "NA")
  expect_identical(events[[1]]$slash_sentinel, "\\N")
  expect_identical(events[[1]]$comment, variants$comment[1])
  expect_identical(events[[1]]$seqnames, "1")
  expect_identical(events[[1]]$start, 10L)
  expect_identical(events[[1]]$end, 10L)
  expect_identical(events[[1]]$REF, "A")
  expect_identical(events[[1]]$ALT, "T")
  expect_identical(events[[1]]$DottedIcon$class, "pathogenic")
  expect_identical(events[[1]]$annotation_description, description)
  expect_identical(events[[1]]$NativeIcon$class, "pathogenic")
  expect_null(events[[1]]$NativeIcon$score)
  expect_identical(events[[1]]$NativeIcon$desc, description)
  expect_true(all(c("class", "desc", "score") %in% names(events[[1]]$NativeIcon)))
  expect_identical(events[[1]]$shared___x, "left-SNV")
  expect_identical(events[[1]]$shared___y, "right-S1")
  expect_identical(events[[2]]$gene, "BCR(13)::ABL1(2)")
  expect_identical(events[[2]]$fusion_genes, "BCR(13)::ABL1(2)")
  expect_identical(events[[2]]$Variant_g, "22:23631808, 9:133729451")
  expect_identical(events[[2]]$Variant, "22:23631808, 9:133729451")
  expect_identical(events[[2]]$Genome_Location,
    "22:23631558-23632058,9:133729201-133729701")
  expect_identical(events[[2]]$fusion_gene_coords,
    "22:23631558-23632058,9:133729201-133729701")
  expect_length(events[[2]]$NativeIcon, 0L)
  expect_identical(events[[2]]$DottedIcon, structure(list(), names = character()))
  expect_identical(read_events(first, "S2")[[1]]$DottedIcon, structure(list(), names = character()))
  expect_identical(read_events(first, "S2")[[1]]$NativeIcon, structure(list(), names = character()))
  expect_identical(read_events(first, "S3"), list())

  # Exercise omitted-coordinate rescue through the CLI, including a fusion.
  minimal_schema <- jsonlite::fromJSON(generated_schema, simplifyVector = FALSE)
  minimal_schema$columns[c("seqnames", "start", "end")] <- NULL
  minimal_path <- file.path(root, "minimal-schema.json")
  jsonlite::write_json(minimal_schema, minimal_path, auto_unbox = TRUE)
  rescued <- file.path(root, "rescued")
  suppressWarnings(lift_cli(cohort, event_csv, rescued, schema = minimal_path))
  for (sample in cohort$sample) {
    expected <- read_events(first, sample)
    actual <- read_events(rescued, sample)
    for (row in seq_along(expected)) actual[[row]] <- actual[[row]][names(expected[[row]])]
    expect_identical(actual, expected, info = sample)
  }
})

test_that("event replay rejects annotation, tier, and post-hoc processing", {
  root <- tempfile()
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  cohort_path <- file.path(root, "cohort.csv")
  variants_path <- file.path(root, "variants.csv")
  schema_path <- file.path(root, "schema.json")
  data.table::fwrite(data.frame(sample = "S1", patient = "P1"), cohort_path)
  data.table::fwrite(data.frame(sample = "S1", chr = "1", pos = 1L, REF = "A", ALT = "T"),
    variants_path)
  jsonlite::write_json(list(sample = "sample"), schema_path, auto_unbox = TRUE)
  prefix <- file.path(root, "source-prefix")
  suppressWarnings(lift_cli_main(c("--cohort", cohort_path, "--direct-input", variants_path,
    "--output-data-prefix", prefix, "--cohort-name", "source", "--sample-column", "sample",
    "--event-schema", schema_path)))
  source <- file.path(prefix, "source")
  event_csv <- file.path(source, "output_events.csv")
  generated_schema <- file.path(source, "output_events.schema.json")
  replay_args <- c("--cohort", file.path(source, "output_cohort.tsv"), "--direct-input", event_csv,
    "--output-data-prefix", file.path(root, "rejected-prefix"), "--cohort-name", "rejected",
    "--sample-column", "sample", "--event-schema", generated_schema)
  expect_error(suppressWarnings(lift_cli_main(c(replay_args, "--tier", "myeloseqer"))),
    "replay|tier|not supported|unsupported")

  annotation_path <- file.path(root, "annotation.csv")
  annotation_schema_path <- file.path(root, "annotation-schema.json")
  data.table::fwrite(data.frame(seqnames = "1", start = 1L, end = 1L, REF = "A", ALT = "T"),
    annotation_path)
  jsonlite::write_json(list(schema = list(seqnames = "seqnames", start = "start", end = "end",
    REF = "REF", ALT = "ALT")), annotation_schema_path, auto_unbox = TRUE)
  expect_error(suppressWarnings(lift_cli_main(c(replay_args, "--input", annotation_path,
    "--schema", annotation_schema_path))), "replay|annotation|not supported|unsupported")
  expect_error(create_filtered_events_direct(event_csv, schema = generated_schema,
    post_hoc_modification = function(events) events), "replay|post.?hoc|not supported|unsupported")
  expect_error(create_filtered_events_direct(event_csv, schema = generated_schema,
    annotations = list(list(input = annotation_path, schema = annotation_schema_path)),
    post_hoc_modification = NULL), "replay|annotation|not supported|unsupported")
})

test_that("header-only event CSV and schema replay all-empty cohorts", {
  root <- tempfile()
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  cohort <- data.frame(sample = c("E1", "E2"), patient = c("P1", "P2"), stringsAsFactors = FALSE)
  variants <- data.frame(sample = character(), chr = character(), pos = integer(), REF = character(),
    ALT = character(), gene = character(), stringsAsFactors = FALSE)
  cohort_path <- file.path(root, "cohort.csv")
  variants_path <- file.path(root, "events.csv")
  schema_path <- file.path(root, "input-schema.json")
  data.table::fwrite(cohort, cohort_path)
  data.table::fwrite(variants, variants_path)
  jsonlite::write_json(list(sample = "sample", gene = "gene"), schema_path, auto_unbox = TRUE)
  prefix <- file.path(root, "source-prefix")
  suppressWarnings(lift_cli_main(c("--cohort", cohort_path, "--direct-input", variants_path,
    "--output-data-prefix", prefix, "--cohort-name", "source", "--sample-column", "sample",
    "--event-schema", schema_path)))
  source <- file.path(prefix, "source")
  event_csv <- file.path(source, "output_events.csv")
  expect_identical(nrow(data.table::fread(event_csv)), 0L)
  replay_prefix <- file.path(root, "replay-prefix")
  suppressWarnings(lift_cli_main(c("--cohort", file.path(source, "output_cohort.tsv"),
    "--direct-input", event_csv, "--output-data-prefix", replay_prefix, "--cohort-name", "replay",
    "--sample-column", "sample", "--event-schema",
    file.path(source, "output_events.schema.json"))))
  replay <- file.path(replay_prefix, "replay")
  for (sample in cohort$sample) {
    expect_identical(jsonlite::fromJSON(file.path(replay, sample, "filtered.events.json"),
      simplifyVector = FALSE), list())
  }
})

test_that("event replay retains nested arrays and mixed values across repeated exports", {
  root <- tempfile()
  dir.create(root)
  on.exit(unlink(root, recursive = TRUE))
  cohort <- data.frame(sample = c("S1", "S2"), patient = c("P1", "P2"))
  input <- data.table::data.table(sample = c("S1", "S2"), chr = "1", pos = c(1L, 2L))
  input$details <- list(list(flags = c(TRUE, FALSE), source = list(name = "x", missing = NULL)),
    list(source = structure(list(), names = character()), flags = list()))
  input$value <- list(0.125, "\\A")
  original <- file.path(root, "original")
  suppressWarnings(lift_cli(cohort, input, original, schema = c(details = "details", value = "value")))
  previous <- original
  canonical <- function(value) {
    if (!is.list(value)) return(value)
    if (!is.null(names(value))) value <- value[order(names(value))]
    lapply(value, canonical)
  }
  for (iteration in 1:2) {
    replay <- file.path(root, paste0("replay", iteration))
    suppressWarnings(lift_cli(cohort, file.path(previous, "output_events.csv"), replay,
      schema = file.path(previous, "output_events.schema.json"), mc.cores = 2L))
    for (sample in cohort$sample) {
      expected <- jsonlite::fromJSON(file.path(original, sample, "filtered.events.json"), simplifyVector = FALSE)
      actual <- jsonlite::fromJSON(file.path(replay, sample, "filtered.events.json"), simplifyVector = FALSE)
      expect_identical(canonical(actual), canonical(expected))
    }
    previous <- replay
  }
})
