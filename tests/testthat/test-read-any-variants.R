test_that("MAF, TSV and CSV standardize coordinates and retain annotations", {
    root <- tempfile()
    dir.create(root)
    on.exit(unlink(root, recursive = TRUE))
    cases <- list(
        maf = c("#version 2.4", "", "Chromosome\tStart_Position\tEnd_Position\tReference_Allele\tTumor_Seq_Allele1\tTumor_Seq_Allele2\tHugo_Symbol",
                "1\t10\t11\tAT\tAT\t-\tGENE1", "X\t20\t20\tA\tG\tA\tGENE2"),
        tsv = c("# caller metadata", "CHROM\tPOS\tREF\tALT\tannotation", "1\t10\tAT\tA\tdeletion", "X\t20\tA\tG\tSNV"),
        csv = c("chr,position,ref_allele,alt_allele,Strand,note", "1,10,AT,A,+,\"two, words\"", "X,20,A,G,.,SNV")
    )
    for (format in names(cases)) {
        path <- file.path(root, paste0("variants with spaces.", format))
        writeLines(cases[[format]], path)
        compressed <- paste0(path, ".GZ")
        connection <- gzfile(compressed, "wt")
        writeLines(cases[[format]], connection)
        close(connection)
        for (input in c(path, compressed)) {
            variants <- read_any_variants(input)
            expect_s3_class(variants, "data.table")
            expect_identical(names(variants)[1:6], c("seqnames", "start", "end", "strand", "REF", "ALT"))
            expect_identical(variants$seqnames, c("1", "X"))
            expect_identical(variants$start, c(10L, 20L))
            expect_identical(variants$end, c(11L, 20L))
            expect_identical(variants$REF, c("AT", "A"))
            expect_identical(variants$ALT, if (format == "maf") c("-", "G") else c("A", "G"))
            if (format == "maf") expect_identical(variants$Hugo_Symbol, c("GENE1", "GENE2"))
            if (format == "tsv") expect_identical(variants$annotation, c("deletion", "SNV"))
            if (format == "csv") {
                expect_identical(variants$note, c("two, words", "SNV"))
                expect_identical(variants$strand, c("+", "*"))
            }
        }
    }
})

test_that("VCF retains records, INFO, genotype data and multiple alleles", {
    root <- tempfile()
    dir.create(root)
    on.exit(unlink(root, recursive = TRUE))
    header <- c("##fileformat=VCFv4.2", "##contig=<ID=1,length=1000>",
                "##FILTER=<ID=q10,Description=\"Low quality\">",
                "##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">",
                "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR")
    lines <- c(header, "1\t10\tone\tA\tC,G\t50\tPASS\tDP=12\tGT\t1/2",
               "1\t20\ttwo\tAT\tA\t5\tq10\tDP=8\tGT\t0/1",
               "1\t30\tthree\tA\t.\t.\tPASS\t.\tGT\t0/0")
    path <- file.path(root, "variants.vcf")
    writeLines(lines, path)
    compressed <- paste0(path, ".bgz")
    connection <- gzfile(compressed, "wt")
    writeLines(lines, connection)
    close(connection)
    unnamed <- file.path(root, "variant calls.txt")
    writeLines(lines, unnamed)
    for (input in c(path, compressed, unnamed)) {
        variants <- read_any_variants(input, genome = "hg38", geno = "GT")
        expect_identical(variants$start, c(10L, 20L, 30L))
        expect_identical(variants$end, c(10L, 21L, 30L))
        expect_identical(variants$REF, c("A", "AT", "A"))
        expect_identical(variants$ALT[1:2], c("C,G", "A"))
        expect_identical(variants$FILTER, c("PASS", "q10", "PASS"))
        expect_equal(variants$DP, c(12L, 8L, NA_integer_))
        expect_identical(variants$GT_TUMOR, c("1/2", "0/1", "0/0"))
    }
    writeLines(header, path)
    empty <- read_any_variants(path)
    expect_identical(empty$start, integer())
    expect_identical(empty$ALT, character())
})

test_that("in-memory tables, GRanges and RDS preserve rows without mutating input", {
    input <- data.table::data.table(Chromosome = c("chr2", "chr1"),
        Start_Position = c(20, 10), Reference_Allele = c("-", "AA"),
        Tumor_Seq_Allele1 = c("TT", "A"), annotation = c("insert", "delete"))
    before <- data.table::copy(input)
    result <- read_any_variants(input)
    expect_identical(input, before)
    expect_identical(result$seqnames, c("2", "1"))
    expect_identical(result$end, c(20L, 11L))
    expect_identical(result$ALT, c("TT", "A"))
    expect_equal(read_any_variants(as.data.frame(input)), result)
    gr <- GenomicRanges::GRanges(seqnames = c("chr2", "chr1"),
        ranges = IRanges::IRanges(c(20L, 10L), c(20L, 11L)), strand = c("-", "+"))
    gr$REF <- Biostrings::DNAStringSet(c("A", "AA"))
    gr$ALT <- Biostrings::DNAStringSetList(c("C", "G"), "A")
    gr$annotation <- c("multi", "delete")
    table <- read_any_variants(gr)
    expect_identical(table$ALT, c("C,G", "A"))
    expect_identical(table$strand, c("-", "+"))
    expect_identical(table$annotation, c("multi", "delete"))
    expect_s4_class(gr$ALT, "DNAStringSetList")
    path <- tempfile(fileext = ".rds")
    on.exit(unlink(path))
    saveRDS(gr, path)
    expect_equal(read_any_variants(path), table)
    saveRDS(input, path)
    expect_equal(read_any_variants(path), result)
    empty <- read_any_variants(input[0])
    expect_identical(empty$seqnames, character())
    expect_identical(empty$end, integer())
    expect_identical(empty$ALT, character())
})

test_that("invalid inputs fail clearly rather than dropping or rounding variants", {
    input <- data.frame(chr = "1", pos = 10, REF = "A", ALT = "G")
    expect_error(read_any_variants(NULL), "variants must be")
    expect_error(read_any_variants(character()), "single non-missing")
    expect_error(read_any_variants(NA_character_), "single non-missing")
    expect_error(read_any_variants(c("a", "b")), "single non-missing")
    expect_error(read_any_variants(tempfile()), "does not exist")
    expect_identical(read_any_variants(input[, c("chr", "pos", "REF")])$ALT, NA_character_)
    for (position in list(NA, 0, -1, 1.5, Inf, "bad", 2147483648)) {
        input$pos <- position
        expect_error(read_any_variants(input), "integer coordinates")
    }
    input$pos <- 10
    input$end <- 9
    expect_error(read_any_variants(input), "at least start")
    input$end <- 10
    input$chr <- NA_character_
    expect_error(read_any_variants(input), "seqnames")
    input$chr <- "1"
    input$strand <- "forward"
    expect_error(read_any_variants(input), "strand")
    path <- tempfile()
    on.exit(unlink(path))
    writeLines(c("# metadata only", ""), path)
    expect_error(read_any_variants(path), "no header")
})

test_that("locus inference examines three rows and retains non-variant rows", {
    input <- data.table::data.table(sample = c("control", "A", "B", "C"),
        unexpected = c("negative", "chr3:38182025", "chr4:106164920-106164922", "chrX:100"),
        coding = c(NA, "c.610G>T", "c.3788G>A", "c.1A>C"))
    before <- data.table::copy(input)
    result <- read_any_variants(input)
    expect_identical(input, before)
    expect_identical(result$seqnames, c(NA_character_, "3", "4", "X"))
    expect_identical(result$start, c(NA_integer_, 38182025L, 106164920L, 100L))
    expect_identical(result$end, c(NA_integer_, 38182025L, 106164922L, 100L))
    expect_identical(result$sample, input$sample)
    expect_identical(result$unexpected, input$unexpected)
    expect_true(all(is.na(result$REF)))
    expect_true(all(is.na(result$ALT)))
    expect_identical(result$strand, rep("*", 4L))
    expect_identical(read_any_variants(input[2])$start, 38182025L)
    input$unexpected <- c("negative", NA, "", "chrX:100")
    expect_error(read_any_variants(input), "Missing required variant columns")
})

test_that("locus ambiguity and invalid inferred ranges error; explicit coordinates win", {
    input <- data.frame(a = c("chr1:10", "chr2:20"), b = c("chr1:11", "chr2:21"))
    expect_error(read_any_variants(input), "Ambiguous locus columns.*a, b")
    input$seqnames <- c("chr5", "chr6")
    input$start <- c(50L, 60L)
    expect_identical(read_any_variants(input)$start, c(50L, 60L))
    expect_error(read_any_variants(data.frame(locus = "chr1:10-9")), "at least start")
    expect_error(read_any_variants(data.frame(locus = "chr1:0")), "integer coordinates")
    expect_error(read_any_variants(data.frame(locus = "chr1:2147483648")), "integer coordinates")
})

test_that("nucleotide allele pairs infer REF and ALT with explicit columns taking precedence", {
    input <- data.frame(chr = c("1", "2", "3", "4"), pos = 10:13,
        Genotype = c("G/T", "c/aa", ".", "0/1"), stringsAsFactors = FALSE)
    result <- read_any_variants(input)
    expect_identical(result$REF, c("G", "C", NA_character_, NA_character_))
    expect_identical(result$ALT, c("T", "AA", NA_character_, NA_character_))
    expect_identical(result$end, c(10L, 11L, 12L, 13L))

    explicit <- transform(input, REF = c("A", NA, "C", "T"), ALT = c("C", NA, "G", "A"))
    result <- read_any_variants(explicit)
    expect_identical(result$REF, explicit$REF)
    expect_identical(result$ALT, explicit$ALT)
    expect_error(read_any_variants(data.frame(chr = "1", pos = 1,
        first = "G/T", second = "A/C")), "Ambiguous genotype allele columns")
})

test_that("unique allele-pair guessing supports indels and invalid later values safely", {
    input <- data.frame(chr = c("1", "1", "1"), pos = 10:12,
        nucleotide_pair = c("Caa/C", "A/G", "1/0"), stringsAsFactors = FALSE)
    result <- read_any_variants(input)
    expect_identical(result$REF, c("CAA", "A", NA_character_))
    expect_identical(result$ALT, c("C", "G", NA_character_))
    expect_identical(result$end, c(12L, 11L, 12L))

    unsupported <- data.frame(chr = "1", pos = 1:2, Genotype = c("0|1", "1/2"))
    result <- read_any_variants(unsupported)
    expect_true(all(is.na(result$REF)))
    expect_true(all(is.na(result$ALT)))
})

test_that("point loci use inferred REF span while explicit ranges remain intact", {
    input <- data.frame(locus = c("chr1:10", "negative control", "chr2:20-22"),
        Genotype = c("CAA/C", NA, "A/T"), stringsAsFactors = FALSE)
    result <- read_any_variants(input)
    expect_identical(result$start, c(10L, NA_integer_, 20L))
    expect_identical(result$end, c(12L, NA_integer_, 22L))
    expect_identical(result$REF, c("CAA", NA_character_, "A"))
    expect_identical(result$ALT, c("C", NA_character_, "T"))
})

test_that("complete original VCF columns normalize idempotently without losing MAF columns", {
    input <- data.table::data.table(Chromosome = c("chr1", "chr2"),
        Start_Position = c(900L, 901L), End_Position = c(900L, 901L),
        Reference_Allele = c("A", "A"), Tumor_Seq_Allele2 = c("T", "T"),
        vcf_pos = c(10L, 20L), vcf_ref = c("ACTT", "G"), vcf_alt = c("A", "T"),
        Hugo_Symbol = c("GENE1", "GENE2"))
    result <- read_any_variants(input)
    expect_identical(result$start, c(10L, 20L))
    expect_identical(result$end, c(13L, 20L))
    expect_identical(result$REF, c("ACTT", "G"))
    expect_identical(result$ALT, c("A", "T"))
    expect_identical(result$vcf_ref, input$vcf_ref)
    expect_identical(result$vcf_alt, input$vcf_alt)
    expect_identical(result$Start_Position, input$Start_Position)
    expect_identical(result$Reference_Allele, input$Reference_Allele)
    expect_equal(read_any_variants(result), result)
})

test_that("descriptive OncoKB MAF fields parse quoted tabs, newlines, quotes and Unicode", {
    path <- tempfile(fileext = ".maf")
    on.exit(unlink(path))
    summary <- "A quoted \"variant\"\twith detail\nand a café"
    description <- "Effect: \"likely\" pathogenic\twith newline\nand β"
    row <- paste0("1\t10\t10\tA\tA\tG\t001\t\"",
        gsub("\"", "\"\"", summary, fixed = TRUE), "\"\t\"",
        gsub("\"", "\"\"", description, fixed = TRUE), "\"")
    writeLines(c("#version 2.4", paste("Chromosome", "Start_Position", "End_Position",
        "Reference_Allele", "Tumor_Seq_Allele1", "Tumor_Seq_Allele2", "Tumor_Sample_Barcode",
        "VARIANT_SUMMARY", "MUTATION_EFFECT_DESCRIPTION", sep = "\t"), row), path,
        useBytes = TRUE)
    result <- read_any_variants(path)
    expect_identical(result$VARIANT_SUMMARY, summary)
    expect_identical(result$MUTATION_EFFECT_DESCRIPTION, description)
    expect_identical(result$Tumor_Sample_Barcode, "001")
})
