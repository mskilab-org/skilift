#' @title process_gencode
#' @description
#'
#' Helper script to process gencode parameter
#'
#' @param gencode path to gencode file. Gencode file must be either rds or some format accepted by rtracklayer::import (e.g. GTF) with just a single entry for each gene (so gencode entries for each gene are collapse to a single range). The input could be .gtf or .rds with GRanges object, or a GRanges object i.e. resulting from importing the (appropriate) GENCODE .gtf via rtracklayer, note: this input is only used in CNA to gene mapping.
#' @return gencode_gr GRanges
#' @author Marcin Imielinski
#' @export
process_gencode <- function(gencode = NULL, assembly = NULL, seqlevelsstyle = "NCBI") {
  is_null = is.null(gencode)
  
  if (is_null) {
    gencode = get_default_gencode(assembly = assembly)
    is_null = is.null(gencode)
  }
  
  if (is_null) stop("No default gencode found, file must be provided")

  is_character = is.character(gencode)
  is_len_one = NROW(gencode) == 1
  is_not_valid = is_character && ! NROW(gencode) == 1
  is_na = is_len_one && (is.na(gencode) || gencode %in% c("NA", base::nullfile()))
  is_possible_path = is_character && is_len_one && !is_na
  is_existent_path = is_possible_path && file.exists(gencode)
  is_rds = is_possible_path && grepl(".rds$", gencode)
  is_gff = is_possible_path && grepl(".gtf(.gz){0,}$|.gff([0-9]){0,}(.gz){0,}$", gencode)
  
  if (is_existent_path && is_rds) {
    gencode <- readRDS(gencode)
  } else if (is_existent_path && is_gff) {
    gencode <- rtracklayer::import(gencode)
    
  } else if (is_existent_path) {
    gencode = data.table::fread(gencode)
    gencode = tryCatch(
      gUtils::dt2gr(gencode),
      error = function(e) "ERR"
    )
    if (identical(gencode, "ERR")) {
      gencode = tryCatch(
        as(gencode, "GRanges"),
        error = function(e) NULL
      )
    }
  } else if (is_character && is_len_one) {
    stop("Path provided does not exist": gencode)
  } else if (is_not_valid) {
    stop("Path provided must be a length one string")
  }

  is_granges = inherits(gencode, "GRanges")
  if (!is_granges) stop("gencode must be read in as, provided as, or coercible to a GRanges")

  GenomeInfoDb::seqlevelsStyle(gencode) = seqlevelsstyle

  return(gencode)
}

#' Default gencode paths
#' 
#' Provided as an exported variable
#' 
#' Providing gencode defaults as a variable exposed to user
#' @export 
GENCODE_DEFAULTS = list(
  hg19 = "~/DB/GENCODE/gencode.v19.annotation.gtf.nochr.rds",
  hg38 = "~/DB/GENCODE/hg38/v29/gencode.v29.annotation.nochr.rds"
)

#' Get default gencode
#' 
#' Function to grab default gencode
#' 
#' Use environment variables
#' GENCODE_PATH
#' DEFAULT_ASSEMBLY
#' To get appropriate gencode and
#' assign it to a package level variable.
#' @export 
get_default_gencode = function(gencode_path_defaults = Skilift::GENCODE_DEFAULTS, assembly = NULL) {
  gencode_path_env = Sys.getenv("GENCODE_PATH")
  gencode_dir_env = Sys.getenv("GENCODE_DIR")
  
  is_assembly_arg_provided = !is.null(assembly)
  is_assembly_arg_character = is.character(assembly)
  is_assembly_arg_legit = (
    is_assembly_arg_provided
    && is_assembly_arg_character 
    && NROW(assembly) == 1 
  )
  if (is_assembly_arg_legit) assembly = tolower(assembly)
  is_assembly_arg_valid = is_assembly_arg_legit && all(assembly %in% c("hg19", "hg38", "grch37", "grch38"))
  default_assembly = assembly
  if (!is_assembly_arg_valid) {
    default_assembly = tolower(Sys.getenv("DEFAULT_ASSEMBLY"))
  }
  
  is_assembly_valid = all(default_assembly %in% c("", "hg19", "hg38", "grch37", "grch38"))
  is_assembly_provided = nzchar(default_assembly)
  
  if (!is_assembly_valid) {
    stop("Assembly must be one of: hg19, hg38, GRCh37, or GRCh38")
  }

  if (!is_assembly_provided) {
    message("No default assembly found, using GRCh37/hg19")
    default_assembly = "hg19"
  }

  remap_assembly = list(
    c("grch37", "hg19"),
    c("grch38", "hg38")
  )

  for (x in remap_assembly) {
    default_assembly[default_assembly == x[1]] = x[2]
  }
  
  is_gencode_path_provided = nzchar(gencode_path_env)
  is_gencode_path_existent = file.exists(gencode_path_env)

  is_gencode_dir_provided = nzchar(gencode_dir_env)
  is_gencode_dir_existent = dir.exists(gencode_dir_env)

  gencode_paths_to_parse = gencode_path_defaults[[default_assembly]]

  is_gencode_default_existent_locally = file.exists(gencode_paths_to_parse)
  gencode_paths = gencode_paths_to_parse[is_gencode_default_existent_locally]
  is_any_gencode_default_existent_locally = NROW(gencode_paths) > 0

  output_gencode_path = NULL

  if (is_gencode_path_provided && is_gencode_path_existent) {
    output_gencode_path = gencode_path_env
    message("GENCODE_PATH environment variable found: ", output_gencode_path)
  }

  is_output_null = is.null(output_gencode_path)
  
  if (is_output_null && is_gencode_dir_provided && is_gencode_dir_existent) {
    output_gencode_path = file.path(gencode_dir_env, basename(gencode_paths_to_parse))
    is_gencode_dir_path_existent = file.exists(output_gencode_path)
    if (!is_gencode_dir_path_existent) {
      message("GENCODE_DIR provided, but default gencode path could not be found: ", output_gencode_path)
      output_gencode_path = NULL
    } else {
      message("GENCODE_DIR provided, and default path found: ", output_gencode_path)
    }
  }

  is_output_null = is.null(output_gencode_path)

  if (is_output_null && is_any_gencode_default_existent_locally) {
    output_gencode_path = gencode_paths[1]
    message("Using gencode path as default: ", output_gencode_path)
  }

  return(output_gencode_path)
}

#' @title process_cytoband
#' @description
#'
#' Helper script to process cytoband
#'
#' @param cytoband path to cytoband file provided by UCSC
#' @return GenomicRanges::GRanges object
#' @author Kevin Hadi
process_cytoband <- function(cyto = NULL, coarse = FALSE) {
  if (is.null(cyto)) {
    cyto <- system.file("extdata", "data", "cytoband.rds", package = "Skilift")
    warning("Using default cytoband, hg19")
    cyto <- readRDS(cyto)
    return(cyto)
  } else if (is.character(cyto)) {
    if (grepl(".rds$", cyto)) {
      cyto <- readRDS(cyto)
      return(cyto)
    } else {
      cyto <- data.table::fread(cyto)
    }
  }

  names(cyto) <- c("seqnames", "start", "end", "band", "stain")
  isZeroStart <- any(cyto[, length(intersect(start, end)), by = seqnames]$V1 > 0) || any(cyto$start == 0)
  if (isZeroStart) cyto$start <- cyto$start + 1
  cyto <- gUtils::dt2gr(cyto)
  GenomeInfoDb::seqlevelsStyle(cyto) <- "NCBI"
  cyto$chrom_name <- as.character(seqnames(cyto))
  pasteband <- cyto$band
  if (coarse) {
    pasteband <- gsub("\\.[0-9]+", "", cyto$band)
  }
  # cyto$rough_band = gsub("\\.[0-9]+", "", cyto$band)
  cyto$chromband <- paste(
    cyto$chrom_name,
    pasteband,
    sep = ""
  )
  return(cyto)
}

eNROW = function (x) {
    return(vapply(x, NROW, integer(1)))
}

coalesce = function (..., bads = NA, bads.x = NULL, bads.y = NULL, r2l = FALSE, 
    fromLast = FALSE, opposite = TRUE, comparefun = NULL, remove.empty = TRUE) 
{
    lst = list(...)
    lens = eNROW(lst)
    maxlen = max(lens)
    if (length(unique(lens)) > 1) 
        lst = lapply(lst, function(x) rep(x, length.out = maxlen))
    if (remove.empty) 
        lst = lst[eNROW(lst) > 0]
    if (!length(bads) && !length(bads.x) && !length(bads.y)) 
        stop("You gotta set one of bads, bads.x, or bads.y")
    if ({
        length(bads.x) && length(bads.y)
    }) {
        message("bads.x and bads.y both set explicitly")
        message("setting opposite to FALSE")
        opposite = FALSE
    }
    anytrue = function(vec) rep(TRUE, length.out = length(vec))
    if (isTRUE(bads) || !length(bads)) {
        message("bads set to NULL or TRUE")
        message("setting opposite to FALSE")
        bads = anytrue
        opposite = FALSE
    }
    if (opposite) {
        yfun = get("!", mode = "function")
    }
    else {
        yfun = get("identity", mode = "function")
    }
    if (!length(bads.x)) 
        bads.x = bads
    if (!length(bads.y)) 
        bads.y = bads
    dofun = function(x, y) {
        if (is.function(bads.x)) 
            badsx = which(bads.x(x))
        else badsx = which(x %in% bads.x)
        if (is.function(bads.y)) 
            nbadsy = which(yfun(bads.y(y)))
        else nbadsy = which(yfun(y %in% bads.y))
        ix = intersect(badsx, nbadsy)
        return(replace(x, ix, rep(y[ix], length.out = length(ix))))
    }
    if (is.null(comparefun)) {
        if (!r2l) 
            return(Reduce(function(x, y) dofun(x, y), lst, right = fromLast))
        else return(Reduce(function(x, y) dofun(y, x), lst, right = fromLast))
    }
    else {
        yfun = get("identity", mode = "function")
        if (!r2l) {
            return(Reduce(function(x, y) {
                if (is.function(bads.x)) badsx = which(bads.x(x)) else badsx = which(x %in% 
                  bads.x)
                if (is.function(bads.y)) nbadsy = which(yfun(bads.y(y))) else nbadsy = which(yfun(y %in% 
                  bads.y))
                lg = which(comparefun(x, y))
                lg = setdiff(lg, nbadsy)
                out = x
                out[badsx] = y[badsx]
                out[lg] = y[lg]
                out
            }, lst, right = fromLast))
        }
        else {
            return(Reduce(function(x, y) {
                if (is.function(bads.x)) badsx = which(bads.x(x)) else badsx = which(x %in% 
                  bads.x)
                if (is.function(bads.y)) nbadsy = which(yfun(bads.y(y))) else nbadsy = which(yfun(y %in% 
                  bads.y))
                lg = which(comparefun(x, y))
                lg = setdiff(lg, nbadsy)
                out = y
                out[nbadsy] = x[nbadsy]
                out[lg] = x[lg]
                out
            }, lst, right = fromLast))
        }
    }
}

create_cytomap = function() {
  cytos = Skilift:::process_cytoband()

  digits2 = gsub("([pq][[:alnum:]]{2,}).[[:alnum:]]+", "\\1", cytos$band)

  digits3 = gsub("([pq][[:alnum:]]{2,}.[[:alnum:]]{1,1})[[:alnum:]]+", "\\1", cytos$band, perl = TRUE)
  digits3 = ifelse(nchar(digits3) != 5, NA_character_, digits3)

  digits4 = gsub("([pq][[:alnum:]]{2,}.[[:alnum:]]{2,2})[[:alnum:]]+", "\\1", cytos$band, perl = TRUE)
  digits4 = ifelse(nchar(digits4) != 6, NA_character_, digits4)
  digits5 = gsub("([pq][[:alnum:]]{2,}.[[:alnum:]]{3,3})[[:alnum:]]+", "\\1", cytos$band,  perl = TRUE)
  digits5 = ifelse(nchar(digits5) != 7, NA_character_, digits5)

  ## digits6 = gsub("([pq][[:alnum:]]{2,}.[[:alnum:]]{4,})[[:alnum:]]+", "\\1", cytos$band)
  ## digits6 = ifelse(nchar(digits6) != 8, NA_character_, digits6)


  cytos$digits2 = digits2
  cytos$digits3 = digits3
  cytos$digits4 = digits4
  cytos$digits5 = digits5

  minres_band23 = Skilift:::coalesce(cytos$digits3, cytos$digits2)
  cytos$terband = minres_band23

  cytos$arm = gsub("(p|q).*", "\\1", cytos$band)

  grcyto = (
    GenomicRanges::reduce(gUtils::gr_construct_by(cytos, c("chrom_name", "arm", "terband")))
    %>% gUtils::gr_deconstruct_by(c("chrom_name", "arm", "terband"), meta = TRUE)
  )
  GenomeInfoDb::seqlevelsStyle(grcyto) = "NCBI"
  grcyto = GenomeInfoDb::sortSeqlevels(grcyto)
  grcyto = GenomicRanges::sort(grcyto, ignore.strand = FALSE)

  dtcytoter = (
    grcyto
    %>% as.data.frame()
    %>% data.table::setDT()
  )


  dtcytoter = dtcytoter[, .SD[c(1, .N)], by = seqnames]


  gr_chr = (
    GenomicRanges::reduce(gUtils::gr_construct_by(cytos, c("chrom_name")))
    %>% gUtils::gr_deconstruct_by(c("chrom_name"), meta = TRUE)
  )
  GenomeInfoDb::seqlevelsStyle(gr_chr) = "NCBI"
  gr_chr = GenomeInfoDb::sortSeqlevels(gr_chr)
  gr_chr = GenomicRanges::sort(gr_chr, ignore.strand = FALSE)

  dtchr = (
    gr_chr
    %>% as.data.frame()
    %>% data.table::setDT()
  )


  ranges_2 = cytos[!is.na(cytos$digits2)]
  ranges_2$band = ranges_2$digits2

  ranges_3 = cytos[!is.na(cytos$digits3)]
  ranges_3$band = ranges_3$digits3

  ranges_4 = cytos[!is.na(cytos$digits4)]
  ranges_4$band = ranges_4$digits4

  ranges_5 = cytos[!is.na(cytos$digits5)]
  ranges_5$band = ranges_5$digits5

  ranges_arm = cytos[!is.na(cytos$arm)]
  ranges_arm$band = ranges_arm$arm

  ranges_ter = dtcytoter[, .(seqnames, start, end, band = ifelse(arm == "p", "pter", "qter"))] %>% as("GRanges")

  ranges_chr = dtchr[, .(seqnames, start, end, band = "chrom")] %>% as("GRanges")

  allcytolevels = c(
    ranges_2,
    ranges_3,
    ranges_4,
    ranges_5,
    ranges_arm,
    ranges_ter,
    ranges_chr
  )


  cytos_by_level = GenomicRanges::reduce(
    gUtils::gr_construct_by(allcytolevels, "band"),
    with.revmap = TRUE
  )

  allcytolevels = gUtils::gr_deconstruct_by(cytos_by_level, meta = TRUE, by = "band")

  cytomap = setDT(as.data.frame(allcytolevels))[]
  cytomap$chrom = as.character(cytomap$seqnames)
  setkeyv(cytomap, c("chrom", "band"))

  cytomap$category = data.table::fcase(
    cytomap$band == "chrom", "chromosome",
    cytomap$band %in% c("p", "q"), "arm",
    default = "band"
  )
  cytomap$category_width = as.numeric(cytomap$width)
  return(cytomap)
    

  ## saveRDS(cytomap, "~/DB/UCSC/hg19.cytoband.map.rds")
  ## normalizePath("~/DB/UCSC/hg19.cytoband.map.rds")
  ## "/gpfs/data/imielinskilab/DB/UCSC/hg19.cytoband.map.rds"

}



#' Global HemeDB path
HEMEDB = function() {
  system.file("extdata", "data", "hemedb.rds", package = "Skilift")
} 

#' Duncavage DB 
#' 
#' Duncavage et al. Blood 2022.
DUNCAVAGEDB = function() {
  system.file("extdata", "data", "Duncavage_Blood_22.rds", package = "Skilift")
}

#' COSMIC Fusions
#' 
#' https://cancer.sanger.ac.uk/cosmic/download/cosmic/v101/fusion
#' 
COSMIC_FUSIONS = function() {
  system.file("extdata", "data", "Cosmic_Fusion_v101_GRCh37.tsv.gz", package = "Skilift")
}

#' COSMIC fusions
get_curated_fusions <- function() {

  fusions_recurrent = character(0)
  fusions_recurrent = c(
    fusions_recurrent,
    readRDS(Skilift:::DUNCAVAGEDB())[grepl("::", Gene)]$Gene
  )

  fusions_cosmic = fread(Skilift:::COSMIC_FUSIONS())
  fusions_cosmic[, fusion_gene := paste(FIVE_PRIME_GENE_SYMBOL, "::", THREE_PRIME_GENE_SYMBOL, sep = "")]

  fusions_recurrent = c(
    fusions_recurrent,
    (
      fusions_cosmic[, .(
        num_samples = length(unique(COSMIC_SAMPLE_ID))
      ), by = fusion_gene]
      [num_samples > 1]
    )$fusion_gene
  )
  fusions_recurrent = unique(fusions_recurrent)
  
  ## Blacklist are fusions that absolutely should not
  ## appear. AFF1::KMT2A and RUNX1::ETV6 are both present
  ## as recurrent COSMIC fusions but are not themselves
  ## the drivers.
  blacklist = c(
    "AFF1::KMT2A",
    "RUNX1::ETV6"
  )

  return(
    list(
      fusions_recurrent = fusions_recurrent,
      blacklist = blacklist
    )
  )
}




#' @title collect_gene_fusions
#' @description
#' Collects gene fusion data from a specified file and processes it.
#'
#' @param fusions Path to the fusions.rds file.
#' @param pge GRanges object with gencode annotations.
#' @param verbose Logical flag to indicate if messages should be printed.
#' @return A data.table containing processed gene fusion information.
collect_gene_fusions <- function(fusions, pge, verbose = TRUE) {
  if (is.null(fusions) || !file.exists(fusions)) {
    if (verbose) message("Fusions file is missing or does not exist.")
    return(data.table(type = NA, source = "fusions"))
  }

  if (verbose) message("pulling fusions")
  fus <- readRDS(fusions)$meta

  if (nrow(fus) == 0) {
    if (verbose) message("No fusions found in the file.")
    return(data.table(type = NA, source = "fusions"))
  }

  non_silent_fusions <- fus[silent == FALSE, ]
  unique_fusions <- non_silent_fusions[!duplicated(genes), ]
  vartype_values = ( function(x) {
      if (is.null(x) || NROW(x) == 0) return("fusion")
      out = data.table::fcase(
        is.na(x) | nchar(x) == 0, "fusion",
        x == TRUE, "inframe_fusion",
        x == FALSE, "outframe_fusion"
      )
      return(out)
  } )(unique_fusions[["in.frame"]])
  unique_fusions[["vartype"]] = vartype_values
  # unique_fusions[, vartype := ifelse(in.frame == TRUE, "inframe_fusion", "outframe_fusion")]

  split_genes <- function(genes) unlist(strsplit(genes, ","))
  gene_lengths <- function(genes) sapply(strsplit(genes, ","), length)

  fus <- unique_fusions[, .(
    gene = split_genes(genes),
    vartype = rep(vartype, gene_lengths(genes)),
    fusion_genes = rep(genes, gene_lengths(genes))
  )][, `:=`(track = "variants", type = vartype, source = "fusions")]

  get_gene_coords <- function(genes) {
    coords <- lapply(genes, function(gene) {
      gene_ranges <- pge[mcols(pge)$gene_name == gene]
      paste0(seqnames(gene_ranges), ":", start(gene_ranges), "-", end(gene_ranges))
    })
    paste(unlist(coords), collapse = ",")
  }

  fus[, fusion_gene_coords := unlist(lapply(strsplit(fusion_genes, ","), get_gene_coords))]

  return(fus)
}
#' @description
#' Collects complex events from a specified file and processes them.
#'
#' @param complex Path to the complex.rds file.
#' @param verbose Logical flag to indicate if messages should be printed.
#' @return A data.table containing processed complex event information.
collect_complex_events <- function(complex, verbose = TRUE) {
  empty_dt = data.table(type = NA, source = "complex")
  if (is.null(complex) || !file.exists(complex)) {
    if (verbose) message("Complex events file is missing or does not exist.")
    return(empty_dt)
  }

  if (verbose) message("pulling complex events")
  sv <- readRDS(complex)$meta$events

  if (NROW(sv) == 0) {
    if (verbose) message("No complex events found in the file.")
    return(empty_dt)
  }
  simple_sv_types <- c("del", "dup", "invdup", "tra", "inv")
  ## sv_summary <- sv[, .(value = .N), by = type]
  ## sv_summary[, track := ifelse(type %in% simple_sv_types, "simple sv", "complex sv")]
  ## sv_summary[, source := "complex"]
  svs = sv[, .(type, footprint)]
  svs[, track := ifelse(type %in% simple_sv_types, "simple sv", "complex sv")]
  svs[, source := "complex"]
  svs = svs[track == "complex sv"]
  nr = NROW(svs)
  is_no_complex_sv = nr == 0
  if (is_no_complex_sv) return(empty_dt)

  ## Finalizing the naming
  svs$type = data.table::fcase(
    svs$type %in% "qrppos", "rDup",
    svs$type %in% "qrpmin", "rDel",
    svs$type %in% "qrpmix", "rDelDup",
    svs$type == "tic", "TIC",
    svs$type == "dm", "DM",
    svs$type == "bfb", "BFB",
    default = tools::toTitleCase(svs$type)
  )

  svs[, type_ix := {
    byfun = function() {
      nr = NROW(.SD)
      if (nr == 1) return(type)
      return(paste(type, seq_len(nr), sep = ": "))
    }
    byfun()
  }, by = type]
  svs$type = svs$type_ix
  
  
  return(svs)
}

check_GRanges_compatibility = function (gr1, gr2, name1 = "first", name2 = "second") 
{
    non_overlapping_seqnames1 = setdiff(seqlevels(gr1), seqlevels(gr2))
    non_overlapping_seqnames2 = setdiff(seqlevels(gr2), seqlevels(gr1))
    overlap = intersect(seqlevels(gr1), seqlevels(gr2))
    message("The following seqnames are only in the ", name1, 
        " GRanges, but not in the ", name2, " GRanges: ", paste(non_overlapping_seqnames1, 
            collapse = ", "))
    message("The following seqnames are only in the ", name2, 
        " GRanges, but not in the ", name1, " GRanges: ", paste(non_overlapping_seqnames2, 
            collapse = ", "))
    message("The following seqnames are in both GRanges objects: ", 
        paste(overlap, collapse = ", "))
    if (length(non_overlapping_seqnames1) > 0 | length(non_overlapping_seqnames2) > 
        0) {
        return(FALSE)
    }
    return(TRUE)
}

get_gene_copy_numbers <- function(
  gg, 
  gene_ranges, 
  nseg = NULL, 
  gene_id_col = "gene_id", 
  simplify_seqnames = FALSE, 
  mfields = c("gene_name", "source", "gene_id", "gene_type", "level", "hgnc_id", "havana_gene"), 
  output_type = "data.table",
  min_width = 1e3,
  min_cn_quantile_threshold = 0.1,
  max_cn_quantile_threshold = 0.9
) {
    if (is.character(gg)) {
        gg = readRDS(gg)
    }
    if (!inherits(gene_ranges, "GRanges")) {
        gene_ranges = rtracklayer::import(gene_ranges)
    }
    if (!(output_type %in% c("GRanges", "data.table"))) {
        stop("Invalid output_type: ", output_type, ". outputtype must be either \"GRanges\" or \"data.table\".")
    }
    ngr = gg$nodes$gr
    if (simplify_seqnames) {
        ngr = gr.sub(ngr)
        gene_ranges = gr.sub(gene_ranges)
    }
    GRanges_are_compatible = check_GRanges_compatibility(ngr, 
        gene_ranges, "gGraph segments", "genes")
    if (!is.null(nseg)) {
        ngr = ngr %$% nseg[, c("ncn")]
    }
    else {
        message("No normal copy number segmentation was provided so assuming CN = 2 for all seqnames.")
        ngr$ncn = 2
    }
    ndt = gr2dt(ngr)
    seq_widths = as.numeric(width(ngr))
    normal_ploidy = round(sum(seq_widths * ngr$ncn, na.rm = T)/sum(seq_widths, 
        na.rm = T))
    ndt[, `:=`(normalized_cn, cn * normal_ploidy/(gg$meta$ploidy * 
                                                    ncn))]
    gene_ranges$gene_width = width(gene_ranges)
    gene_cn_segments = dt2gr(ndt, seqlengths = seqlengths(gg)) %*% 
      gene_ranges %>% gr2dt
    
    # gene_cn_stats = gene_cn_segments[, .(
    #   max_normalized_cn = max(normalized_cn, na.rm = TRUE),
    #   max_cn = max(cn, na.rm = TRUE),
    #   min_normalized_cn = min(normalized_cn, na.rm = TRUE),
    #   min_cn = min(cn, na.rm = TRUE),
    #   avg_normalized_cn = sum(normalized_cn * width, na.rm = TRUE) / sum(width),
    #   avg_cn = sum(cn * width, na.rm = TRUE) / sum(width),
    #   total_node_width = sum(width, na.rm = TRUE),
    #   number_of_cn_segments = .N,
    #   ncn = ncn[1],
    #   list_of_segs = list(.SD[, list(gene_name = gene_name[1], normalized_cn, cn, width)])
    #   ## gene_width = gene_width[1]
    # ), by = gene_name]

    gene_cn_segments[, ix := seq_len(.N)]

  # Order by copy number 
  reord_gene_cn_segments = data.table::copy(gene_cn_segments[order(cn)])
  reord_gene_cn_segments[
    ,
    c("weight", "total_weight", "cweight", "from_cfrac", "to_cfrac", "is_at_min_quantile_threshold", "is_at_max_quantile_threshold") := {
      weight = width # Should the weight just be width? This would make it a true quantile
      # weight = width * (cn + 1e-9) # take care of 0's with a fudge factor
      total_weight = sum(weight)
      cweight = cumsum(weight)
      to_cfrac = cweight / total_weight
            ## setting lowest to something ridiculous to make sure argument of 0 works
      from_cfrac = c(-1e9, to_cfrac[-.N])
            ## setting highest to something ridiculous to make sure argument of 1 works
            to_cfrac[.N] = 1e9
      ## interval is semi-closed - (from_cfrac, to_cfrac] (inclusive of to_cfrac, but not from_cfrac)
      ## so any interval included where from_cfrac is greater than or equal to threshold should be excluded
      is_at_min_quantile_threshold = (
        data.table::between(min_cn_quantile_threshold, from_cfrac, to_cfrac) 
        & !from_cfrac >= min_cn_quantile_threshold
      )
      is_at_max_quantile_threshold = (
        data.table::between(max_cn_quantile_threshold, from_cfrac, to_cfrac) 
        & !from_cfrac >= max_cn_quantile_threshold
      )
      list(weight, total_weight, cweight, from_cfrac, to_cfrac, is_at_min_quantile_threshold, is_at_max_quantile_threshold)
    }
    ,
    by = gene_name
  ]
    
  gene_cn_segments = reord_gene_cn_segments[order(ix)]

  null_out_columns = c("ix")
  for (col in null_out_columns) {
    gene_cn_segments[[col]] = NULL
  }


    gene_cn_table = gene_cn_segments[, `:=`(
      max_normalized_cn = max(normalized_cn, na.rm = TRUE),
      max_cn = max(cn, na.rm = TRUE),
    max_quantile_cn = cn[is_at_max_quantile_threshold],
    max_quantile_normalized_cn = normalized_cn[is_at_max_quantile_threshold],
      min_normalized_cn = min(normalized_cn, na.rm = TRUE),
      min_cn = min(cn, na.rm = TRUE),
    min_quantile_cn = cn[is_at_min_quantile_threshold],
    min_quantile_normalized_cn = normalized_cn[is_at_min_quantile_threshold],
      avg_normalized_cn = sum(normalized_cn * width, na.rm = TRUE) / sum(width),
      avg_cn = sum(cn * width, na.rm = TRUE) / sum(width),
      # total_node_width = sum(width, na.rm = TRUE),
      number_of_cn_segments = .N,
      ncn = ncn[1],
      # list_of_segs = list(.SD[, list(gene_name = gene_name[1], normalized_cn, cn, width)])
      gene_width = gene_width[1]
    ), by = gene_name]
    
    if (output_type == "data.table") {
        return(gene_cn_table)
    }
    return(dt2gr(gene_cn_table, seqlengths = seqlengths(gene_ranges)))
}

#' Get gene amplifications and deletions from jabba object
#'
#' Copied from github::mskilab-org/skitools.
#' This function takes in a jabba object and returns
#' amplifications and deletions
#'
#' @param jab character path to jabba file or gGraph object
get_gene_ampdels_from_jabba <- function(jab, pge, amp.thresh = 4, del.thresh = 0.5, nseg = NULL, min_cn_quantile_threshold = 0.1, max_cn_quantile_threshold = 0.9) {
  gg <- jab
  if (!inherits(gg, "gGraph")) {
    gg <- gG(jabba = jab)
  }
  gene_CN <- Skilift:::get_gene_copy_numbers(
    gg, 
    gene_ranges = pge, 
    nseg = nseg, 
    min_cn_quantile_threshold = min_cn_quantile_threshold, 
    max_cn_quantile_threshold = max_cn_quantile_threshold
  )
  gene_CN[, `:=`(type, NA_character_)]
  gencode = dynGet("gencode", inherits = TRUE, minframe = 0L) ## FIXME: kind of dangerous to get the variable from a parent environment.
  exons_merged = GenomicRanges::reduce(gUtils::gr_construct_by(gencode[gencode$type == "exon"], by = "gene_name"))
  ## exons_merged = gUtils::gr_deconstruct_by(exons_merged, meta = TRUE, "gene_name")
  exons_merged$exon_width = width(exons_merged)
  gr_gene_cn = dt2gr(gene_CN)
  gr_gene_cn = gUtils::gr_construct_by(gr_gene_cn, by = "gene_name")
  exons_merged = dt2gr(gr2dt(exons_merged)[, total_exon_width := sum(exon_width), by = seqnames])
  ## gr_gene_cn = gUtils::gr.val(gr_gene_cn, exons_merged, val = c("exon_width"), mean = FALSE)
  exon_cn = gr2dt(gr_gene_cn %*% exons_merged)
  exon_cn_map = exon_cn[, .(overlapped_exon_width = sum(width), total_exon_width = total_exon_width[1]), keyby = query.id]
  exon_cn_map = exon_cn_map[list(seq_len(NROW(gene_CN)))]
  #   gene_CN[min_normalized_cn >= amp.thresh, `:=`(type, "amp")]

  gene_CN$overlapped_exon_width = exon_cn_map$overlapped_exon_width
  gene_CN$total_exon_width = exon_cn_map$total_exon_width

  gene_CN[min_quantile_normalized_cn >= amp.thresh & cn >= min_quantile_normalized_cn, `:=`(type, "amp")]
  gene_CN[min_cn > 1 & cn > 1 & min_normalized_cn < del.thresh, `:=`(
    type,
    "del"
    )]

  gene_CN[min_cn == 1 & cn == min_cn & min_cn < ncn, `:=`(type, "hetdel")]
  gene_CN[min_cn == 0 & cn == min_cn, `:=`(type, "homdel")]

  gene_CN[type == "amp", min_cn := min_quantile_cn]

  # scna_result = gene_CN[!is.na(type)]
  scna_result = (
      gene_CN[, 
      .(
        max_normalized_cn = max_normalized_cn[1],
        max_cn = max_cn[1],
    max_quantile_cn = max_quantile_cn[1],
    max_quantile_normalized_cn = max_quantile_normalized_cn[1],
        min_normalized_cn = min_normalized_cn[1],
        min_cn = min_cn[1],
    min_quantile_cn = min_quantile_cn[1],
    min_quantile_normalized_cn = min_quantile_normalized_cn[1],
        avg_normalized_cn = avg_normalized_cn[1],
        avg_cn = avg_cn[1],
        number_of_cn_segments = number_of_cn_segments[1],
        gene_width = gene_width[1],
        total_node_width = sum(width), # This must be calculated after nominating SCNA type, not before.,
        exon_frac = sum(overlapped_exon_width / total_exon_width, na.rm = TRUE)
      ), 
      by = .(gene_name, type)]
  )

  scna_result = base::subset(
    scna_result,
    !is.na(scna_result$type)
  )

  return(scna_result)
}

#' @title collect_copy_number_jabba
#' @description
#' Collects copy number and jabba data from a specified file and processes it.
#'
#' @param jabba_rds Path to the jabba.simple.rds file.
#' @param pge GRanges object with gencode annotations.
#' @param amp.thresh SCNA amplification threshold.
#' @param del.thresh SCNA deletion threshold.
#' @param verbose Logical flag to indicate if messages should be printed.
#' @param karyograph Optional path to the karyograph.rds file.
#' @return A data.table containing processed copy number and jabba information.
collect_copy_number_jabba <- function(
    jabba_rds,
    pge,
    amp.thresh,
    del.thresh,
    verbose = TRUE,
    karyograph = NULL,
  min_cn_quantile_threshold = 0.1,
  max_cn_quantile_threshold = 0.9) {
  if (is.null(jabba_rds) || !file.exists(jabba_rds)) {
    if (verbose) message("Jabba RDS file is missing or does not exist.")
    return(data.table(type = NA, source = "jabba_rds"))
  }

  if (verbose) message("pulling jabba_rds to get SCNA and purity / ploidy")
  jab <- readRDS(jabba_rds)
  jabpurity = base::get0("purity", as.environment(jab$meta), ifnotfound = NULL)
  if (is.null(jabpurity)) jabpurity = base::get("purity", jab) ## will error out if not found
  jabploidy = base::get0("ploidy", as.environment(jab$meta), ifnotfound = NULL)
  if (is.null(jabploidy)) jabploidy = base::get("ploidy", jab) ## will error out if not found

  result <- data.table(
    value = c(jabpurity, jabploidy),
    type = c("purity", "ploidy"),
    track = "pp"
  )

  # get the ncn data from jabba
  nseg <- NULL

  # Don't fail out if karyograph isn't found
  # Just provide nseg as NULL, and get_gene_ampdels_from_jabba
  # assumes ncn = 2 (pretty safe assumption)
  if (!is.null(karyograph) && file.exists(karyograph)) {
    nseg <- readRDS(karyograph)$segstats[, c("ncn")]
  }

  scna <- get_gene_ampdels_from_jabba(
    jab,
    amp.thresh = amp.thresh,
    del.thresh = del.thresh,
    pge = pge,
    nseg = nseg,
  min_cn_quantile_threshold = min_cn_quantile_threshold,
  max_cn_quantile_threshold = max_cn_quantile_threshold
  )

  if (nrow(scna)) {
    scna[, track := "variants"][, source := "jabba_rds"][, vartype := "scna"]
    result <- rbind(
      result,
      scna[, .(value = min_cn, type, track, gene = gene_name)],
      fill = TRUE,
      use.names = TRUE
    )
  }

  return(result)
}

#' @description
#' Collects signature data from a specified file and processes it.
#'
#' @param signature_counts Path to the signature_counts.txt file.
#' @param verbose Logical flag to indicate if messages should be printed.
#' @return A data.table containing processed signature information.
collect_signatures <- function(signature_counts, verbose = TRUE) {
  # TODO: update this function to use sigprofiler
  if (!is.null(signature_counts) && file.exists(signature_counts)) {
    if (verbose) message("pulling signature_counts")
    sig <- fread(signature_counts)
    sig <- sig[, .(value = num_events, type = Signature, etiology = Etiology, frac = frac.events, track = "signature", source = "signature_counts")]
    return(sig)
  } else {
    return(data.table(type = NA, source = "signature_counts"))
  }
}

#' @title collect_gene_mutations
#' @description
#' Collects gene mutation data from a specified file and processes it.
#'
#' @param annotated_bcf Path to the annotated.bcf file.
#' @param jabba_rds Path to the jabba.simple.rds file.
#' @param filter Filter to apply to the variants.
#' @param verbose Logical flag to indicate if messages should be printed.
#' @return A data.table containing processed gene mutation information.
collect_gene_mutations <- function(
    annotated_bcf,
    jabba_rds,
    filter,
    verbose = TRUE) {
  if (is.null(annotated_bcf) || !file.exists(annotated_bcf)) {
    if (verbose) message("Annotated BCF file is missing or does not exist.")
    return(data.table(type = NA, source = "annotated_bcf"))
  }

  if (verbose) message("pulling annotated_bcf using FILTER=", filter)

  local_bcftools_path <- Sys.which("bcftools")
  if (local_bcftools_path == "") {
    stop("bcftools not found in the system PATH. Please install or module load bcftools.")
  }
  if (verbose) message("bcftools found at: ", local_bcftools_path)

  bcf <- skitools::grok_bcf(
    annotated_bcf,
    label = "sample",
    long = TRUE,
    filter = filter,
    bpath = local_bcftools_path
  )
  if (verbose) message(length(bcf), " variants pass filter")

  genome.size <- sum(GenomeInfoDb::seqlengths(bcf), na.rm = TRUE) / 1e6
  if (is.na(genome.size)) {
    genome.size <- sum(
      GenomeInfoDb::seqlengths(gGnome::gG(jabba = jabba_rds)),
      na.rm = TRUE
    ) / 1e6
  }

  nmut <- unique(data.table(
    as.character(seqnames(bcf)),
    start(bcf),
    end(bcf),
    bcf$REF,
    bcf$ALT
  ))[, .N]
  mut.density <- data.table(
    value = c(nmut, nmut / genome.size),
    type = c("count", "density"),
    track = "tmb",
    source = "annotated_bcf"
  )

  keepeff <- c("trunc", "cnadel", "cnadup", "complexsv", "splice", "inframe_indel", "fusion", "missense", "promoter", "regulatory", "mir")
  bcf <- bcf[bcf$short %in% keepeff]
  if (verbose) message(length(bcf), " variants pass keepeff")

  if (length(bcf) == 0) {
    return(mut.density)
  }

  bcf$variant.g <- paste0(seqnames(bcf), ":", start(bcf), "-", end(bcf), " ", bcf$REF, ">", bcf$ALT)
  vars <- gr2dt(bcf)[, .(gene, vartype, variant.g, variant.p, distance, annotation, type = short, track = "variants", source = "annotated_bcf")]
  setkey(vars, variant.g)
  vars <- vars[, .SD[1], by = variant.g]
  vars$vcf_pos = vars$start
  vars$vcf_ref = vars$REF
  vars$vcf_alt = vars$ALT
  vars$Chromosome = as.character(vars$seqnames)
  

  return(rbind(mut.density, vars, fill = TRUE, use.names = TRUE))
}

#' @title collect_oncokb_cna
#' @description
#' Collects OncoKB CNA data from a specified file and processes it.
#'
#' @param oncokb_cna Path to the oncokb CNA file.
#' @param verbose Logical flag to indicate if messages should be printed.
#' @return A data.table containing processed OncoKB CNA information.
collect_oncokb_cna <- function(oncokb_cna, jabba_gg, pge, amp.thresh, del.thresh, karyograph = NULL, verbose = TRUE, min_cn_quantile_threshold = 0.1, max_cn_quantile_threshold = 0.9) {
  if (is.null(oncokb_cna) || !file.exists(oncokb_cna)) {
    if (verbose) message("OncoKB CNA file is missing or does not exist.")
    return(data.table(type = NA, source = "oncokb_cna"))
  }

  oncokb_cna <- data.table::fread(oncokb_cna)

  nseg = NULL
  if (!is.null(karyograph) && file.exists(karyograph)) {
      nseg <- readRDS(karyograph)$segstats[, c("ncn")]
  }

  scna <- get_gene_ampdels_from_jabba(
      jabba_gg,
      amp.thresh = amp.thresh,
      del.thresh = del.thresh,
      pge = pge,
      nseg = nseg,
    min_cn_quantile_threshold = 0.1, 
    max_cn_quantile_threshold = 0.9
  ) 

  matches = list(
      c("Deletion", "homdel"),
      c("Amplification", "amp")
  )
  is_valid_oncokb_cna = rep(FALSE, NROW(oncokb_cna))
  
  for (match_lst in matches) {
    ## FIXME: hack logic for homdel vs amp
      valid_gene = scna[
          ## scna$total_node_width > 1e3
      (
        scna$exon_frac > 0.9
        & scna$type == match_lst[2]
        & scna$type == "amp"
      ) | (
        scna$exon_frac > 0 ## FIXME: Too sensitive for noisy/hypersegmented samples (i.e. low purity/bad fits)
        & scna$type == match_lst[2]
        & scna$type == "homdel"
      ),
      ]$gene_name
      is_valid_oncokb_cna = (
          is_valid_oncokb_cna
          | (oncokb_cna$HUGO_SYMBOL %in% valid_gene & oncokb_cna$ALTERATION %in% match_lst[1])
      )
      
  }
  oncokb_cna = oncokb_cna[is_valid_oncokb_cna,]

  if (NROW(oncokb_cna) > 0) {
    oncokb_cna <- parse_oncokb_tier(
      oncokb_cna,
      tx_cols = c("LEVEL_1", "LEVEL_2"),
      rx_cols = c("LEVEL_R1"),
      dx_cols = c("LEVEL_Dx1"),
      px_cols = c("LEVEL_Px1")
    )
    return(oncokb_cna[, .(
      gene = HUGO_SYMBOL,
      gene_summary = GENE_SUMMARY,
      role = Role,
      value = min_cn,
      type = ifelse(
        ALTERATION == "Amplification",
        "amp",
        ifelse(ALTERATION == "Deletion", "homdel", NA_character_)
      ),
      tier = tier,
      tier_description = tier_factor,
      variant_summary = VARIANT_SUMMARY,
      therapeutics = tx_string,
      resistances = rx_string,
      diagnoses = dx_string,
      prognoses = px_string,
      effect = MUTATION_EFFECT,
      effect_description = MUTATION_EFFECT_DESCRIPTION,
      track = "scna",
      source = "oncokb_cna"
    )])
  }
  return(data.table(type = NA, source = "oncokb_cna"))
}


#' @title collect_oncokb_fusions
#' @description
#' Collects OncoKB Fusion data from a specified file and processes it.
#'
#' @param oncokb_fusions Path to the oncokb fusions file.
#' @param verbose Logical flag to indicate if messages should be printed.
#' @return A data.table containing processed OncoKB Fusion information.
#' @author Kevin Hadi
collect_oncokb_fusions <- function(oncokb_fusions, pge, cytoband, verbose = TRUE) {
  out <- data.table(vartype = NA, source = "oncokb_fusions")
  if (is.null(oncokb_fusions) || !file.exists(oncokb_fusions)) {
    if (verbose) message("OncoKB Fusions file is missing or does not exist.")
    return(out)
  }

  oncokb_fusions <- data.table::fread(oncokb_fusions)

  if (NROW(oncokb_fusions) > 0) {
    oncokb_fusions <- parse_oncokb_tier(
      oncokb_fusions,
      tx_cols = c("LEVEL_1", "LEVEL_2"),
      rx_cols = c("LEVEL_R1"),
      dx_cols = c("LEVEL_Dx1"),
      px_cols = c("LEVEL_Px1")
    )

    non_silent_fusions <- oncokb_fusions[silent == FALSE, ] # already de-duped
    vartype_values = vartype_values = ( function(x) {
      if (is.null(x) || NROW(x) == 0) return("fusion")
      out = data.table::fcase(
        is.na(x) | nchar(x) == 0, "fusion",
        x == TRUE, "inframe_fusion",
        x == FALSE, "outframe_fusion"
      )
      return(out)
    } )(non_silent_fusions$in.frame)
    non_silent_fusions[["vartype"]] = vartype_values

    if (!NROW(non_silent_fusions) > 0) {
      return(out)
    }
    nm = tolower(names(non_silent_fusions))
    ixcol = which(nm %in% "fusion")
    nr_ixcol = NROW(ixcol)
    if (nr_ixcol > 1) ixcol = ixcol[1]
    genes = non_silent_fusions[[ixcol]]
    genes = gsub("[[:space:]]+fusion", "", genes)    
    genes <- strsplit(genes, "-")
    genes_matrix <- do.call(rbind, genes)
    ixA <- match(genes_matrix[, 1], pge$gene_name)
    ixB <- match(genes_matrix[, 2], pge$gene_name)
    # remove NA from ixA and ixB (needed for tests that use subset of gencode genes)
    is_na_A = is.na(ixA)
    is_na_B = is.na(ixB)
    is_either_na = is_na_A | is_na_B
    na.index <- which(is_either_na)
    ix_bp5p = which(nm %in% c("bp5p")) 
    ix_bp3p = which(nm %in% c("bp3p"))
    is_bp5p_present = FALSE
    is_bp3p_present = FALSE
    if (NROW(ix_bp5p > 1)) {
        ix_bp5p = ix_bp5p[1]
        is_bp5p_present = TRUE
    }
    if (NROW(ix_bp3p > 1)) {
        ix_bp3p = ix_bp3p[1]
        is_bp3p_present = TRUE
    }
    use_genes_for_coordinates = ! (is_bp5p_present && is_bp3p_present )
    grA_gene <- pge[ixA[!is_na_A]]
    grB_gene <- pge[ixB[!is_na_B]]
    coordB_gene = coordA_gene = character(NROW(non_silent_fusions))
    coordA_gene[!is_na_A] <- gUtils::gr.string(grA_gene)
    coordB_gene[!is_na_B] <- gUtils::gr.string(grB_gene)
    if (use_genes_for_coordinates) {
      # ixA <- ixA[!is.na(ixA)]
      # ixB <- ixB[!is.na(ixB)]
      ## grA <- pge[ixA[!is_na_A]]
      ## grB <- pge[ixB[!is_na_B]]
      coordB = coordA = character(NROW(non_silent_fusions))
      coordA[!is_na_A] <- gUtils::gr.string(grA_gene)
      coordB[!is_na_B] <- gUtils::gr.string(grB_gene)
    } else {
      na.index = integer(0)      
      bp5p_grl = gUtils::parse.grl(
        non_silent_fusions[[ix_bp5p]]
      )
      ## bp5p = gUtils::grl.unlist(bp5p_grl)
      bp3p_grl = gUtils::parse.grl(
        non_silent_fusions[[ix_bp3p]]
      )
      ## bp3p = gUtils::grl.unlist(bp3p_grl)
      ## grA = bp5p
      ## grB = bp3p
      
      coordA = gUtils::grl.string(bp5p_grl)
      coordB = gUtils::grl.string(bp3p_grl)
    }

    # Leaving cytoband query code in for now, because we will want to re-incorporate
    # at a later date
    QCOL = NULL
    ## do_deal_with_grl = !is.null(S4Vectors::mcols(grA)$grl.ix) && !is.null(S4Vectors::mcols(grB)$grl.ix)
    ## if (do_deal_with_grl) {
    ##     QCOL = "grl.ix"
    ## }
    grovA <- gUtils::gr.findoverlaps(grA_gene, cytoband, qcol = QCOL, scol = "chromband")
    grovB <- gUtils::gr.findoverlaps(grB_gene, cytoband, qcol = QCOL, scol = "chromband")

    ## if (do_deal_with_grl) {
    ##     grovA$query.id = grovA$grl.ix
    ##     grovB$query.id = grovB$grl.ix        
    ## }

    
    if (length(grovA) > 0) {
      grovA <- GenomicRanges::sort(grovA) %Q% (order(query.id, ifelse(grepl("p", chromband), -1, 1) * start))
      non_silent_fusions$cytoA <- ifelse(!1:nrow(non_silent_fusions) %in% na.index,
        gUtils::gr2dt(grovA)[, paste(unique(chromband[chromband %in% c(chromband[1], tail(chromband, 1))]), collapse = "-"), by = query.id]$V1, NA
      )
    } else {
      non_silent_fusions$cytoA <- ""
    }

    if (length(grovB) > 0) {
      grovB <- GenomicRanges::sort(grovB) %Q% (order(query.id, ifelse(grepl("p", chromband), -1, 1) * start))
      non_silent_fusions$cytoB <- ifelse(!1:nrow(non_silent_fusions) %in% na.index,
        gUtils::gr2dt(grovB)[, paste(unique(chromband[chromband %in% c(chromband[1], tail(chromband, 1))]), collapse = "-"), by = query.id]$V1, NA
      )
    } else {
      non_silent_fusions$cytoB <- ""
    }

    # non_silent_fusions$fusion_genes <- paste0(
    #   genes_matrix[, 1], "(", non_silent_fusions$exonA, ")::", 
    #   genes_matrix[, 2], "(", non_silent_fusions$exonB, ")@", 
    #   non_silent_fusions$cytoA, "::", non_silent_fusions$cytoB
    # )

    non_silent_fusions$fusion_genes <- paste0(
      genes_matrix[, 1], "::", genes_matrix[, 2]
    )

    fcoords = ifelse(!1:nrow(non_silent_fusions) %in% na.index,
      paste(coordA, coordB, sep = ","),
      NA
    )
    fcoords = gsub('^,{1,}|,{1,}$', '', gsub(",{2,}", ",", trimws(fcoords), perl = TRUE), perl = TRUE)
    
    non_silent_fusions$fusion_gene_coords <- fcoords
    

    variant.g.fus = ifelse(!1:nrow(non_silent_fusions) %in% na.index,
      as.character(glue::glue('{coordA_gene} ({non_silent_fusions$cytoA}), {coordB_gene} ({non_silent_fusions$cytoB})')),
      NA_character_
    )

    non_silent_fusions$variant.g = variant.g.fus


    get_queries = c("exonA", "aminoA", "exonB", "aminoB")
    query_variables = base::mget(
      get_queries,
      as.environment(as.list(non_silent_fusions)),
      ifnotfound = rep_len(
        list(rep_len(NA_character_, NROW(non_silent_fusions))),
        NROW(get_queries)
      )
    )
    exonA_label = glue::glue('Exon {query_variables$exonA}')
    aminoA_label = ifelse(is.na(query_variables$aminoA), "", glue::glue(' (p.{query_variables$aminoA})'))
    exonB_label = glue::glue('Exon {query_variables$exonB}')
    aminoB_label = ifelse(is.na(query_variables$aminoB), "", glue::glue(' (p.{query_variables$aminoB})'))

    variant.p.parsed = as.character(
      glue::glue(
        '{exonA_label}',
        '{aminoA_label}', # Note space is encoded by aminoA_label
        '::',
        '{exonB_label}',
        '{aminoB_label}' # Note space is encoded by aminoB_label
      )
    )
    variant.p.parsed = trimws(variant.p.parsed)
    variant.p.parsed = gsub("[[:space:]]{2,}", "", variant.p.parsed, perl = TRUE)

    non_silent_fusions$variant.p = variant.p.parsed
    out <- non_silent_fusions[, .(
      gene = Hugo_Symbol,
      gene_summary = GENE_SUMMARY,
      role = Role,
      variant.g,
      variant.p,
      value = min_cn,
      vartype,
      type = "fusion",
      tier = tier,
      tier_description = tier_factor,
      variant_summary = VARIANT_SUMMARY,
      therapeutics = tx_string,
      resistances = rx_string,
      diagnoses = dx_string,
      prognoses = px_string,
      effect = MUTATION_EFFECT,
      effect_description = MUTATION_EFFECT_DESCRIPTION,
      fusion_genes,
      fusion_gene_coords,
      track = "variants",
      source = "oncokb_fusions"
    )]
  }

  return(out)
}

#' Collect OncoKB intragenic
#' 
#' Collect oncokb intragenic fusions, are parsed separately from the main oncokb fusions file, and include intragenic deletions and duplications.
#'
#' @param oncokb_intragenic_deletions Path to the oncokb intragenic deletions file.
#' @param oncokb_intragenic_duplications Path to the oncokb intragenic duplications file.
#' @param verbose Logical flag to indicate if messages should be printed.
#' @return A data.table containing processed OncoKB Fusion information.
#' @author Kevin Hadi
collect_oncokb_intragenic <- function(
  oncokb_intragenic_deletions = NULL, 
  oncokb_intragenic_duplications = NULL,
  pge, 
  cytoband, 
  verbose = TRUE
) {

  out <- data.table(vartype = NA, source = "oncokb_intragenic")
  is_intragenic_deletion_present = FALSE
  is_intragenic_duplication_present = FALSE

  if (all(file.exists(oncokb_intragenic_deletions))) {
      is_intragenic_deletion_present = TRUE
      oncokb_intragenic_deletions <- data.table::fread(oncokb_intragenic_deletions)
  }
      

  if (all(file.exists(oncokb_intragenic_duplications))) {
      is_intragenic_duplication_present = TRUE
      oncokb_intragenic_duplications <- data.table::fread(oncokb_intragenic_duplications)
  }

  is_neither_present = !is_intragenic_deletion_present && !is_intragenic_duplication_present


  if (is_neither_present) {
      if (verbose) message("OncoKB intragenic events are missing or do not exist.")
      return(out)
  }


  oncokb_intragenic = data.table:::rbind.data.table(
    oncokb_intragenic_deletions,
    oncokb_intragenic_duplications,
    fill = TRUE
  )

  if (NROW(oncokb_intragenic) > 0) {
    oncokb_intragenic <- parse_oncokb_tier(
      oncokb_intragenic,
      tx_cols = c("LEVEL_1", "LEVEL_2"),
      rx_cols = c("LEVEL_R1"),
      dx_cols = c("LEVEL_Dx1"),
      px_cols = c("LEVEL_Px1")
    )

    non_silent_intragenic <- oncokb_intragenic[silent == FALSE, ] # already de-duped
    vartype_values = vartype_values = ( function(x) {
      if (is.null(x) || NROW(x) == 0) return("fusion")
      out = data.table::fcase(
        is.na(x) | nchar(x) == 0, "fusion",
        x == TRUE, "inframe_fusion",
        x == FALSE, "outframe_fusion"
      )
      return(out)
    } )(non_silent_intragenic$in.frame)
    non_silent_intragenic[["vartype"]] = rep_len(vartype_values, NROW(non_silent_intragenic))

    if (!NROW(non_silent_intragenic) > 0) {
      return(out)
    }
    nm = tolower(names(non_silent_intragenic))
    ixcol = which(nm %in% "hugo_symbol")
    ix_bp5p = which(nm %in% c("bp5p")) 
    ix_bp3p = which(nm %in% c("bp3p"))
    nr_ixcol = NROW(ixcol)
    if (nr_ixcol > 1) ixcol = ixcol[1]
    is_bp5p_present = FALSE
    is_bp3p_present = FALSE
    if (NROW(ix_bp5p > 1)) {
        ix_bp5p = ix_bp5p[1]
        is_bp5p_present = TRUE
    }
    if (NROW(ix_bp3p > 1)) {
        ix_bp3p = ix_bp3p[1]
        is_bp3p_present = TRUE
    }
    genes = non_silent_intragenic[[ixcol]]
    genes = gsub("[[:space:]]+intragenic", "", genes)    
    ixA <- match(genes, pge$gene_name)
    is_na_A = is.na(ixA)
    na.index <- which(is_na_A)
    grA_gene <- pge[ixA[!is_na_A]]
    coordA_gene = character(NROW(non_silent_intragenic))
    coordA_gene[!is_na_A] <- gUtils::gr.string(grA_gene)
    use_genes_for_coordinates = ! (is_bp5p_present && is_bp3p_present )
    if (use_genes_for_coordinates) {
        coordA = coordA_gene
        coordB = coordA
    } else {
      bp5p = gUtils::grl.string(
          gUtils::parse.grl(
            non_silent_intragenic[[ix_bp5p]]
          )
      )
      bp3p = gUtils::grl.string(
          gUtils::parse.grl(
            non_silent_intragenic[[ix_bp3p]]
          )
      )
      ## bp5p = gr.string(unlist(
      ##   range(
      ##     gUtils::parse.grl(
      ##       non_silent_intragenic[[ix_bp5p]]
      ##     )
      ##   )
      ## ))
      ## bp3p = gUtils::gr.string(unlist(
      ##   range(
      ##     gUtils::parse.grl(
      ##       non_silent_intragenic[[ix_bp3p]]
      ##     )
      ##   )
      ## ))

      coordA = bp5p
      coordB = bp3p
    }

    ## FIXME: Just ignoring for now
    non_silent_intragenic$cytoA = ""
    non_silent_intragenic$cytoB = ""

    non_silent_intragenic$fusion_genes <- non_silent_intragenic[["Hugo_Symbol"]]
    fcoords = paste(coordA, coordB, sep = ",")
    fcoords = gsub('^,{1,}|,{1,}$', '', gsub(",{2,}", ",", trimws(fcoords), perl = TRUE), perl = TRUE)
    non_silent_intragenic$fusion_gene_coords <- fcoords

    ## variant.g.fus = ifelse(!1:nrow(non_silent_intragenic) %in% na.index,
    ##   as.character(glue::glue('{coordA} ({non_silent_intragenic$cytoA}), {coordB} ({non_silent_intragenic$cytoB})')),
    ##   NA_character_
    ## )
    variant.g.fus = as.character(glue::glue('{coordA_gene}'))

    non_silent_intragenic$variant.g = variant.g.fus


    get_queries = c("exon_event_start", "exon_event_end", "amino_event_start", "amino_event_end")
    query_variables = base::mget(
      get_queries,
      as.environment(as.list(non_silent_intragenic)),
      ifnotfound = rep_len(
        list(rep_len(NA_character_, NROW(non_silent_intragenic))),
        NROW(get_queries)
      )
    )
    exonA_label = glue::glue('Exon {query_variables$exon_event_start}')
    aminoA_label = ifelse(is.na(query_variables$amino_event_start), "", glue::glue(' (p.{query_variables$amino_event_start})'))
    exonB_label = glue::glue('Exon {query_variables$exon_event_end}')
    aminoB_label = ifelse(is.na(query_variables$amino_event_end), "", glue::glue(' (p.{query_variables$amino_event_end})'))

    variant.p.parsed = as.character(
      glue::glue(
        '{data.table::fcase(
          non_silent_intragenic$exon_event_type == "skip", "Del",
          non_silent_intragenic$exon_event_type == "dup", "PTD"
        )}',
        " ",
        '{exonA_label}',
        '{aminoA_label}', # Note space is encoded by aminoA_label
        ' ',
        '{exonB_label}',
        '{aminoB_label}' # Note space is encoded by aminoB_label
      )
    )
    variant.p.parsed = trimws(variant.p.parsed)
    variant.p.parsed = gsub("[[:space:]]{2,}", "", variant.p.parsed, perl = TRUE)

    non_silent_intragenic$variant.p = variant.p.parsed
    out <- non_silent_intragenic[, .(
      gene = Hugo_Symbol,
      gene_summary = GENE_SUMMARY,
      role = Role,
      variant.g,
      variant.p,
      value = min_cn,
      vartype,
      type = "fusion",
      tier = tier,
      tier_description = tier_factor,
      variant_summary = VARIANT_SUMMARY,
      therapeutics = tx_string,
      resistances = rx_string,
      diagnoses = dx_string,
      prognoses = px_string,
      effect = MUTATION_EFFECT,
      effect_description = MUTATION_EFFECT_DESCRIPTION,
      fusion_genes,
      fusion_gene_coords,
      track = "variants",
      source = "oncokb_intragenic"
    )]
  }

  return(out)
}

#'
#' Helper function to parse oncokb outputs
#' levels of evidence and assign tier.
#' Tiering is simply:
#' 1 = Clinically Actionable:
#' Therapeutic sensitivity, resistance,
#' diagnostic, or prognostic information is assigned
#' to the variant.
#' 2 = Clinically Significant:
#' Clinically significant variant entails that the variant
#' does not have therapeutic, diagnostic, or prognostic effect
#' validated at FDA level, but is oncogenic.
#' 3 = All others (VUS)
#'
#' @param oncokb data.table object holding oncokb outputs
#' @author Kevin Hadi
parse_oncokb_tier <- function(
    oncokb,
    tx_cols = c("LEVEL_1", "LEVEL_2"),
    rx_cols = c("LEVEL_R1"),
    dx_cols = c("LEVEL_Dx1"),
    px_cols = c("LEVEL_Px1")) {
  .concat_string <- function(oncokb, cols) {
    out_string <- lapply(base::subset(oncokb, select = cols), function(y) (strsplit(y, ",")))
    concat_out <- IRanges::CharacterList(Reduce(concat_vectors, out_string))
    concat_out <- S4Vectors::unique(concat_out)
    concat_out <- concat_out[!is.na(concat_out)]
    concat_out[S4Vectors::elementNROWS(concat_out) == 0] <- NA_character_
    concat_out <- stringi::stri_c_list(as.list(concat_out), sep = ",")
    return(concat_out)
  }
  is_actionable <- logical(NROW(oncokb))
  for (col in c(tx_cols, rx_cols, dx_cols, px_cols)) {
    oncokb[[col]] <- as.character(oncokb[[col]])
    is_actionable <- is_actionable | (!is.na(oncokb[[col]]) & base::nzchar(oncokb[[col]]))
  }
  oncokb$is_actionable <- is_actionable
  oncokb$is_oncogenic <- oncokb$ONCOGENIC %in% c("Likely Oncogenic", "Oncogenic")
  tier_factor <- ifelse(
    oncokb$is_actionable, "Clinically Actionable",
    ifelse(oncokb$is_oncogenic, "Clinically Significant", "VUS")
  ) %>% factor(c("Clinically Actionable", "Clinically Significant", "VUS"))

  oncokb$tier_factor <- tier_factor
  oncokb$tier <- as.integer(tier_factor)
  oncokb$tx_string <- .concat_string(oncokb, tx_cols)
  oncokb$rx_string <- .concat_string(oncokb, rx_cols)
  oncokb$dx_string <- .concat_string(oncokb, dx_cols)
  oncokb$px_string <- .concat_string(oncokb, px_cols)

  return(oncokb)
}

maf_reconstruct_refalt = function(dt) {
  is_ins = which(dt$Variant_Type == "INS")
  is_del = which(dt$Variant_Type == "DEL")
  is_snp = which(dt$Variant_Type == "SNP")
  clean_maf_allele = gsub("-", "", dt$Allele)
  clean_maf_ref = gsub("-", "", dt$Reference_Allele)
  fbp = dt$flanking_bps
  is_fbp_blank = nchar(fbp) == 0
  unflanked_bps = ifelse(
    ! is_fbp_blank, 
    substring(fbp, 2, nchar(fbp) - 1),
    clean_maf_ref
  )
  is_xnp = setdiff(which(nchar(clean_maf_allele) == nchar(clean_maf_ref)), c(is_ins, is_del))
  is_other = setdiff(seq_len(NROW(dt)), c(is_ins, is_del, is_xnp))
  vcf_ref_reconstructed = unflanked_bps
  ## vcf_ref_reconstructed = character(NROW(dt))
  ## vcf_ref_reconstructed[is_ins] = substring(clean_maf_allele[is_ins], 1, 1)
  ## vcf_ref_reconstructed[is_del] = paste(
  ##   clean_maf_allele[is_del],
  ##   clean_maf_ref[is_del],
  ##   sep = ""
  ## )
  ## vcf_ref_reconstructed[is_xnp] = clean_maf_ref[is_xnp]
  vcf_alt_reconstructed = character(NROW(dt))
  vcf_alt_reconstructed[is_ins] = clean_maf_allele[is_ins]
  vcf_alt_reconstructed[is_del] = clean_maf_allele[is_del]
  vcf_alt_reconstructed[is_xnp] = dt[is_xnp]$Tumor_Seq_Allele2
  return(
    list(
      vcf_ref_reconstructed = vcf_ref_reconstructed,
      vcf_alt_reconstructed = vcf_alt_reconstructed
    )
  )   
}


#' @title collect_oncokb
#' @description
#' Collects OncoKB mutation data from a specified file and processes it.
#'
#' @param oncokb_maf Path to the oncokb MAF file.
#' @param multiplicity Path to the multiplicity file.
#' @param verbose Logical flag to indicate if messages should be printed.
#' @return A data.table containing processed OncoKB mutation information.
collect_oncokb <- function(oncokb_maf, multiplicity = NA_character_, verbose = TRUE) {
  
  empty_output_oncokb = data.table(type = NA, source = "oncokb_maf")
  if (missing(oncokb_maf) || is.null(oncokb_maf) || !file.exists(oncokb_maf)) {
    if (verbose) message("OncoKB MAF file is missing or does not exist.")
    return(empty_output_oncokb)
  }

  # snpeff_ontology = readRDS(system.file("extdata", "data", "snpeff_ontology.rds", package = "Skilift"))
  oncokb <- data.table::fread(oncokb_maf, colClasses = c("Chromosome" = "character"))
  is_multiplicity_present = is.character(multiplicity) && NROW(multiplicity) == 1 && !is_loosely_na(multiplicity) && file.exists(multiplicity)
  is_oncokb_populated = NROW(oncokb) > 0

  is_multiplicity_populated = FALSE
  if (is_multiplicity_present) {
    multiplicity <- readRDS(multiplicity)
    is_multiplicity_populated = NROW(multiplicity) > 0
  }

  # if (is_oncokb_populated && !is_multiplicity_populated) {
  #   stop("Something's off - oncokb is populated with variants, but not multiplicity.")
  # }
  
  if (is_oncokb_populated && is_multiplicity_populated) {
    oncokb = oncokb[
      order(
        GenomeInfoDb::rankSeqlevels(Chromosome),
        vcf_pos
      )
    ]
    oncokb$Chromosome = ifelse(oncokb$Chromosome == "", "na", oncokb$Chromosome)
    lst = Skilift:::maf_reconstruct_refalt(oncokb)
    oncokb$vcf_ref = lst$vcf_ref_reconstructed
    oncokb$vcf_alt = lst$vcf_alt_reconstructed
    order_ix_multiplicity = with(data = multiplicity, expr = {
      order(
        GenomeInfoDb::rankSeqlevels(as.character(seqnames)),
        start
      )
    })
    multiplicity = multiplicity[order_ix_multiplicity]
    oncokb <- merge_oncokb_multiplicity(oncokb, multiplicity, overwrite = TRUE)
    oncokb = Skilift:::annotate_multihit(oncokb)
  }

  for (col in c("segment_cn", "segment_cn_low", "segment_cn_high")) {
    if (!col %in% names(oncokb)) {
      oncokb[[col]] <- rep_len(NA, NROW(oncokb))
    }
  }

  # if (is_oncokb_populated && ! is_multiplicity_populated) {
  #   # oncokb$major.count = NA_integer_
  #   # oncokb$minor.count = NA_integer_
  #   # oncokb$major_snv_copies = NA_real_
  #   # oncokb$minor_snv_copies = NA_real_
  #   # oncokb$altered_copies = NA_real_
  #   oncokb$segment_cn = NA_real_
  #   oncokb$is_multi_hit_per_gene = NA
  # }

  if (is_oncokb_populated) {
    lst = maf_reconstruct_refalt(oncokb)
    vcf_ref = lst$vcf_ref_reconstructed
    vcf_alt = lst$vcf_alt_reconstructed
    # mat_vcf_id = stringr::str_split_fixed(oncokb$vcf_id, "_|/", n = 3)
    # vcf_ref = mat_vcf_id[,2]
    # vcf_alt = mat_vcf_id[,3]
    oncokb$vcf_ref = vcf_ref
    oncokb$vcf_alt = vcf_alt
    # rm(mat_vcf_id)
    oncokb[["variant.g"]] = paste0(
      oncokb$vcf_ref, ">", oncokb$vcf_alt
    )

      ## oncokb$snpeff_ontology <- snpeff_ontology$short[match(oncokb$Consequence, snpeff_ontology$eff)]
  
    oncokb$short <- dplyr::case_when(
      grepl("frameshift", oncokb$Consequence) & grepl("fs$", oncokb$HGVSp) ~ "trunc",
      grepl("stop", oncokb$Consequence) & grepl("^p\\.", oncokb$HGVSp) ~ "trunc",
      grepl("lost", oncokb$Consequence) ~ "trunc",
      grepl("missense", oncokb$Consequence) & grepl("^p\\.", oncokb$HGVSp) ~ "missense",
      grepl("splice", oncokb$Consequence) ~ "splice",
      grepl("inframe_(insertion|deletion)", oncokb$Consequence) ~ "inframe",
      grepl("upstream", oncokb$Consequence) ~ "upstream",
      grepl("(5|3)_prime_UTR_variant", oncokb$Consequence) ~ "UTR",
      # Full HGVS frameshifts and immediate termination at the changed residue.
      # Fallback only: preserve existing classifications of compound consequences.
      grepl("frameshift", oncokb$Consequence) & (
        grepl("fs(Ter|\\*)([0-9]+|\\?)\\)?$", oncokb$HGVSp) |
        grepl("^p\\.\\(?[A-Za-z]+[0-9]+(Ter|\\*)\\)?$", oncokb$HGVSp)
      ) ~ "trunc",
      TRUE ~ NA_character_
    )

    oncokb <- parse_oncokb_tier(
      oncokb,
      tx_cols = c("LEVEL_1", "LEVEL_2"),
      rx_cols = c("LEVEL_R1"),
      dx_cols = c("LEVEL_Dx1"),
      px_cols = c("LEVEL_Px1")
    )

    # coerce_column_tuples <- list(
    #   c("altered_copies", "total_copies")
    # )
    # current_nms <- names(oncokb)
    # for (col in coerce_column_tuples) {
    #   # if (col[1] %in% current_nms && !col[2] %in% current_nms) {
    #   current_nms[current_nms == col[1]] <- col[2]
    #   # }
    # }
    # names(oncokb) <- current_nms
    return(
      oncokb[, {
        ENV = environment()
        main = function() {
          if (!exists("major.count", where = ENV)) {
            major.count = NA_real_
          }
          if (!exists("minor.count", where = ENV)) {
            minor.count = NA_real_
          }
          if (!exists("major_snv_copies", where = ENV)) {
            major_snv_copies = NA_real_
          }
          if (!exists("minor_snv_copies", where = ENV)) {
            minor_snv_copies = NA_real_
          }
          if (!exists("altered_copies", where = ENV)) {
            altered_copies = NA_real_
          }
          if (!exists("segment_cn", where = ENV)) {
            segment_cn = NA_real_
          }
          if (
              !exists("ref", mode = "character", where = ENV)
              && !exists("ref", mode = "numeric", where = ENV)
          ) {
            ref = NA_real_
          }
          if (
              !exists("alt", mode = "character", where = ENV)
              && !exists("alt", mode = "numeric", where = ENV)
          ) {
            alt = NA_real_
          }
          if (
            !exists("VAF", mode = "character", where = ENV)
            && !exists("VAF", mode = "numeric", where = ENV)
          ) {
            VAF = alt / (ref + alt)
          }
          if (!exists("is_multi_hit_per_gene", mode = "character", where = ENV)) {
            is_multi_hit_per_gene = NA
          }
          out = list(
            gene = Hugo_Symbol,
            gene_summary = GENE_SUMMARY,
            role = Role,
            variant.g = paste(Chromosome, ":", Start_Position, "-", End_Position, " ", variant.g, sep = ""),
            variant.c = HGVSc,
            variant.p = HGVSp,
            annotation = Consequence,
            type = short,
            tier = tier,
            tier_description = tier_factor,
            variant_summary = VARIANT_SUMMARY,
            therapeutics = tx_string,
            resistances = rx_string,
            diagnoses = dx_string,
            prognoses = px_string,
            distance = NA_integer_,
            effect = MUTATION_EFFECT,
            effect_description = MUTATION_EFFECT_DESCRIPTION,
            major_count = major.count,
            minor_count = minor.count,
            major_snv_copies = major_snv_copies,
            minor_snv_copies = minor_snv_copies,
            # total_copies, ## total_copies gets converted to estimated_altered_copies downstream
            altered_copies = altered_copies,
            segment_cn = segment_cn,
            ref = ref,
            alt = alt,
            VAF = VAF,
            vartype = "SNV",
            track = "variants",
            source = "oncokb_maf",
            is_multi_hit_per_gene = is_multi_hit_per_gene,
            Chromosome = Chromosome,
            vcf_pos = vcf_pos,
            Tumor_Seq_Allele2 = Tumor_Seq_Allele2,
            vcf_ref = vcf_ref,
            vcf_alt = vcf_alt,
            ## transcript_id: prefer MAF Transcript_ID, fall back to Feature.
            ## Both are populated by the upstream OncoKB annotator from the
            ## snpEff-derived transcript (e.g. "NM_022552.4").
            transcript_id = {
              tx_id_col <- if (exists("Transcript_ID", where = ENV)) {
                as.character(Transcript_ID)
              } else {
                rep(NA_character_, length(Hugo_Symbol))
              }
              feature_col <- if (exists("Feature", where = ENV)) {
                as.character(Feature)
              } else {
                rep(NA_character_, length(Hugo_Symbol))
              }
              ifelse(!is.na(tx_id_col) & nzchar(tx_id_col), tx_id_col, feature_col)
            }
          )
          return(out)
        }
        main()
      }]
    )
  }
  return(empty_output_oncokb)
}






merge_annotations = function(onco, annotated_vcf, fields = Skilift:::echtvar_vcf_fields) {
  is_vcf_path = is.character(annotated_vcf) && length(annotated_vcf) == 1
  if (is_vcf_path && !all(file.exists(annotated_vcf))) stop("annotated_vcf path does not exist to merge with oncotable")
  if (is_vcf_path) {
    is_bcf = grepl("\\.bcf$", annotated_vcf, ignore.case = TRUE)
    if (is_bcf) {
      bcftools = Sys.which("bcftools")
      if (bcftools == "") stop("bcftools not found in the system PATH; it is needed to read a BCF annotated_vcf")
      tmp_vcf = tempfile(fileext = ".vcf.gz")
      on.exit(unlink(c(tmp_vcf, paste0(tmp_vcf, ".tbi"))), add = TRUE)
      rc = system2(bcftools, c("view", "-Oz", "-o", shQuote(tmp_vcf), shQuote(annotated_vcf)))
      if (rc != 0) stop("bcftools could not convert annotated_vcf to VCF: ", annotated_vcf)
      system2(bcftools, c("index", "-t", "-f", shQuote(tmp_vcf)))
      annotated_vcf = tmp_vcf
    }
    annotated_vcf = gGnome:::read_vcf(annotated_vcf)
  }

  is_vcf_granges = inherits(annotated_vcf, "GRanges")
  if (!is_vcf_granges) {
    annotated_vcf = as(annotated_vcf, "GRanges")
  }
  if (!is_vcf_granges) stop("annotated_vcf must be coercible to a VCF/BCF file or a GRanges object")
  vcf = annotated_vcf
  
  vcf$REF = as.character(vcf$REF)
  vcf$ALT = as.character(S4Vectors::unstrsplit(vcf$ALT))
  # nc_ref = nchar(vcf$REF)
  # nc_alt = nchar(vcf$ALT)
  # vtype = data.table::fcase(
  #   nc_ref == 1 & nc_alt == 1, "SNV",
  #   nc_ref > 1 & nc_alt == 1, "DEL",
  #   nc_ref == 1 & nc_alt > 1, "INS",
  #   default = "OTHER"
  # )
  # maf_alt = data.table::fcase(
  #   vtype == "DEL", "-",
  #   vtype == "INS", substring(vcf$ALT, 2),
  #   default = vcf$ALT
  # )
  dtvcf = gUtils::gr2dt(vcf)
  # dtvcf$maf_alt = maf_alt
  # dtvcf[, vkey := paste(seqnames, start, maf_alt)]
  dtvcf[, vkey := paste(sub("^chr", "", as.character(seqnames)), start, ALT, sep = "-___-")]
  # data.table::setkey(dtvcf, vkey)


  for (col in names(dtvcf)) {
    is_list = inherits(dtvcf[[col]], c("list", "List"))
    is_atomic_character = ! is_list && is.character(dtvcf[[col]])
    is_any_character = is_list && any(sapply(dtvcf[[col]], function(x) any(is.character(x))))
    # is_character = any(grepl("character", collapse::vclasses(dtvcf[[col]])))
    is_character = is_atomic_character || is_any_character
    if (!is_list) next
    if (!is_character) next
    dtvcf[[col]] = S4Vectors::unstrsplit(dtvcf[[col]])
  }
  

  onco = onco[order(
    GenomeInfoDb::rankSeqlevels(Chromosome), 
    vcf_pos
  )]

  onco$IX = seq_len(NROW(onco))

  onco[, vkey := paste(sub("^chr", "", as.character(Chromosome)), vcf_pos, vcf_alt, sep = "-___-")]
  onco = merge(
    onco,
    base::subset(
      dtvcf,
      select = c("vkey", fields)
    ),
    all.x = TRUE,
    by = "vkey",
    suffixes = c("", "___VCF")
  )
  onco = base::subset(
    onco,
    select = grep("___VCF", names(onco), value = TRUE, invert = TRUE)
  )
  data.table::setorder(onco, IX)
  suppressWarnings({
    onco$vkey = NULL
    onco$IX = NULL
  })

  return(onco)

}

is_oncotable_echtvar_annotated = function(ot) {
  is_data_table = inherits(ot, "data.table") || inherits(ot, "data.frame")
  if (!is_data_table) return(NA)

  has_echtvar_fields = any(Skilift:::echtvar_vcf_fields %in% names(ot))
  return(has_echtvar_fields)
}

#' Format echtvar annotations using the packaged class-icon mappings.
parse_echtvar_oncotable = function(ot) {
  if (!Skilift:::is_oncotable_echtvar_annotated(ot)) return(ot)
  # Fields absent from the archive are treated as missing values, so each icon is built from what is there.
  for (field in setdiff(Skilift:::echtvar_vcf_fields, names(ot))) ot[[field]] <- NA_character_
  for (name in c("AlphaMissense", "SIFT", "Polyphen2_HVAR", "Clinvar")) {
    mapping <- .class_icon_mapping(name)
    mapping$columns <- NULL
    class(mapping) <- "list"
    if (isTRUE(mapping$require_snv)) {
      mapping$inputs$ref <- "vcf_ref"
      mapping$inputs$alt <- "vcf_alt"
    }
    # Older oncotables may not carry SIFT/Polyphen scores; preserve that absence.
    score_column <- switch(name, SIFT = "dbNSFP_SIFT_score",
      Polyphen2_HVAR = "dbNSFP_Polyphen2_HVAR_score", NULL)
    if (!is.null(score_column) && score_column %in% names(ot)) {
      mapping$inputs$score <- score_column
      mapping$score <- list(input = "score")
    }
    ot[[name]] <- .class_icon_values(ot, .class_icon_mapping(mapping))
  }
  ot
}


#' @title oncotable
#' @description
#'
#' @param somatic_variant_annotations Path to annotated.bcf file
#' @param fusions Path to fusion.rds file
#' @param jabba_gg Path to jabba.simple.rds file
#' @param events Path to complex.rds file
#' @param signature_counts Path to signature_counts.txt file
#' @param karyograph Optional path to the karyograph.rds file
#' @param oncokb_snv Path to oncokb MAF file
#' @param oncokb_cna Path to oncokb CNA file
#' @param gencode_gr GRanges object with gencode annotations
#' @param amp.thresh SCNA amplification threshold to call an amp as a function of ploidy (4)
#' @param del.thresh SCNA deletion threshold for (het) del as a function of ploidy (by default cn = 1 will be called del, but this allows additoinal regions in high ploidy tumors to be considered het dels)
#' @param verbose logical flag
#' @export
oncotable <- function(
    pair,
    somatic_variant_annotations = NULL,
    fusions = NULL,
    jabba_gg = NULL,
    karyograph = NULL,
    events = NULL,
    signature_counts = NULL,
    multiplicity = NULL,
    oncokb_snv = NULL,
    oncokb_cna = NULL,
    oncokb_fusions = NULL,
    oncokb_intragenic_deletions = NULL,
    oncokb_intragenic_duplications = NULL,
    gencode,
    cytoband,
    verbose = TRUE,
    amp.thresh = 4,
    filter = "PASS",
    del.thresh = 0.5,
    somatic_variant_annotations_fields = Skilift:::echtvar_vcf_fields
    ) {
  out <- data.table()

  ## if ("type" %in% names(mcols(gencode))) {
  ##     pge <- gencode %Q% (type == "gene" & gene_type == "protein_coding")
  ## } else {
  ##   pge <- gencode %Q% (gene_type == "protein_coding")
  ## }

  
  if ("type" %in% names(mcols(gencode))) {
    ## pge <- gencode %Q% (type == "gene" & gene_type == "protein_coding")
    pge = (
      gencode
      %Q% (type == "gene")
      %Q% (order(
        GenomeInfoDb::rankSeqlevels(as.character(seqnames)),
        -rank(width))
      ) %Q% (!duplicated(gene_name))
    )
  } else {
    pge <- gencode %Q% (gene_type == "protein_coding")
  }




  ## collect gene fusions
  # prefer fusions from oncokb
  if (!is.na(oncokb_fusions) && !is.null(oncokb_fusions) && file.exists(oncokb_fusions)) {
      ## FIXME: the logic to grab coordinates doesn't make sense for fusions. Should take into account the actual junction + gene name..
    out <- rbind(
      out,
      collect_oncokb_fusions(oncokb_fusions, pge, cytoband, verbose),
      fill = TRUE,
      use.names = TRUE
    )
  } else {
    out <- rbind(
      out,
      collect_gene_fusions(fusions, pge, verbose),
      fill = TRUE,
      use.names = TRUE
    )
  }

  if ( (
      !any(is.na(oncokb_intragenic_deletions))
    && !is.null(oncokb_intragenic_deletions)
    && all(file.exists(oncokb_intragenic_deletions))
  ) || (
    !any(is.na(oncokb_intragenic_duplications))
    && !is.null(oncokb_intragenic_duplications)
    && all(file.exists(oncokb_intragenic_duplications))    
  ) ) {
      ## FIXME: the logic to grab coordinates doesn't make sense for fusions. Should take into account the actual junction + gene name..
    out <- rbind(
      out,
      collect_oncokb_intragenic(
        oncokb_intragenic_deletions = oncokb_intragenic_deletions,
        oncokb_intragenic_duplications = oncokb_intragenic_duplications,
        pge,
        cytoband,
        verbose
      ),
      fill = TRUE,
      use.names = TRUE
    )
  } else {
    out <- rbind(
      out,
      collect_gene_fusions(fusions, pge, verbose),
      fill = TRUE,
      use.names = TRUE
    )
  }

  ## collect complex events
  out <- rbind(
    out,
    collect_complex_events(events, verbose),
    fill = TRUE,
    use.names = TRUE
  )

  ## collect copy number
  # prefer oncokb cna
  if (!is.na(oncokb_cna) && !is.null(oncokb_cna) && file.exists(oncokb_cna)) {
    out <- rbind(
      out,
      collect_oncokb_cna(oncokb_cna, jabba_gg, pge, amp.thresh, del.thresh, karyograph, verbose),
      fill = TRUE,
      use.names = TRUE
    )
  } else {
    out <- rbind(
      out,
      collect_copy_number_jabba(jabba_gg, pge, amp.thresh, del.thresh, verbose, karyograph),
      fill = TRUE,
      use.names = TRUE
    )
  }

  ## collect gene mutations
  # prefer oncokb snv
  if (!is.na(oncokb_snv) && !is.null(oncokb_snv) && file.exists(oncokb_snv)) {
    out <- rbind(
      out,
      collect_oncokb(oncokb_snv, multiplicity, verbose),
      fill = TRUE,
      use.names = TRUE
    )
  } else {
    out <- rbind(
      out,
      collect_gene_mutations(somatic_variant_annotations, jabba_gg, filter, verbose),
      fill = TRUE,
      use.names = TRUE
    )
  }

  is_vcf_present = (
    !is.null(somatic_variant_annotations) 
    && !any(is.na(somatic_variant_annotations)) 
    && all(file.exists(somatic_variant_annotations)) 
  )

  ## is_echtvar_vcf_present = is_vcf_present && all(grepl("echtvar", somatic_variant_annotations))

  ## if (is_echtvar_vcf_present) {
  ##   ## Added redundancy just in case the fields that get fed in don't contain the canonical nf-gos echtvar annotated fields
  ##   somatic_variant_annotations_fields = c(somatic_variant_annotations_fields, Skilift:::echtvar_vcf_fields)
  ##   somatic_variant_annotations_fields = unique(somatic_variant_annotations_fields)
  ## }

  are_small_variants_populated = (
    NROW(out$type) > 0
    && any(out$track %in% "variants")
  )

  are_somatic_variant_annotations_fields_in_vcf = FALSE
  if (is_vcf_present) {
    vcfheader = VariantAnnotation::scanVcfHeader(somatic_variant_annotations)
    fields_info = rownames(VariantAnnotation::info(vcfheader))
    fields_geno = rownames(VariantAnnotation::geno(vcfheader))
    fields_to_pass = unique(
      c(
        intersect(fields_info, Skilift:::echtvar_vcf_fields), ## redundancy to ensure these are added by default
        intersect(fields_geno, Skilift:::echtvar_vcf_fields), ## redundancy to ensure these are added by default
        intersect(fields_info, somatic_variant_annotations_fields),
        intersect(fields_geno, somatic_variant_annotations_fields)
      )
    )
    for (field in setdiff(somatic_variant_annotations_fields, fields_to_pass)) {
      message(paste("field", field, "not found in vcf"))
    }
    somatic_variant_annotations_fields = fields_to_pass
    are_somatic_variant_annotations_fields_in_vcf = NROW(somatic_variant_annotations_fields) > 0
  }

  if (is_vcf_present && are_small_variants_populated && are_somatic_variant_annotations_fields_in_vcf) {
    ## merge echtvar
    out <- Skilift:::merge_annotations(
      onco = out, 
      annotated_vcf = somatic_variant_annotations, 
      fields = somatic_variant_annotations_fields
    )
  }

  ## add gene locations
  gene_locations <- readRDS(system.file("extdata", "data", "gene_locations.rds", package = "Skilift"))

  # Merge gene locations and create location string
  if ("gene" %in% names(out)) {
    out[gene_locations,
      gene_location := paste0(i.seqnames, ":", i.start, "-", i.end),
      on = c(gene = "gene_name")
    ]
  }

  out$id <- pair

  # remove all rows for which data was not passed
  out <- out[!is.na(type)]

  # coerce all empty strings to NA without affecting columns of levels
  out <- out[, lapply(.SD, function(x) {
    if (is.factor(x)) x <- as.character(x) # Convert factors to characters
    ifelse(x == "", NA_character_, x) # Replace empty strings with NA
  })]

  if (verbose) message("done processing sample")
  return(out)
}

#' @name create_oncotable
#' @title create_oncotable
#' @description
#'
#' function to create oncotable for use with filtered_events_json
#'
#' @param cohort Cohort object containing sample information
#' @param amp_thresh_multiplier amp.thresh for oncotable is amp_thresh_multiplier*ploidy
#' @param gencode file to gencode annotations (uses v29lift37 by default)
#' @param outdir path to directory in which to write oncotable outputs
#' @param cores number of cores for parallel processing
#' @return None
#' @export
#' @author Shihab Dider, Joel Rosiene
create_oncotable <- function(
    cohort,
    amp_thresh_multiplier = 1.5,
    gencode = Skilift::get_default_gencode(),
    cytoband = system.file("extdata", "data", "cytoband.rds", package = "Skilift"),
    outdir,
    cores = 1,
    somatic_variant_annotations_fields = Skilift:::echtvar_vcf_fields) {
  if (!inherits(cohort, "Cohort")) {
    stop("Input must be a Cohort object")
  }

  if (nrow(cohort$inputs) == 0) {
    stop("No samples found in the cohort")
  }

  if (Sys.which("bcftools") == "") {
    stop("bcftools is not available on the system PATH. Try `module load htslib` first or install it.")
  } else {
    message("bcftools is available.")
  }

  if (gencode == "/gpfs/data/imielinskilab/DB/GENCODE/gencode.v19.annotation.gtf.nochr.rds") {
    message("using default gencode: /gpfs/data/imielinskilab/DB/GENCODE/gencode.v19.annotation.gtf.nochr.rds")
  }

  gencode <- process_gencode(gencode)
  cytoband <- process_cytoband(cytoband)

  if (amp_thresh_multiplier == 1.5) {
    message("using default amp_thres_multiplier: 1.5")
  }

  # Create output directory if it doesn't exist
  if (!dir.exists(outdir)) {
    dir.create(outdir, recursive = TRUE)
  }

  # Create a copy of the cohort to modify
  updated_cohort <- cohort

  # Add oncotable column if it doesn't exist
  if (!"oncotable" %in% names(updated_cohort$inputs)) {
    updated_cohort$inputs[, oncotable := NA_character_]
  }

  jabba_column = Skilift::DEFAULT_JABBA(object = cohort)

  futile.logger::flog.threshold("ERROR")
  iterfun = function(i) {
    main = function() {
      row <- cohort$inputs[i]

      # Create output directory for this pair
      pair_outdir <- file.path(outdir, row$pair)
      if (!dir.exists(pair_outdir)) {
        dir.create(pair_outdir, recursive = TRUE)
      }

      # Get ploidy from jabba output, default to 2 if missing
      ploidy <- 2 # Default ploidy
      jabba_path = row[[jabba_column]]
      if (!is.null(jabba_path) && all(file.exists(jabba_path))) {
        ploidy_ggraph <- tryCatch(
          {
            process_jabba(row[[jabba_column]])
          },
          error = function(e) {
            msg <- sprintf("Error reading JaBbA file for %s: %s. Using default ploidy of 2.", row$pair, e$message)
            warning(msg)
          }
        )

        if (!is.null(ploidy_ggraph)) {
          ploidy <- ifelse(
            !is.null(ploidy_ggraph$meta$ploidy),
            ploidy_ggraph$meta$ploidy,
            ploidy_ggraph$ploidy
          )
        }
      }

      # amp_thresh <- amp_thresh_multiplier * ploidy
      amp_thresh = amp_thresh_multiplier
      message(paste("Processing", row$pair, "using amp.thresh of", amp_thresh))


      # Run oncotable for this pair
      oncotable_result <- oncotable(
        pair = row[["pair"]],
        somatic_variant_annotations = row[["somatic_variant_annotations"]],
        fusions = row[["fusions"]], 
        jabba_gg = row[[jabba_column]],
        karyograph = row[["karyograph"]],
        events = row[["events"]],
        signature_counts = row[["signature_counts"]],
        multiplicity = row[["multiplicity"]],
        oncokb_snv = row[["oncokb_snv"]],
        oncokb_cna = row[["oncokb_cna"]],
        oncokb_fusions = row[["oncokb_fusions"]],
        oncokb_intragenic_deletions = row[["oncokb_intragenic_deletions"]],
        oncokb_intragenic_duplications = row[["oncokb_intragenic_duplications"]],
        gencode = gencode,
        cytoband = cytoband,
        verbose = TRUE,
        amp.thresh = amp_thresh,
        filter = "PASS",
        del.thresh = 0.5,
        somatic_variant_annotations_fields = somatic_variant_annotations_fields
      )

      if (!is.null(oncotable_result)) {
        # Save successful results
        oncotable_path <- file.path(pair_outdir, "oncotable.rds")
        saveRDS(oncotable_result, oncotable_path)
        fwrite(oncotable_result, file.path(pair_outdir, "oncotable.txt"))
        return(list(index = i, path = oncotable_path))
      }
    }
    tryCatchLog(
      main(),
      error = function(e) {
        print(sprintf("Unexpected error processing %s: %s", cohort$inputs[i]$pair, e$message))
        return(NULL)
      }
    )
  }
  results <- mclapply(seq_len(nrow(cohort$inputs)), iterfun, mc.cores = cores, mc.preschedule = FALSE)


  # Update oncotable paths in the cohort
  results <- Filter(Negate(is.null), results)
  for (result in results) {
    updated_cohort$inputs[result$index, oncotable := result$path][]
  }
  message(sprintf("\nProcessing complete - results written to %s", outdir))

  return(updated_cohort)
}

#' Create filtered events directly from variants
#'
#' Convert variant files or tables to the event-record JSON array used
#' by gOS, without oncotable annotation or driver filtering.
#'
#' @param direct_input Variants accepted by read_any_variants().
#' @param sample_column Input column containing sample identifiers. Records
#'   retain input order; each record's sample field identifies its sample.
#' @param schema Named character vector or named list mapping input columns
#'   to JSON field names, for example c(Genes = "gene", Type = "vartype",
#'   Amino.Acid.Change = "Variant"). Sources refer to columns returned by
#'   read_any_variants(), including its normalized coordinate/allele names.
#'   A JSON file path or inline JSON object is also accepted. String entries map
#'   input column names to output fields. Numeric descriptors are output-keyed:
#'   list(gnomad_af = list(column = "gnomad_211_af", viewType = "formatted-number",
#'   missing = list(-1, ""), default = 0)). They share annotation-column semantics:
#'   missing tokens become NA; an optional finite numeric default fills NA.
#'   Conversion occurs after annotation joins, before post_hoc_modification.
#'   Alternatively, use the existing gOS descriptor list convention: each
#'   descriptor has id, title and dataIndex (input column), and its list name
#'   is the output field (or dataIndex when unnamed). Unmapped input columns
#'   are omitted, except fields already named as standard gOS event fields.
#'   Dots in output names denote nested object paths, such as AlphaMissense.score;
#'   dots in source column names remain literal. Missing children (NA or NULL)
#'   are omitted, and an object with no present children is emitted as {}.
#'   Empty strings, zero and FALSE are retained. Parent/child path conflicts,
#'   including paths beneath standard event fields, are rejected.
#'   Each output path component must match [A-Za-z_][A-Za-z0-9_]*. Invalid
#'   names require explicit schema remapping; names are never silently sanitized.
#'   A generated output_events.schema.json instead selects final-event replay:
#'   no joins, post-hoc modifications or coordinate/display changes are applied.
#'   Supplying annotations or post_hoc_modification during replay is an error.
#' @param out_file Optional JSON output path.
#' @param return_table Return the data.table instead of JSON (default FALSE).
#' @param pair Optional sample identifier for all records. Mutually exclusive
#'   with sample_column. Otherwise an existing sample field is retained.
#' @param annotations Optional right input or named annotation-source descriptors
#'   accepted by left_join_events(). Joins run before JSON field projection;
#'   added annotation columns are retained automatically, and schema may rename
#'   them. Source descriptors can disable ALT/transcript matching when absent.
#' @param post_hoc_modification Optional function applied to projected events
#'   before nested object assembly and serialization, for example post_hoc_myeloseqer().
#' @return A jsonlite JSON string, or a data.table when return_table is TRUE.
#'   Empty inputs return an empty JSON array. Missing top-level annotations are null.
#'   Nested objects are list-columns when return_table is TRUE.
#' @details Genome_Location is derived from coordinates when absent. For small
#'   variants with coordinates and REF/ALT, Variant_g is formatted as
#'   chromosome:start-end REF>ALT, replacing supplied locus-only values.
#'   Indels use the first (VCF anchor) base for both display endpoints; genomic
#'   start/end coordinates and Genome_Location retain their original spans.
#'   Otherwise supplied Variant_g is retained. Variant falls back to Variant_g
#'   when absent; type falls back to vartype. Rows are not deduplicated.
#'   Small substitutions and indels use vartype = "SNV" for the gOS location
#'   renderer; type retains its supplied consequence or variant classification.
#'   Multi-breakpoint loci retain one fusion record. Variant_g displays ordered
#'   chromosome:position breakpoints; exported fusion_gene_coords and Genome_Location
#'   contain 250-base flanks for gOS navigation. Exact coordinates are retained
#'   through joins and post_hoc_modification. Missing fusion_genes falls back to
#'   gene, and missing type/vartype to fusion.
#'   Rows lacking genomic coordinates (for example negative controls) are
#'   omitted with a warning because they are not genomic event records.
#' @export
create_filtered_events_direct <- function(
    direct_input,
    sample_column = NULL,
    schema = NULL,
    out_file = NULL,
    return_table = FALSE,
    pair = NULL,
    annotations = NULL,
    post_hoc_modification = NULL
) {
  scalar_name <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
  if (!is.null(sample_column) && !scalar_name(sample_column)) stop("sample_column must be a single column name")
  if (!is.null(pair) && !scalar_name(pair)) stop("pair must be a single non-missing sample identifier")
  if (!is.null(pair) && !is.null(sample_column)) stop("Use pair or sample_column, not both")
  if (!is.null(out_file) && !scalar_name(out_file)) stop("out_file must be a single file path")
  if (!is.logical(return_table) || length(return_table) != 1L || is.na(return_table)) {
    stop("return_table must be TRUE or FALSE")
  }

  mapping <- .event_schema_mapping(schema)
  if (!is.null(attr(mapping, "event_replay", exact = TRUE))) {
    if (length(annotations) || !is.null(post_hoc_modification)) {
      stop("Final-event replay cannot apply annotations or post_hoc_modification")
    }
    events <- .event_replay_project(.event_replay_read(direct_input, mapping), mapping)
    if (!is.null(sample_column)) {
      if (!sample_column %in% names(events)) stop("Sample column not found: ", sample_column)
      samples <- as.character(events[[sample_column]])
      if (anyNA(samples) || any(!nzchar(samples))) stop("Sample identifiers must not be missing or empty")
      data.table::set(events, j = "sample", value = samples)
    }
    if (!is.null(pair)) data.table::set(events, j = "sample", value = rep(pair, nrow(events)))
    .event_validate_objects(events)
    json <- .event_json(events)
    if (!is.null(out_file)) writeLines(json, out_file, useBytes = TRUE)
    if (return_table) return(events)
    return(json)
  }
  variants <- read_any_variants(direct_input, schema = mapping)
  annotation_fields <- character()
  if (!is.null(annotations)) {
    original_fields <- data.table::copy(names(variants))
    variants <- left_join_events(variants, annotations)
    annotation_fields <- setdiff(names(variants), original_fields)
  }
  missing_sources <- setdiff(names(mapping), names(variants))
  if (length(missing_sources)) stop("Schema input columns not found: ", paste(missing_sources, collapse = ", "))
  if (!is.null(sample_column) && !sample_column %in% names(variants)) {
    stop("Sample column not found: ", sample_column)
  }
  samples <- if (!is.null(sample_column)) as.character(variants[[sample_column]]) else NULL
  if (!is.null(samples) && (anyNA(samples) || any(!nzchar(samples)))) {
    stop("Sample identifiers must not be missing or empty")
  }

  field_types <- list(
    id = NA_character_, gene = NA_character_, fusion_genes = NA_character_,
    fusion_gene_coords = NA_character_, fusion_cn = NA_real_, vartype = NA_character_,
    type = NA_character_, Variant_g = NA_character_, Variant = NA_character_,
    estimated_altered_copies = NA_real_, segment_cn = NA_real_, ref = NA_real_,
    alt = NA_real_, VAF = NA_real_, Genome_Location = NA_character_, Tier = NA_integer_,
    role = NA_character_, gene_summary = NA_character_, variant_summary = NA_character_,
    effect = NA_character_, effect_description = NA_character_, therapeutics = NA_character_,
    resistances = NA, diagnoses = NA_character_, prognoses = NA_character_,
    is_multi_hit_per_gene = NA, tertiary_field = NA_character_,
    seqnames = NA_character_, start = NA_integer_, end = NA_integer_, sample = NA_character_
  )
  fields <- union(union(names(field_types), unname(mapping)), setdiff(annotation_fields, names(mapping)))
  .event_output_paths(fields)
  sources <- stats::setNames(fields, fields)
  sources[unname(mapping)] <- names(mapping)
  selected <- sources %in% names(variants)
  events <- variants[, unname(sources[selected]), with = FALSE]
  data.table::setnames(events, names(sources)[selected])
  columns <- attr(mapping, "event_columns", exact = TRUE)
  if (length(columns)) {
    columns <- .event_columns(columns, names(variants))
    rows <- seq_len(nrow(variants))
    for (column in columns) {
      data.table::set(events, j = column$output, value = .event_column_values(variants, rows, column))
    }
  }
  for (field in names(field_types)[!names(field_types) %in% names(events)]) {
    data.table::set(events, j = field, value = rep(field_types[[field]], nrow(variants)))
  }
  if (!is.null(samples)) data.table::set(events, j = "sample", value = samples)
  if (!is.null(pair)) data.table::set(events, j = "sample", value = rep(pair, nrow(events)))

  absent <- function(x) is.na(x) | (is.character(x) & !nzchar(x))
  location <- rep(NA_character_, nrow(variants))
  located <- !is.na(variants$seqnames) & !is.na(variants$start) & !is.na(variants$end)
  location[located] <- paste0(variants$seqnames[located], ":", variants$start[located], "-", variants$end[located])
  fusion_rows <- which(!absent(events$fusion_gene_coords))
  if (length(fusion_rows)) {
    location[fusion_rows] <- events$fusion_gene_coords[fusion_rows]
    for (field in c("type", "vartype", "fusion_genes")) {
      fill <- fusion_rows[absent(events[[field]][fusion_rows])]
      if (length(fill)) data.table::set(events, i = fill, j = field,
        value = if (field == "fusion_genes") events$gene[fill] else rep("fusion", length(fill)))
    }
  }
  fill <- which(absent(events$Genome_Location))
  if (length(fill)) data.table::set(events, i = fill, j = "Genome_Location", value = location[fill])
  allele_location <- rep(NA_character_, nrow(variants))
  alleles <- located & !absent(variants$REF) & !absent(variants$ALT)
  allele_location[alleles] <- paste0(location[alleles], " ", variants$REF[alleles], ">", variants$ALT[alleles])
  indels <- which(alleles & nchar(variants$REF) != nchar(variants$ALT))
  if (length(indels)) allele_location[indels] <- paste0(variants$seqnames[indels],
    ":", variants$start[indels], "-", variants$start[indels], " ",
    variants$REF[indels], ">", variants$ALT[indels])
  allele_location[fusion_rows] <- location[fusion_rows]
  if (length(fusion_rows)) {
    allele_location[fusion_rows] <- gsub(
      "(:[0-9]+)-[0-9]+", "\\1", location[fusion_rows])
    allele_location[fusion_rows] <- gsub(
      ",", ", ", allele_location[fusion_rows], fixed = TRUE)
  }
  small_variants <- alleles & !seq_len(nrow(events)) %in% fusion_rows
  for (field in c("type", "vartype")) {
    small_variants <- small_variants & !grepl("fusion", events[[field]], ignore.case = TRUE)
  }
  fill <- which(small_variants | seq_len(nrow(events)) %in% fusion_rows | absent(events$Variant_g))
  if (length(fill)) data.table::set(events, i = fill, j = "Variant_g", value = allele_location[fill])
  genomic_rows <- which(!absent(events$Variant_g) & grepl("^[^:[:space:]]+:", events$Variant_g))
  if (length(genomic_rows)) {
    genomic <- as.character(events$Variant_g[genomic_rows])
    chromosomes <- sub(":.*$", "", genomic)
    data.table::set(events, i = genomic_rows, j = "Variant_g",
      value = paste0(gUtils::remap_seqlevels(chromosomes, style = "NCBI"),
        substring(genomic, nchar(chromosomes) + 1L)))
  }
  fill <- which(absent(events$Variant))
  if (length(fill)) data.table::set(events, i = fill, j = "Variant", value = events$Variant_g[fill])
  fill <- which(absent(events$type))
  if (length(fill)) data.table::set(events, i = fill, j = "type", value = events$vartype[fill])
  small_type <- small_variants
  for (field in c("type", "vartype")) {
    small_type <- small_type | toupper(events[[field]]) %in%
      c("SNV", "SNP", "MNV", "MNP", "INDEL", "INS", "DEL", "INSERTION", "DELETION")
  }
  for (field in c("type", "vartype")) {
    small_type <- small_type & !grepl("fusion", events[[field]], ignore.case = TRUE)
  }
  small_type[fusion_rows] <- FALSE
  if (any(!located)) {
    warning("Omitting ", sum(!located), " rows without genomic coordinates", call. = FALSE)
    events <- events[located]
    small_type <- small_type[located]
  }
  data.table::setcolorder(events, fields)
  if (is.function(post_hoc_modification)) {
      events = post_hoc_modification(events)
  }
  if (any(small_type)) data.table::set(events, i = which(small_type), j = "vartype", value = "SNV")
  fusion_rows <- which(!absent(events$fusion_gene_coords))
  if (length(fusion_rows)) {
    viewports <- vapply(strsplit(events$fusion_gene_coords[fusion_rows], ",", fixed = TRUE),
      function(intervals) {
        chromosome <- sub(":.*$", "", intervals)
        chromosome <- gUtils::remap_seqlevels(chromosome, style = "NCBI")
        start <- as.numeric(sub("^[^:]+:([0-9]+)-.*$", "\\1", intervals))
        end <- as.numeric(sub("^.*-([0-9]+)[+-]?$", "\\1", intervals))
        paste0(chromosome, ":", pmax(1, start - 250), "-",
          pmin(.Machine$integer.max, end + 250), collapse = ",")
      }, character(1))
    data.table::set(events, i = fusion_rows, j = "fusion_gene_coords", value = viewports)
    data.table::set(events, i = fusion_rows, j = "Genome_Location", value = viewports)
  }
  events <- .event_nest_fields(events)
  .event_validate_objects(events)
  json <- .event_json(events)
  if (!is.null(out_file)) writeLines(json, out_file, useBytes = TRUE)
  if (return_table) return(events)
  json
}
    

#' @name create_filtered_events
#' @title create_filtered_events
#' @description
#' Create filtered events for a single sample
#'
#' @param pair patient id
#' @param oncotable oncotable task output
#' @param jabba_gg JaBbA output ggraph or complex
#' @param direct_input direct input variants
#' @param out_file path to write json
#' @param return_table TRUE/FALSE whether to return the data.table
#' @param fusion_coord_padding bp padding added to each side of each fusion partner range before reduction, for frontend IGV context (default: 250; use 0 for exact coordinates)
#' @return data.table or NULL
#' @export
create_filtered_events <- function(
    pair,
    oncotable,
    jabba_gg,
    out_file,
    return_table = FALSE,
    cohort_type = "paired",
    additional_columns = NULL,
    fusion_coord_padding = 250
    ) {
  ot <- readRDS(oncotable)

  possible_drivers = empty_oncotable = structure(list(gene = character(0), gene_summary = character(0), 
    role = character(0), value = integer(0), vartype = character(0), 
    type = character(0), tier = integer(0), tier_description = character(0), 
    variant_summary = character(0), therapeutics = character(0), 
    resistances = logical(0), diagnoses = character(0), prognoses = character(0), 
    effect = character(0), effect_description = character(0), 
    fusion_genes = character(0), footprint = character(0), fusion_gene_coords = character(0), 
    track = character(0), source = character(0), variant.g = character(0), 
    variant.c = character(0), variant.p = character(0), annotation = character(0), 
    distance = logical(0), major_count = numeric(0), minor_count = numeric(0), 
    major_snv_copies = numeric(0), minor_snv_copies = numeric(0), 
    altered_copies = numeric(0), segment_cn = integer(0), ref = integer(0), 
    alt = integer(0), VAF = numeric(0), gene_location = character(0), 
    id = character(0)), row.names = c(NA, 0L), class = c("data.table", 
                                                         "data.frame"))

    oncotable_col_to_filtered_events_col <- c(
        "id" = "id",
        "gene" = "gene",
        "fusion_genes" = "fusion_genes",
        "fusion_gene_coords" = "fusion_gene_coords",
        "value" = "fusion_cn",
        "vartype" = "vartype",
        "type" = "type",
        "variant.g" = "Variant_g",
        "variant.p" = "Variant",
        "altered_copies" = "estimated_altered_copies",
        "segment_cn" = "segment_cn",
        "ref" = "ref",
        "alt" = "alt",
        "VAF" = "VAF",
        "gene_location" = "Genome_Location",
        "tier" = "Tier",
        "role" = "role",
        "gene_summary" = "gene_summary",
        "variant_summary" = "variant_summary",
        "effect" = "effect",
        "effect_description" = "effect_description",
        "therapeutics" = "therapeutics",
        "resistances" = "resistances",
        "diagnoses" = "diagnoses",
        "prognoses" = "prognoses",
        "is_multi_hit_per_gene" = "is_multi_hit_per_gene",
        "echtvar_fields" = "tertiary_field"
    )

    if (!is.null(additional_columns)) {
      is_list = inherits(additional_columns, "list")
      is_json_schema = FALSE
      if (is_list) {
        has_json_schema_fields = sapply(
          X = additional_columns, 
          FUN = function(x) {
            all(c("id", "title", "dataIndex") %in% names(x))
          }
        )
        is_json_schema = all(has_json_schema_fields)
      }
      if (is_json_schema) {
        IX = seq_len(NROW(additional_columns))
        lst = gGnome::transpose(lapply(
          X = IX, 
          FUN = function(ii) {
            x = additional_columns[ii]
            name_in_json = names(x)
            y = x[[1]]
            if (is.null(name_in_json)) {
              name_in_json = y[["dataIndex"]]
            }
            added_colnms = y[["dataIndex"]]
            viewType = y[["viewType"]]
            list(
              added_colnms = added_colnms,
              name_in_json = name_in_json,
              viewType = viewType
            )
          }
        ), ffun = c)
        added_colnms = lst$added_colnms
        name_in_json_vector = gsub("[[:space:]]+", "_", lst$name_in_json, perl = TRUE)
        viewType = lst$viewType
        # dt_schema = data.table::data.table(
        #   added_colnms,
        #   name_in_json = name_in_json_vector,
        #   viewType
        # )
      } else {
        added_colnms = names(additional_columns)
        if (is.null(added_colnms)) {
          added_colnms = additional_columns
        }
        added_colnms = ifelse(
          is.na(added_colnms) | added_colnms == "", 
          additional_columns, 
          added_colnms
        )
      }
      for (j in seq_len(NROW(additional_columns))) {
        if (is_json_schema) {
          name_in_json = name_in_json_vector[j]
        } else if (is_list) {
          name_in_json = additional_columns[[j]]
        } else {
          name_in_json = additional_columns[j]
        }
        col = added_colnms[j]
        oncotable_col_to_filtered_events_col[col] <- name_in_json
      }
    }


  res.final = Skilift:::change_names(possible_drivers, oncotable_col_to_filtered_events_col)

  if (NROW(ot) > 0) {
      # add a fusion_gene_coords column of NAs if no fusions
      if (!"fusion_gene_coords" %in% colnames(ot)) {
        ot[, fusion_genes := NA]
        ot[, fusion_gene_coords := NA]
      }
      # snvs <- ot[grepl("frameshift|missense|stop|disruptive", annotation, perl = TRUE)]
      snvs <- ot[ot$vartype == "SNV" & !is.na(ot$type)]
      if ("tier" %in% colnames(ot)) {
        snvs <- snvs[order(is.na(tier)), ]
      }
      if (NROW(snvs) > 0) {
        snvs[, is_unique_p := !is.na(variant.p) & !duplicated(cbind(gene, variant.p))]
        snvs[, is_unique_g := !duplicated(cbind(gene, variant.g))]
        # FIXME: variant.c should not be absent..
        ## remove_variant_c = FALSE
        ## if (is.null(snvs$variant.c)) {
        ##   snvs$variant.c = 1:NROW(snvs)
        ##   remove_variant_c = TRUE
        ## }
        snvs[, is_unique_c := !duplicated(cbind(gene, variant.c))]
        snvs <-  snvs[is_unique_p | (is_unique_g & is_unique_c)]
        snvs$is_unique_p = NULL
        snvs$is_unique_g = NULL
        snvs$is_unique_c = NULL
        ## if (remove_variant_c) snvs$variant.c = NA
        variant_concatenated = snvs[, paste(variant.p, "/", variant.c, sep = " ")]
        variant_concatenated = gsub(" / NA", "",
          gsub("NA / ", "",
            variant_concatenated,
            perl = TRUE
          ), perl = TRUE
        )
        snvs$variant.p = variant_concatenated
        ## snvs$variant.c = NULL
        rm("variant_concatenated")

        snvs = Skilift:::parse_echtvar_oncotable(snvs)
        
      }

      homdels <- ot[ot$type == "homdel",][, vartype := "HOMDEL"][, type := "SCNA"]
      amps <- ot[ot$type == "amp",][, vartype := "AMP"][, type := "SCNA"]
      fusions <- ot[ot$type == "fusion",] ## fusion vartype is either fusion or outframe_fusion
      complex_events = ot[ot$source == "complex",][, vartype := type][, type := "Complex SV"]
      fp = get0("footprint", as.environment(as.list(complex_events)), ifnotfound = rep_len(NA_character_, NROW(complex_events)))
      complex_events$gene_location = fp
    
      possible_drivers <- rbind(snvs, homdels, amps, fusions, complex_events, fill = TRUE)
      
  }


  filtered_events_columns <- names(possible_drivers)[names(possible_drivers) %in% names(oncotable_col_to_filtered_events_col)]

  res <- possible_drivers[, ..filtered_events_columns]
  intersected_columns <- intersect(filtered_events_columns, names(res))
  setnames(res, old = intersected_columns, new = oncotable_col_to_filtered_events_col[intersected_columns])

  dedup_field = c("gene", "vartype", "Variant")
  dedup_df = list()
  for (f in dedup_field) {
      dedup_df[[f]] = res[[f]]
  }
  dedup_df = as.data.frame(dedup_df)
  ix_duplicated = which(base::duplicated.data.frame(dedup_df))
  if (NROW(ix_duplicated) > 0) {
      res = res[-ix_duplicated]
  }
  ## res <- res %>% unique(., by = c("gene", "vartype", "Variant"))
  if (nrow(res) > 0) {
    res[, seqnames := tstrsplit(Genome_Location, ":", fixed = TRUE, keep = 1)]
    res[, start := tstrsplit(Genome_Location, "-", fixed = TRUE, keep = 1)]
    res[, start := tstrsplit(start, ":", fixed = TRUE, keep = 2)]
    res[, end := tstrsplit(Genome_Location, "-", fixed = TRUE, keep = 2)]
    res.mut <- res[vartype == "SNV"] ## FIXME: This is all small mutations, not just SNV
    if (nrow(res.mut) > 0) {
      ## FIXME: Doesn't do anything? maybe parse echtvar further here..

      NULL
    }
    res.fus = res[type == "fusion",] ## need to deal each class explicitly
    if (NROW(res.fus) > 0) {
      res.fus$fusion_gene_coords = gsub("(?<=,)[+-]|[+-](?=,)|[+-]$", "", res.fus$fusion_gene_coords, perl = TRUE)
      res.fus$gene = res.fus$fusion_genes
      is_intragenic = ! grepl("::", res.fus$fusion_genes)
      is_intragenic_del = is_intragenic & grepl("Del", res.fus$Variant)
      is_intragenic_ptd = is_intragenic & grepl("PTD", res.fus$Variant)
      is_noframe = res.fus$vartype == "fusion"
      is_inframe = res.fus$vartype == "inframe_fusion"
      is_outframe = res.fus$vartype == "outframe_fusion"
      ## If variant.p isn't found
      ## i.e. OncoKB isn't updated
      ## then only in frame or out of frame
      ## will be labeled
      variant.p.fus = base::get0(
        "Variant",
        as.environment(as.list(res.fus)),
        ifnotfound = rep_len("", NROW(res.fus))
      )
      fus_frame_label = data.table::fcase(
        is_inframe, "In-Frame",
        is_outframe, "Out-of-Frame",
        is_noframe, "",
        default = NA_character_
      )
      fus_intragenic_label = data.table::fcase(
        is_intragenic_del, "",
        is_intragenic_ptd, "",
        !is_intragenic, "Fusion",
        default = NA_character_
      )
      fus_frame_label = trimws(paste(fus_frame_label, fus_intragenic_label))
        
      # fus_frame_label
      if (any(is.na(fus_frame_label))) stop("A fusion was not labeled as inframe, outframe, or noframe")
      variant_label = paste(
          fus_frame_label,
          variant.p.fus
      )
      variant_label = trimws(variant_label)
      variant_label = gsub("[[:space:]]{2,}", "", variant_label)
      res.fus$Variant = variant_label
      ## Fudging around the coordinates a bit because of the frontend keying behavior
      ## gOS frontend expects that the genome location is unique..
      ## This may be violated by fusions that use the same breakpoint
      ## But may annotate a different event due to transcript ambiguity.
      coords = res.fus$fusion_gene_coords
      ix_present = ( function(x) { which(! ( is.na(x) | !nzchar(x) )) } )(coords)
      grl_coords = gUtils::parse.grl(coords[ix_present])
      if (!is.numeric(fusion_coord_padding) || length(fusion_coord_padding) != 1 ||
          is.na(fusion_coord_padding) || fusion_coord_padding < 0) {
        stop("fusion_coord_padding must be a single non-negative number")
      }
      grl_coords_red = GenomicRanges::reduce(grl_coords + fusion_coord_padding, ignore.strand = TRUE)
      padded_coords = gUtils::grl.string(grl_coords_red)
      ## padded_coords = GenomicRanges::reduce(gUtils::parse.grl(res.fus$fusion_gene_coords) + 250, ignore.strand = TRUE) %>% gUtils::grl.string()
      coord_tbl = data.table::data.table(fusion_gene_coords = padded_coords)[, .(listid = .I, .GRP, iix = seq_len(.N)), by = fusion_gene_coords][order(rank(listid))]
      
      ## coord_tbl = data.table::data.table(fusion_gene_coords = res.fus$fusion_gene_coords)[, .(listid = .I, .GRP, iix = seq_len(.N)), by = fusion_gene_coords][order(rank(listid))]
      coord_tbl[, is_duplicated := iix > 1]
      ## dlfus = Skilift:::dunlist(strsplit(res.fus$fusion_gene_coords, ","))
      dlfus = Skilift:::dunlist(unname(strsplit(padded_coords, ",")))
      dlfus = data.table::merge.data.table(dlfus, coord_tbl, by = "listid")
      matfus = stringr::str_split_fixed(dlfus$V1, pattern = ":|-", 3)
      dlfus$seqnames = matfus[,1]
      dlfus$start = as.integer(matfus[,2])
      dlfus$end = as.integer(matfus[,3])
      ## dlfus[, start_padded := start - 250L][]
      ## dlfus[, end_padded := end + 250L][]
      set.seed(10)
      ## dlfus[is_duplicated == TRUE, start_padded := round(jitter(start_padded, amount = 5)) - round(runif(1) * 5)][]
      ## dlfus[is_duplicated == TRUE, end_padded := round(jitter(end_padded, amount = 5)) + round(runif(1) * 5)]
      dlfus$start_padded = dlfus$start
      dlfus$end_padded = dlfus$end
      dlfus[is_duplicated == TRUE, start_padded := round(jitter(start_padded, amount = 5)) - round(runif(1) * 5)][]
      dlfus[is_duplicated == TRUE, end_padded := round(jitter(end_padded, amount = 5)) + round(runif(1) * 5)]      
      dlfus[, padded_fus_gene_coords := paste(
        seqnames,
        ":",
        start_padded, "-", end_padded, sep = ""
        ), by = listid][]
      var_gene_coords = character(NROW(res.fus))
      var_gene_coords[ix_present] = dlfus[, paste(padded_fus_gene_coords, collapse = ","), by = listid]$V1
      ## res.fus$fusion_gene_coords = dlfus[, paste(padded_fus_gene_coords, collapse = ","), by = listid]$V1
      res.fus$fusion_gene_coords = var_gene_coords
      dlfus[, padded_genome_location_coords := paste(
        seqnames,
        ":",
        start_padded, "-", seqnames, ":", end_padded, sep = ""
      ), by = listid][]
      ## res.fus$Genome_Location = dlfus[, paste(padded_genome_location_coords, collapse = "|"), by = listid]$V1
      res.fus$Genome_Location = res.fus$fusion_gene_coords

      res.fus$estimated_altered_copies = res.fus$fusion_cn

      ## Filtering Fusions based on COSMIC and Duncavage:
      ## If the exact match is found -
      ## remove any reverse reciprocal fusion
      fusions_curated = Skilift:::get_curated_fusions()
      fusions_recurrent = fusions_curated$fusions_recurrent

      blacklist = fusions_curated$blacklist
      fusions_recurrent = fusions_recurrent[!fusions_recurrent %in% blacklist]

      fus_lst = data.table::tstrsplit(fusions_recurrent, "::")
      forwards = paste(fus_lst[[1]], "::", fus_lst[[2]], sep = "")
      reverse = paste(fus_lst[[2]], "::", fus_lst[[1]], sep = "")

      fgenes = gsub("@.*", "", res.fus$fusion_genes)
      fgenes = gsub("\\([0-9]+\\)", "", fgenes, perl = TRUE)

      is_in_forward = fgenes %in% forwards
      is_in_reverse = fgenes %in% reverse
      ## Some are present in both directions,
      ## but are not well-curated. So leave them in.
      is_both_f_and_r = fgenes %in% forwards[forwards %in% reverse]
      is_valid = (
          is_in_forward & !is_in_reverse
      ) | is_both_f_and_r
      ## Other is anything that's completely outside of the list
      ## in either direction.
      is_other = ! fgenes %in% c(forwards, reverse)

      res.fus = base::subset(res.fus, subset = is_valid | is_other)
      
    }
    res.cn.dt = res.cn <- res[(
      type == "SCNA" ## FIXME: redundant logic for now
      | vartype %in% c("AMP", "HOMDEL")
    )]
    if (nrow(res.cn) > 0) {
      # jab <- readRDS(jabba_gg)
      # res.cn.gr <- GRanges(res.cn)
      # res.cn.dt
      # res.cn.gr <- gr.val(res.cn.gr, jab$nodes$gr, c("cn", "cn.low", "cn.high"))
      # res.cn.dt <- as.data.table(res.cn.gr)
      # FIXME: value is actually min_cn is renamed fusion_cn!!
      # Also, we already picked out the corresponding segment cn to use (min_cn)
      res.cn.dt$min_cn = res.cn.dt$fusion_cn 
      res.cn.dt[, estimated_altered_copies := abs(min_cn - 2)]
      res.cn.dt[, segment_cn := min_cn]
      res.cn.dt[, Variant := vartype]
      res.cn.dt$fusion_cn = NA_real_

      # To fix very small CNAs that can appear due to forcing in reciprocal
      # junctions with very small gaps.
      ## res.cn.dt = res.cn.dt[!res.cn.dt$node_width_jab < 1000,]
      # remove redundant columns since already added to Variant
      
      res.cn.dt[, c("min_cn", "cn", "cn.high", "cn.low", "width", "strand") := NULL]
    }
    res.complex = res[type == "Complex SV"]
    has_complex = NROW(res.complex) > 0
    ## initial pass to determine if anything is worth showing (non decoy chrom)
    if (has_complex) {
      loc_complex = res.complex[["Genome_Location"]]
      loc_complex = gsub(";", ",", loc_complex)
      grl_footprint = gUtils::parse.grl(loc_complex)
      snm = GenomeInfoDb::seqnames(grl_footprint)
      stdchrom = GenomeInfoDb::standardChromosomes(snm)
      is_snm_in_stdchrom = S4Vectors::`%in%`(snm, stdchrom)
      grl_footprint_subset = grl_footprint[is_snm_in_stdchrom]
      numelem = S4Vectors::elementNROWS(grl_footprint_subset)
      is_all_grl_in_stdchrom = numelem > 0
      ## has_complex = any(is_all_grl_in_stdchrom)
      grl_footprint = grl_footprint_subset[is_all_grl_in_stdchrom]
      res.complex = res.complex[is_all_grl_in_stdchrom]
      has_complex = NROW(res.complex) > 0
    }
    if (has_complex) {
      
      grlfp_1mb = GenomicRanges::reduce(grl_footprint + 0.5e6)
      grlfp_5mb = GenomicRanges::reduce(grl_footprint + 2.5e6)
      grlfp_10mb = GenomicRanges::reduce(grl_footprint + 5e6)
      
      get_arbitrary_loc = function(grl, return_string = TRUE) {
        grlfp = gUtils::grl.unlist(grl)
        grlfp = data.table::setDT(BiocGenerics::as.data.frame(grlfp))[]
        grlfp_subset = grlfp[, {
          byfun = function() {
            nr = NROW(.SD)
            has_three_or_more = nr >= 3
            if (!has_three_or_more) {
              return(.SD)
            }
            set.seed(10)
            gr_rank = rank(-width, ties.method = "random")
            out = .SD[order(gr_rank)][1:3]
            return(out)
          }
          byfun()
        }, keyby = grl.ix]
        grlfp_subset$strand = rep_len("*", NROW(grlfp_subset))
        grfp_subset = GenomicRanges::trim(dt2gr(grlfp_subset))
        out = split(grfp_subset, grlfp_subset$grl.ix)
        if (return_string) {
          loc_complex = gUtils::grl.string(out)
          return(loc_complex)
        }
        return(out)
      }
      
      loc_complex_1mb = get_arbitrary_loc(grlfp_1mb)
      loc_complex_5mb = get_arbitrary_loc(grlfp_5mb)
      loc_complex_10mb = get_arbitrary_loc(grlfp_10mb)

      enr_orig = S4Vectors::elementNROWS(grl_footprint)
      enr_1mb = S4Vectors::elementNROWS(grlfp_1mb)
      wid_1mb = sum(BiocGenerics::width(grlfp_1mb))
      enr_5mb = S4Vectors::elementNROWS(grlfp_5mb)
      wid_5mb = sum(BiocGenerics::width(grlfp_5mb))
      enr_10mb = S4Vectors::elementNROWS(grlfp_10mb)
      wid_10mb = sum(BiocGenerics::width(grlfp_10mb))
      use_1mb = (
        (enr_1mb == enr_5mb) & (enr_5mb == enr_10mb) 
      )
      use_5mb = (
        (enr_1mb > enr_5mb) & (enr_5mb == enr_10mb)
      )
      use_10mb = (
        (enr_5mb > enr_10mb)
      )
      loc_complex = data.table::fcase(
        use_1mb, loc_complex_1mb,
        use_5mb, loc_complex_5mb,
        use_10mb, loc_complex_10mb,
        default = NA_character_
      )
      if (anyNA(loc_complex)) {
        stop("Error determining complex event location")
      }
      # enrs = c(enr_1mb, enr_5mb, enr_10mb)
      # delta_numwindows = c(0, diff(enrs))
      # is_biggest_change = delta_numwindows == min(delta_numwindows, na.rm = TRUE)
      # choices = list(
      #   loc_complex_1mb,
      #   loc_complex_5mb,
      #   loc_complex_10mb
      # )
      
      # loc_complex = choices[[which(is_biggest_change & enrs > 1)[1]]]
      # pick_first_anyways = NROW(loc_complex) == 0
      # if (pick_first_anyways) {
      #   loc_complex = loc_complex_1mb
      # }
      

      res.complex[["Genome_Location"]] = loc_complex
      res.complex$Variant = res.complex$vartype
    }
    res.final <- rbind(res.mut, res.cn.dt, res.fus, res.complex, fill = TRUE)
    res.final[, sample := pair]
    if (identical(cohort_type, "heme")) {
      res.final <- select_heme_events(res.final)
    }
    res.final$type = tools::toTitleCase(res.final$type)
    ### FIXME: REMOVING Y CHROMOSOME UNTIL WE UPDATE DRYCLEAN
    res.final <- res.final[res.final$seqnames != "Y"]
    ### FIXME ^^^: REMOVING Y CHROMOSOME UNTIL WE UPDATE DRYCLEAN
    
    
    ## FIXME: Decide whether to either propagate return_table to lift_mvp in lift_heme somehow, or change this
    ## conditional logic to be based on cohort_type. Can also be left alone.
    ## Note that return_table for debugging purposes as well.

  }

  jsonlite::write_json(
    res.final, 
    out_file, 
    pretty = TRUE, 
    auto_unbox = TRUE
  )

  if (return_table) {
      return(res.final)
  }
}




#' @name lift_filtered_events
#' @title lift_filtered_events
#' @description
#' Create filtered events for all samples in a cohort
#'
#' @param cohort Cohort object containing sample information
#' @param output_data_dir Base directory for output files
#' @param cores Number of cores for parallel processing (default: 1)
#' @param fusion_coord_padding bp padding added to each side of each fusion partner range before reduction (default: 250; use 0 for exact coordinates)
#' @return None
#' @export
lift_filtered_events <- function(
  cohort, 
  output_data_dir, 
  cores = 1, 
  return_table = TRUE,
  additional_columns = Skilift:::default_echtvar_json_fields,
  show_all_tags = FALSE,
  show_all_small_muts_tags = FALSE,
  show_all_cna_tags = FALSE,
  show_all_svs_tags = FALSE,
  verbose = FALSE,
  fusion_coord_padding = 250
) {
  if (!inherits(cohort, "Cohort")) {
      stop("Input must be a Cohort object")
  }
  
  if (!dir.exists(output_data_dir)) {
      dir.create(output_data_dir, recursive = TRUE)
  }
  
  # Validate required columns exist
  # required_cols <- c("pair", "oncotable", "jabba_gg")
  jabba_column = Skilift::DEFAULT_JABBA(object = cohort)
  required_cols <- c("pair", "oncotable", jabba_column)
  missing_cols <- required_cols[!required_cols %in% names(cohort$inputs)]
  if (length(missing_cols) > 0) {
    print(
      paste(
        "Missing required columns in cohort:",
        paste(missing_cols, collapse = ", "),
        collapse = ""
      )
    )
  }
    
  cohort_type = cohort$type
  # Create a copy of the cohort to modify
  # Add oncotable column if it doesn't exist
  if (!"string_summary" %in% names(cohort$inputs)) {
    cohort$inputs[, string_summary := ""]
  }

  # Process each sample in parallel
  futile.logger::flog.threshold("ERROR")
  iterate_fun = function(i) {
      main = function() {
      row <- cohort$inputs[i,]
      pair_dir <- file.path(output_data_dir, row$pair)
      
      if (!dir.exists(pair_dir)) {
          dir.create(pair_dir, recursive = TRUE)
      }
      
      out_file <- file.path(pair_dir, "filtered.events.json")
      highlights_out_file <- file.path(pair_dir, "highlights.json")

      out = NULL
      string_summary = ""
      if (!all(file.exists(row[["oncotable"]]))) {
        return(
          list(
            pair = row$pair,
	    strin_summary = ""
	  )
        )
      }
      out <- create_filtered_events(
        pair = row$pair,
        oncotable = row$oncotable,
        jabba_gg = row[[jabba_column]],
        out_file = out_file,
        return_table = return_table,
        cohort_type = cohort_type,
        additional_columns = additional_columns,
        fusion_coord_padding = fusion_coord_padding
      )
      if (identical(cohort_type, "heme")) {
        create_heme_highlights(
          events_tbl = out,
          jabba_gg = row[[jabba_column]],
          out_file = highlights_out_file,
          tumor_type = row$tumor_type,
          cohorttuple = row
        )
      }
      string_summary = create_summary(
        events_tbl = out,
        cohort_type = cohort_type,
        cohorttuple = row,
        show_all = show_all_tags,
        show_all_small_muts_tags = show_all_small_muts_tags,
        show_all_cna_tags = show_all_cna_tags,
        show_all_svs_tags = show_all_svs_tags
      )
      return(
        list(
          pair = row$pair,
          string_summary = string_summary
        )
      )
    }
    tryCatchLog({
      if (verbose) {
        out = main()
      } else {
        Skilift::shutup(suppressMessages({out = main()}))
      }
      return(out)
    }, error = function(e) {
      print(sprintf("Error processing %s: %s", row$pair, e$message))
      NULL
    })
  }
  results = mclapply(seq_len(nrow(cohort$inputs)), iterate_fun, mc.cores = cores, mc.preschedule = TRUE)
  results = results[!vapply(results, is.null, FALSE)]
  if (NROW(results) > 0) {
    # Transpose the list
    results = do.call(Map, c(f = c, results))
    setkey(cohort, pair)
    cohort$inputs[results$pair, string_summary := results$string_summary][]
  }
  return(cohort)
}

#' Select Heme events from Addy's hemedb
#' 
#' Coarse selection of Heme events for first pass filtering
#'
#' @export
select_heme_events <- function(
  filtered_events, 
  hemedb_path = Skilift:::HEMEDB()
) {
  hemedb = readRDS(hemedb_path) 

  # wtf = merge(events_tbl, hemedb_genes, by.x = "gene", by.y = "GENE")[5]
  is_small_mutation_heme <- (
    filtered_events$vartype == "SNV" &
      (
        filtered_events$gene %in% hemedb$GENE |
          filtered_events$Tier %in% c(1, 2)
      )
  )
  
  is_other_event = filtered_events$vartype != "SNV"
  # if (any(filtered_events$gene %in% c("FLT3", "DUX4", "KMT2A"))) {
  #   .NotYetImplemented()
  # }
  return(
    filtered_events[is_small_mutation_heme | is_other_event]
  )
}


#' Merge oncokb and multiplicity
#'
#' Finds overlaps between oncokb maf coordinates and multiplicity
#' Oncokb is in MAF coordinates which is based on the altered bases,
#' while multiplicity encodes VCF coordinates based on reference bases.
#'
#' @export
merge_oncokb_multiplicity <- function(
  oncokb, 
  multiplicity, 
  overwrite = FALSE,
  cols.keep = c(
    "annotation", "ref", "alt", "ref_denoised", "alt_denoised", "normal.ref", "normal.alt",
    # "variant.c", "variant.p",
    "variant.g", "major.count", "minor.count", "major_snv_copies", "minor_snv_copies",
    "total_snv_copies", "total_copies", "VAF", "cn", "altered_copies"
  ),
  other.cols.keep = NULL
) {
  is_character_oncokb = is.character(oncokb)
  is_length_one = NROW(oncokb) == 1
  is_exists_oncokb = is_character_oncokb && is_length_one && file.exists(oncokb)
  is_oncokb_rds = is_exists_oncokb && grep("rds$", oncokb)
  is_oncokb_txt = is_exists_oncokb && grep("(c|t)sv$|maf$|txt$", oncokb)

  if (is_oncokb_txt) {
    oncokb <- data.table::fread(oncokb)
  } else if (is_oncokb_rds) {
    oncokb <- readRDS(oncokb)
  }
  is_gr_oncokb = inherits(oncokb, "GRanges")
  is_dt_oncokb = inherits(oncokb, "data.frame")
  is_chromosome_col_present = (
      is_gr_oncokb && all("Chromosome" %in% colnames(S4Vectors::mcols(oncokb)))
      ||
      is_dt_oncokb && all("Chromosome" %in% names(oncokb))
  )
  if (is_chromosome_col_present) {
      oncokb$Chromosome = ifelse(oncokb$Chromosome == "", "na", oncokb$Chromosome)
  } else if (is_gr_oncokb) {
      sl = GenomeInfoDb::seqlevels(oncokb)
      GenomeInfoDb::seqlevelsStyle(sl) = "NCBI"
      GenomeInfoDb::seqlevels(oncokb) = sl
  }

  is_character_mult = is.character(multiplicity)
  is_length_one = NROW(multiplicity) == 1
  is_exists_mult = is_character_mult && is_length_one && file.exists(multiplicity)
  is_mult_rds = is_exists_mult && grep("rds$", multiplicity)
  is_mult_txt = is_exists_mult && grep("(c|t)sv$|maf$|txt$", multiplicity)

  if (is_mult_rds) {
    multiplicity <- readRDS(multiplicity)
  } else if (is_mult_txt) {
    multiplicity = fread(multiplicity)
  }
  if (inherits(multiplicity, "GRanges")) {
    gr_multiplicity <- multiplicity
  } else {
    multiplicity_tmp = tryCatch(
      {
        dt2gr(multiplicity)
      }, error = function(e) tryCatch(
      {
        as(multiplicity, "GRanges")
      }, error = function(e) NULL)
    )
    if (is.null(multiplicity_tmp)) {
      stop("multiplicity must be coercible to GRanges")
    }
    gr_multiplicity = multiplicity_tmp
  }

  if (inherits(oncokb, "GRanges")) {
    gr_oncokb <- oncokb
    oncokb = gr2dt(oncokb)
  } else {
    oncokb_tmp = tryCatch(
      {
        dt2gr(oncokb)
      }, error = function(e) tryCatch(
      {
        as(oncokb, "GRanges")
      }, error = function(e) NULL)
    )
    if (is.null(oncokb_tmp)) {
      stop("oncokb must be coercible to GRanges")
    }
    gr_oncokb = oncokb_tmp
  }

  gr_oncokb$ALT <- gr_oncokb$Allele
  gr_oncokb$gene <- gr_oncokb$Hugo_Symbol

  mc <- S4Vectors::mcols(gr_multiplicity)
  checknormalcols <- c("normal.ref", "normal.alt")
  for (col in checknormalcols) {
    if (!col %in% names(mc)) {
      mc[[col]] <- NA_integer_
    }
  }
  S4Vectors::mcols(gr_multiplicity) <- mc
  is_oncokb_empty = NROW(gr_oncokb) == 0
  is_multiplicity_empty = NROW(gr_multiplicity) == 0

  # oncokb should always be a data.table at this point, regardless whether empty or not 
  # (columns are always there)
  columns_to_assign_na_in_oncokb = cols.keep[!cols.keep %in% names(oncokb)] 
  if (is_oncokb_empty || is_multiplicity_empty)  {
    for (col in columns_to_assign_na_in_oncokb) {
      oncokb[[col]] = rep_len(NA, NROW(oncokb))
    }
    return(oncokb) ## Should be returned as original empty data.table + multiplicity columns (na'd for downstream robustness)
  }
  
  gr_multiplicity$vkey = with(as.data.frame(gr_multiplicity), paste(seqnames, start, REF, ALT))
  if (anyDuplicated(gr_multiplicity$vkey)) {
    gr_multiplicity = gr_multiplicity[!duplicated(gr_multiplicity$vkey)]
  }
  mc_oncokb = S4Vectors::mcols(gr_oncokb)
  if (is.null(mc_oncokb$vcf_ref) || is.null(mc_oncokb$vcf_alt)) {
    lst = Skilift:::maf_reconstruct_refalt(gr_oncokb)
    vcf_ref = lst$vcf_ref_reconstructed
    vcf_alt = lst$vcf_alt_reconstructed
    gr_oncokb$vcf_ref = vcf_ref
    gr_oncokb$vcf_alt = vcf_alt
  }

  gr_oncokb$vkey = with(as.data.frame(gr_oncokb), paste(seqnames, vcf_pos, vcf_ref, vcf_alt))

  uvkey_oncokb = split(seq_len(NROW(gr_oncokb)), gr_oncokb$vkey)
  uvkey_mult = split(seq_len(NROW(gr_multiplicity)), gr_multiplicity$vkey)
  uvkey_mult = data.table(
      vkey = names(uvkey_mult),
      uvkey_mult
  )
  uvkey_oncokb = data.table(
      vkey = names(uvkey_oncokb),
      uvkey_oncokb
  )
  all_mg = merge(uvkey_oncokb, uvkey_mult, by = "vkey", all = TRUE)
  all_mg$count_x = S4Vectors::elementNROWS(all_mg$uvkey_oncokb)
  all_mg$count_y = S4Vectors::elementNROWS(all_mg$uvkey_mult)
  all_mg = all_mg[count_x > 0 & count_y > 0]
  all_mg_matched = all_mg[ ! (count_x != 1 | count_y != 1) ]
  all_mg_overmatched = all_mg[  (count_x > 1 | count_y > 1) ]
  all_mg_overmatched = all_mg_overmatched[, {
    main = function() {
      nr = NROW(.SD)
      if (nr == 0) return(NULL)
      nr_oncokb = NROW(uvkey_oncokb)
      uvkey_oncokb = list(uvkey_oncokb[[1]][1])
      uvkey_mult = list(uvkey_mult[[1]][1])
      return(
        tibble::lst(
          uvkey_oncokb,
          uvkey_mult,
          count_x,
          count_y
        )
      )
    }
    main()
  }, by = vkey]
  all_mg_matched = rbind(all_mg_overmatched, all_mg_matched, fill = TRUE)

  all_mg_matched$uvkey_oncokb = unlist(all_mg_matched$uvkey_oncokb)
  all_mg_matched$uvkey_mult = unlist(all_mg_matched$uvkey_mult)
  
  ovQuery = data.table(query.id = integer(0), subject.id = integer(0))
  if (NROW(all_mg_matched) > 0) {
      ovQuery = data.table(
          query.id = all_mg_matched$uvkey_oncokb,
          subject.id = all_mg_matched$uvkey_mult
      )
  }
  missing_mg = all_mg[ (count_x == 0 & count_y == 0) ]
  missingIds = setdiff(seq_len(NROW(gr_oncokb)), ovQuery$query.id)

  missingOvQuery = data.table(query.id = integer(0), subject.id = integer(0))
  if (length(missingIds) > 0) {
      gr_oncokb$oid_ = seq_len(NROW(gr_oncokb))
      ovMissing <- gUtils::gr.findoverlaps(gr_oncokb[missingIds], gr_multiplicity, by = c("gene", "ALT"), type = "equal", qcol = "oid_")
      ## ovQuery <- data.table(query.id = integer(0), subject.id = integer(0))
      missingOvQuery <- data.table(query.id = integer(0), subject.id = integer(0))
      if (NROW(ovMissing) > 0) {
          missingOvQuery <- gUtils::gr2dt(ovMissing)[, .(query.id = oid_, subject.id)]
      }
  }
  ovQuery = rbind(ovQuery, missingOvQuery)

  ## ov <- gUtils::gr.findoverlaps(gr_oncokb, gr_multiplicity, by = c("gene", "ALT"), type = "equal")
  ## ovQuery <- data.table(query.id = integer(0), subject.id = integer(0))
  ## if (NROW(ov) > 0) {
  ##   ovQuery <- gUtils::gr2dt(ov)[, .(query.id, subject.id)]
  ## }
  ## missingIds <- setdiff(1:NROW(gr_oncokb), ov$query.id)

  missingIds = setdiff(seq_len(NROW(gr_oncokb)), ovQuery$query.id)
  missingOvQuery <- data.table(query.id = integer(0), subject.id = integer(0))

  if (length(missingIds) > 0) {
    dt_oncokb <- gUtils::gr2dt(gr_oncokb[missingIds])
    invisible(dt_oncokb[, Reference_Allele_Fixed := ifelse(Reference_Allele == "-", "", Reference_Allele)])
    invisible({
      dt_oncokb[Variant_Type == "INS", end := start + nchar(Reference_Allele_Fixed)]
      dt_oncokb[Variant_Type == "DEL", start := end - nchar(Reference_Allele_Fixed)]
    })
    dt_oncokb$oid <- missingIds
    ovMissing <- gUtils::gr.findoverlaps(
      gUtils::dt2gr(dt_oncokb), gr_multiplicity,
      by = c("gene", "ALT"), type = "equal", qcol = c("oid")
    )
    if (NROW(ovMissing) > 0) {
      missingOvQuery <- gr2dt(ovMissing)[, .(query.id = oid, subject.id)]
    }
  }
  ovQuery <- rbind(ovQuery, missingOvQuery)

  # Logic for when there's exact match in coordinates but REF/ALT slight mismatch due to VCF -> maf parsing.
  missingIds = setdiff(1:NROW(gr_oncokb), ovQuery$query.id)
  missingOvQuery = data.table(query.id = integer(0), subject.id = integer(0))
  
  if (length(missingIds) > 0) {
    gr_oncokb_missing = gr_oncokb[missingIds]
    gr_oncokb_missing$oid = missingIds
    ovMissing = gUtils::gr.findoverlaps(
      gr_oncokb_missing, gr_multiplicity
     ,
     by = "gene",
     type = "equal",
      qcol = c("oid"),
     )
    if (NROW(ovMissing) > 0) {
      missingOvQuery = (
        gr2dt(ovMissing)
        [, .(query.id = oid, subject.id)]
        [!duplicated(query.id)]
      )
    }
  }
  ovQuery = rbind(ovQuery, missingOvQuery)

  # Logic for when there's inexact coordinate match due to VCF -> maf parsing.
  missingIds = setdiff(1:NROW(gr_oncokb), ovQuery$query.id)
  missingOvQuery = data.table(query.id = integer(0), subject.id = integer(0))

  if (length(missingIds) > 0) {
    gr_oncokb_missing = gr_oncokb[missingIds]
    gr_oncokb_missing$oid = missingIds
    ovMissing = gUtils::gr.findoverlaps(
      gr_oncokb_missing, gr_multiplicity
     ,
      by = "gene",
      qcol = c("oid")
    )
    if (NROW(ovMissing) > 0) {
      missingOvQuery = (
        gr2dt(ovMissing)
        [, .(query.id = oid, subject.id)]
        [!duplicated(query.id)]
      )
    }
  }
  ovQuery = rbind(ovQuery, missingOvQuery)

  # Logic for when there's inexact coordinate match due to VCF -> maf parsing.
  missingIds = setdiff(1:NROW(gr_oncokb), ovQuery$query.id)
  missingOvQuery = data.table(query.id = integer(0), subject.id = integer(0))

  if (length(missingIds) > 0) {
    gr_oncokb_missing = gr_oncokb[missingIds]
    gr_oncokb_missing$oid = missingIds
    ovMissing = gUtils::gr.findoverlaps(
      gr_oncokb_missing, gr_multiplicity
     ,
      ## by = "gene",
      qcol = c("oid")
    )
    if (NROW(ovMissing) > 0) {
      missingOvQuery = (
        gr2dt(ovMissing)
        [, .(query.id = oid, subject.id)]
        [!duplicated(query.id)]
      )
    }
  }
  ovQuery = rbind(ovQuery, missingOvQuery)

  # cols.keep <- c(
  #   "ref", "alt", "ref_denoised", "alt_denoised", "normal.ref", "normal.alt",
  #   "variant.g", "major.count", "minor.count", "major_snv_copies", "minor_snv_copies",
  #   "total_snv_copies", "total_copies", "VAF", "cn", "altered_copies"
  # )

  is_othercols_null = is.null(other.cols.keep)
  is_othercols_character = (
    is.character(other.cols.keep) 
    && NROW(other.cols.keep) > 0
  )
  is_othercols_valid = (
    is_othercols_character
    && all(nzchar(other.cols.keep))
    && !all(other.cols.keep %in% cols.keep)
  )
  if (!is_othercols_null && is_othercols_character && is_othercols_valid) {
    cols.keep = c(cols.keep, other.cols.keep[!other.cols.keep %in% cols.keep])
  }
  cols.keep <- cols.keep[cols.keep %in% names(mcols(gr_multiplicity))]
  subject <- base::subset(gUtils::gr2dt(gr_multiplicity), select = cols.keep)
  skey <- data.table::setkey(ovQuery, query.id)
  skey <- skey[list(1:NROW(oncokb))]

  if (!identical(overwrite, TRUE)) {
    oncokb_multiplicity <- cbind(oncokb, subject[skey$subject.id])
  } else {
    oncokb_multiplicity <- oncokb
    # mc_oncokb_multiplicity = S4Vectors::mcols(oncokb_multiplicity)
    subject_ord <- subject[skey$subject.id]
    for (multiplicity_col in cols.keep) {
      oncokb_multiplicity[[multiplicity_col]] <- NULL
      oncokb_multiplicity[[multiplicity_col]] <- subject_ord[[multiplicity_col]]
    }
    # S4Vectors::mcols(oncokb_multiplicity) = mc_oncokb_multiplicity
  }

  oncokb_multiplicity$multiplicity_id_match <- skey$subject.id
  return(oncokb_multiplicity)
}


#' Left join variant annotations by genomic keys
#'
#' Join MAF, TSV, VCF, data.frame, data.table or GRanges inputs without
#' modifying input tables. Exact joins use data.table; interval joins use
#' gUtils::gr_construct_by() and gUtils::gr.findoverlaps().
#'
#' @param left,right Variant inputs accepted by read_any_variants(). Unlike
#'   that reader, table column names are preserved. Alternatively, right may
#'   be a named list of source descriptors, each containing input and optional
#'   schema, left_schema, columns, by_alt, by_transcript, type, common_columns and
#'   common_columns_schema overrides. Sources join sequentially in list order;
#'   names do not automatically prefix columns.
#' @param left_schema,right_schema Named character vectors or lists mapping
#'   input columns to roles: seqnames, start, end, REF, ALT, transcript or locus.
#'   For example c(chr = "seqnames", pos = "start", tx = "transcript").
#'   Unspecified roles are guessed from common column names, case-insensitively.
#'   Without coordinate columns, a unique chromosome:position or
#'   chromosome:start-end column is detected using only the first three rows.
#'   An explicit locus mapping bypasses this probe.
#' @param by_alt,by_transcript Also match ALT and transcript (both TRUE by
#'   default). Enabled keys must have a column on both sides; disable explicitly
#'   for inputs without these fields. Transcript versions are matched literally.
#' @param type equal (default) requires identical chromosome, start and end.
#'   any matches intersecting ranges; within requires the left range to be
#'   contained in the right; start or end require the corresponding boundary
#'   to match. Strand is ignored. ALT/transcript constraints apply to every type.
#' @param columns Right columns to append. NULL selects all except recognized
#'   coordinate, allele and transcript columns. A character vector selects columns; a named vector or list maps
#'   input column names to output names, e.g. c(score = "annotation_score").
#'   Object-valued entries are keyed by output field: list(AlphaMissense =
#'   list(viewType = "class-icon")). The output key selects a record in
#'   extdata/class-icon-rules.json. Optional mapping selects a different packaged
#'   key, a JSON file or an inline rule object; inputs overrides column names.
#'   Aggregate JSON files are indexed by the output key.
#'   Ordinary descriptors use column, optional viewType = "formatted-number",
#'   and missing tokens (converted to NA). No transformations run unless requested.
#' @param suffix Two suffixes for colliding left/right output names when their
#'   common_columns policy is suffix; defaults to c("___x", "___y") so the
#'   columns stay flat rather than being interpreted as nested JSON paths.
#' @param common_columns Policy for common output columns: suffix (default)
#'   retains both columns; left or right retains that side as is; left_fill or
#'   right_fill retains that side and fills NA values (including NaN) from the
#'   other. Collapsed columns keep their unsuffixed output name. Fill modes use
#'   dplyr::coalesce() to reconcile types when filling; incompatible types error.
#'   Empty strings, whitespace, dot and literal NA strings are not missing.
#'   For backward compatibility, effect_description with the suffix policy
#'   remains unsuffixed: non-empty right text replaces left text, while NA,
#'   blank, whitespace-only, dot and literal NA values preserve it. Other
#'   policies treat effect_description like any other common column.
#' @param common_columns_schema Named character vector or list mapping output
#'   column names to the same policies, overriding common_columns per column.
#'   Names refer to outputs after columns renaming, before suffixes. Entries for
#'   columns that do not collide are ignored. Each source descriptor may override
#'   either option; its common_columns_schema replaces the inherited mapping.
#' @return A data.table in left-row order, with multiple matches expanded in
#'   right-row order and missing annotations for unmatched rows. Missing, empty
#'   or dot keys never match, including other missing keys.
#' @details Coordinates are 1-based, inclusive and normalized to NCBI chromosome
#'   names for matching only. Without end, REF length determines the interval
#'   (or a single position without REF). Alleles, including comma-separated
#'   multiallelic ALT values, are literal: this is not MAF/VCF indel normalization
#'   or reference-aware variant equivalence. All matches are retained, including
#'   many-to-many matches; large duplicate groups can produce large outputs.
#'   Fusion matches additionally require identical ordered breakpoint intervals,
#'   including for overlap modes; a fusion cannot match a single-site variant.
#' @export
left_join_events <- function(
    left,
    right,
    left_schema = NULL,
    right_schema = NULL,
    by_alt = TRUE,
    by_transcript = TRUE,
    type = c("equal", "any", "within", "start", "end"),
    columns = NULL,
    suffix = c("___x", "___y"),
    common_columns = c("suffix", "left", "right", "left_fill", "right_fill"),
    common_columns_schema = NULL
) {
  type <- match.arg(type)
  common_options <- .event_common_columns(common_columns, common_columns_schema)
  common_columns <- common_options$policy
  common_columns_schema <- common_options$schema
  for (flag in c("by_alt", "by_transcript")) {
    value <- get(flag)
    if (!is.logical(value) || length(value) != 1L || is.na(value)) {
      stop(flag, " must be TRUE or FALSE")
    }
  }
  if (!is.character(suffix) || length(suffix) != 2L || anyNA(suffix)) {
    stop("suffix must contain two non-missing strings")
  }
  if (is.list(right) && !is.data.frame(right)) {
    if (is.null(names(right)) || anyNA(names(right)) || any(!nzchar(names(right))) ||
        anyDuplicated(names(right))) stop("Annotation sources must be a named list")
    result <- left
    allowed <- c("input", "schema", "left_schema", "columns", "by_alt", "by_transcript", "type",
      "common_columns", "common_columns_schema")
    for (source in names(right)) {
      descriptor <- right[[source]]
      if (!is.list(descriptor) || is.null(names(descriptor)) ||
          anyDuplicated(names(descriptor)) || !"input" %in% names(descriptor) ||
          any(!names(descriptor) %in% allowed)) {
        stop("Invalid annotation source descriptor: ", source)
      }
      option <- function(name, default) {
        if (name %in% names(descriptor)) descriptor[[name]] else default
      }
      result <- left_join_events(result, descriptor$input,
        left_schema = option("left_schema", left_schema), right_schema = option("schema", right_schema),
        by_alt = option("by_alt", by_alt), by_transcript = option("by_transcript", by_transcript),
        type = option("type", type), columns = option("columns", columns), suffix = suffix,
        common_columns = option("common_columns", common_columns),
        common_columns_schema = option("common_columns_schema", common_columns_schema))
    }
    return(if (length(right)) result else data.table::copy(.read_variant_input(left)))
  }

  left <- .read_variant_input(left)
  right <- .read_variant_input(right)
  lkey <- .event_join_keys(left, left_schema, by_alt, by_transcript, "left")
  rkey <- .event_join_keys(right, right_schema, by_alt, by_transcript, "right")
  if (!is.null(lkey$fusion) || !is.null(rkey$fusion)) {
    for (key in list(lkey, rkey)) {
      fusion <- key$fusion
      if (is.null(fusion)) fusion <- rep("", nrow(key$table)) else fusion[is.na(fusion)] <- ""
      data.table::set(key$table, j = "fusion_gene_coords", value = fusion)
    }
  }
  column_specs <- .event_columns(columns, names(right), rkey$columns)
  output_names <- vapply(column_specs, `[[`, character(1), "output")
  left_names <- names(left)
  common <- intersect(left_names, output_names)
  policies <- stats::setNames(rep(common_columns, length(common)), common)
  overrides <- intersect(common, names(common_columns_schema))
  policies[overrides] <- common_columns_schema[overrides]
  preserve_effect <- "effect_description" %in% common && policies[["effect_description"]] == "suffix"
  suffixed <- names(policies)[policies == "suffix"]
  if (preserve_effect) suffixed <- setdiff(suffixed, "effect_description")
  append <- !output_names %in% common | output_names %in% suffixed
  left_names[left_names %in% suffixed] <- paste0(left_names[left_names %in% suffixed], suffix[1L])
  output_names[output_names %in% suffixed] <- paste0(output_names[output_names %in% suffixed], suffix[2L])
  appended_names <- output_names[append]
  if (anyDuplicated(c(left_names, appended_names))) stop("Output column names collide; choose columns or suffix")

  join_columns <- data.table::copy(names(lkey$table))
  li <- which(stats::complete.cases(lkey$table))
  ri <- which(stats::complete.cases(rkey$table))
  matches <- data.table::data.table(left_id = integer(), right_id = integer())
  if (length(li) && length(ri)) {
    lk <- if (length(li) == nrow(lkey$table)) lkey$table else lkey$table[li]
    rk <- if (length(ri) == nrow(rkey$table)) rkey$table else rkey$table[ri]
    if (type == "equal") {
      data.table::set(lk, j = "left_id", value = li)
      data.table::set(rk, j = "right_id", value = ri)
      matches <- rk[lk, on = join_columns, nomatch = 0L, allow.cartesian = TRUE,
        .(left_id = i.left_id, right_id)]
    } else {
      by <- setdiff(join_columns, c("seqnames", "start", "end"))
      # Integer group IDs avoid delimiter collisions in gr_construct_by().
      if (length(by)) {
        groups <- unique(rk[, by, with = FALSE])
        data.table::set(groups, j = "event_group", value = seq_len(nrow(groups)))
        lgroup <- groups[lk, on = by, event_group]
        rgroup <- groups[rk, on = by, event_group]
        keep <- which(!is.na(lgroup))
        li <- li[keep]
        lk <- lk[keep]
        lk <- lk[, c("seqnames", "start", "end"), with = FALSE]
        rk <- rk[, c("seqnames", "start", "end"), with = FALSE]
        data.table::set(lk, j = "event_group", value = lgroup[keep])
        data.table::set(rk, j = "event_group", value = rgroup)
        by <- "event_group"
      }
      if (!length(by)) by <- NULL
      if (length(li)) {
        make_ranges <- function(keys) {
          ranges <- GenomicRanges::GRanges(seqnames = keys$seqnames,
            ranges = IRanges::IRanges(keys$start, keys$end))
          if (length(by)) ranges$event_group <- keys$event_group
          gUtils::gr_construct_by(ranges, by = by)
        }
        query <- make_ranges(lk)
        subject <- make_ranges(rk)
        hits <- gUtils::gr.findoverlaps(query, subject, type = type, return.type = "data.table")
        if (nrow(hits)) matches <- data.table::data.table(
          left_id = li[hits$query.id], right_id = ri[hits$subject.id])
      }
    }
  }
  data.table::setorderv(matches, c("left_id", "right_id"))
  rows <- matches[data.table::data.table(left_id = seq_len(nrow(left))), on = "left_id",
    allow.cartesian = TRUE]
  result <- left[rows$left_id]
  data.table::setnames(result, left_names)
  for (j in seq_along(column_specs)) {
    name <- column_specs[[j]]$output
    policy <- if (name %in% common) policies[[name]] else "suffix"
    if (policy == "left" || (policy == "left_fill" && !anyNA(result[[name]]))) next
    value <- .event_column_values(right, rows$right_id, column_specs[[j]])
    if (preserve_effect && output_names[j] == "effect_description") {
      incoming <- as.character(value)
      present <- !is.na(incoming) & !trimws(incoming) %in% c("", ".", "NA")
      value <- as.character(result$effect_description)
      value[present] <- incoming[present]
    }
    if (policy == "left_fill") {
      incoming <- value
      value <- result[[name]]
      value <- dplyr::coalesce(value, incoming)
    } else if (policy == "right_fill" && anyNA(value)) {
      value <- dplyr::coalesce(value, result[[name]])
    }
    data.table::set(result, j = output_names[j], value = value)
  }
  result
}

.event_join_keys <- function(input, schema, by_alt, by_transcript, side) {
  if (anyDuplicated(names(input))) stop(side, " column names must be unique")
  aliases <- .variant_column_aliases
  aliases$ALT <- c(aliases$ALT, "allele")
  aliases$transcript <- c("transcript", "transcript_id", "transcriptid", "feature",
    "annotation_transcript", "enst", "refseq", "transcript_name")
  roles <- c("seqnames", "start", "end", "REF", "ALT", "transcript", "locus")
  mapping <- stats::setNames(rep(NA_character_, length(roles)), roles)
  if (!is.null(schema)) {
    if (!(is.character(schema) || is.list(schema)) || is.null(names(schema)) ||
        anyNA(names(schema)) || any(!nzchar(names(schema))) || anyDuplicated(names(schema)) ||
        !all(vapply(as.list(schema), function(x) is.character(x) && length(x) == 1L &&
          !is.na(x) && x %in% roles, logical(1)))) {
      stop(side, " schema must map input column names to join roles")
    }
    targets <- unname(unlist(schema, use.names = FALSE))
    if (anyDuplicated(targets)) stop(side, " schema roles must be unique")
    if (any(!names(schema) %in% names(input))) stop(side, " schema columns not found: ",
      paste(setdiff(names(schema), names(input)), collapse = ", "))
    mapping[targets] <- names(schema)
  }
  column_names <- sub("^#", "", tolower(names(input)))
  for (role in intersect(names(aliases), names(mapping)[is.na(mapping)])) {
    index <- match(aliases[[role]], column_names)
    index <- index[!is.na(index)]
    if (length(index)) mapping[role] <- names(input)[index[1L]]
  }
  locus <- NULL
  if (!is.na(mapping["locus"]) || anyNA(mapping[c("seqnames", "start")])) {
    locus <- .variant_locus_coordinates(input,
      column = if (is.na(mapping["locus"])) NULL else mapping[["locus"]])
  }
  required <- c("seqnames", "start", if (by_alt) "ALT", if (by_transcript) "transcript")
  missing <- required[is.na(mapping[required]) & !required %in% names(locus)]
  if (length(missing)) stop(side, " missing required join columns: ", paste(missing, collapse = ", "))
  field <- function(role) {
    if (!is.na(mapping[role])) input[[mapping[[role]]]] else locus[[role]]
  }
  text <- function(x) {
    if (is.list(x) || inherits(x, "List")) stop(side, " join keys must be scalar columns")
    x <- as.character(x)
    absent <- which(!is.na(x) & x %in% c("", "."))
    if (length(absent)) x[absent] <- NA_character_
    x
  }
  coordinate <- function(x, role) {
    values <- if (is.numeric(x)) x else suppressWarnings(as.numeric(as.character(x)))
    invalid <- (!is.na(x) & is.na(values)) | (!is.na(values) &
      (!is.finite(values) | values < 1 | values > .Machine$integer.max | values != trunc(values)))
    if (any(invalid)) stop(side, " ", role, " must contain positive integer coordinates or NA")
    as.integer(values)
  }
  chromosome <- text(field("seqnames"))
  unique_chr <- unique(chromosome)
  chromosome <- gUtils::remap_seqlevels(unique_chr, style = "NCBI")[match(chromosome, unique_chr)]
  start <- coordinate(field("start"), "start")
  end <- field("end")
  if (is.null(end)) {
    ref <- field("REF")
    end <- if (is.null(ref)) start else as.numeric(start) + pmax(1L, nchar(as.character(ref)), na.rm = TRUE) - 1L
  }
  end <- coordinate(end, "end")
  if (any(end < start, na.rm = TRUE)) stop(side, " end must be at least start")
  keys <- data.table::data.table(seqnames = chromosome, start = start, end = end)
  if (by_alt) {
    alt <- text(field("ALT"))
    if ((is.null(schema) || !"ALT" %in% unlist(schema, use.names = FALSE)) &&
        tolower(mapping[["ALT"]]) %in% c("tumor_seq_allele2", "tum_allele2", "tumor_allele2")) {
      allele1 <- match(c("tumor_seq_allele1", "tum_allele1", "tumor_allele1"), column_names)
      allele1 <- allele1[!is.na(allele1)]
      ref <- field("REF")
      if (length(allele1) && !is.null(ref)) {
        alternative <- text(input[[allele1[1L]]])
        use <- which(alt == ref & alternative != ref)
        if (length(use)) alt[use] <- alternative[use]
      }
    }
    data.table::set(keys, j = "ALT", value = alt)
  }
  if (by_transcript) data.table::set(keys, j = "transcript", value = text(field("transcript")))
  fusion <- if (!is.null(locus$fusion_gene_coords)) locus$fusion_gene_coords else input$fusion_gene_coords
  if (!is.null(fusion)) {
    fusion_rows <- which(!is.na(fusion) & nzchar(as.character(fusion)))
    # Full ordered breakpoints identify fusions; ALT/transcript are inapplicable.
    if (by_alt) data.table::set(keys, i = fusion_rows, j = "ALT", value = "__fusion__")
    if (by_transcript) data.table::set(keys, i = fusion_rows, j = "transcript", value = "__fusion__")
  }
  list(table = keys, columns = c(unname(mapping[!is.na(mapping)]),
    if (!is.null(fusion)) "fusion_gene_coords"), fusion = fusion)
}
