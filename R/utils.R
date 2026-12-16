#' Elvis operator
#' 
#' Elvis operator for default values.
#' 
#' @author Kevin Hadi
#' @export
`%|||%` = function(x, y) {
  if (NROW(x) == 0 || all(is.na(x))) y else x
}

timestamp = function() {
    return(gsub("[\\:\\-]", "", gsub("\\s", "_", Sys.time())))
}

staveRDS = function (object, file, note = NULL, ..., verbose = FALSE) {
    stamped.file = gsub(".rds$", paste(".", timestamp(), ".rds", 
        sep = ""), file, ignore.case = TRUE)
    saveRDS(object, stamped.file, ...)
    if (file.exists(file)) {
        if (verbose) 
            message("Removing existing ", file)
        system(paste("rm", file))
    }
    if (verbose) 
        message("Symlinking ", file, " to ", stamped.file)
    system(paste("ln -sfnr", normalizePath(stamped.file), file))
    if (!is.null(note)) {
        writeLines(note, paste0(stamped.file, ".readme"))
    }
    return(
      base::dput(
        list(
          stamped_file = normalizePath(stamped.file),
          symlink_file = file
        )
      )
    )
}


#' Print useful messages to console
#' 
#' For skilift lift-wrappers.R.
#' 
#' @export
skimessage = function(..., pre = 'Skilift'){
    message(pre, ' ', paste0(as.character(Sys.time()), ': '), ...)
}

#' Silence outputs.
#' 
#' Capture error messages
#' but silence superfluous intermediate messages
#' printed from lift_all().
#' 
#' @export
shutup = function(top_level_expr, capture_output_type = "message") {
  nr = NROW(capture_output_type)
  do_capture_output = identical("output", capture_output_type)
  do_capture_message =identical("message", capture_output_type)
  do_capture_both = all(c("message", "output") %in% capture_output_type)
  tryCatch(
    expr = {
      if (do_capture_output)
        capture.output(... = top_level_expr, type = "output")
      
      if (do_capture_message)
        capture.output(... = top_level_expr, type = "message")
      
      if (do_capture_both) {
        capture.output(
          ... = capture.output(... = top_level_expr, type = "message"),
          type = "output"
        )
      }
    },
    error = function(e) {
      stop(e)
    }
  )
}


#' Cast table
#' 
#' Cast using base R.
#' 
#' Using base R for robustness and flexibility.
#' 
#' @export
dcastski = function(
	tbl, 
	id_columns, 
	type_columns, 
	cast_columns, 
	keep_remaining = FALSE, 
	sep_cast = "___", 
	prefix_type = TRUE,
	drop = FALSE,
	use_regex = FALSE
) {
  if (identical(use_regex, TRUE)) {
	.NotYetImplemented()
  }
  if (base::anyDuplicated(names(tbl)) > 0) {
    stop("Duplicated names present in table! Dedup first: names(tbl) = base::make.unique(names(tbl))")
  }
  remaining_cols = character(0)
  columns_to_process = unique(c(id_columns, type_columns))
  if (identical(keep_remaining, TRUE)) {
    remaining_cols = names(tbl)[!names(tbl) %in% c(columns_to_process, cast_columns)]
    columns_to_process = c(columns_to_process, remaining_cols)
  }
  columns_to_process = c(columns_to_process, cast_columns)
  ## A very unfortunate circumstance.
  ## Have to use unique.data.frame due to lists present in cohort inputs
  ## The data.frame base R method is slow, but works on list elements in columns.
  ## If tbl is a data.table, skeleton will remain a data.table
  skeleton = unique.data.frame(
    base::subset(tbl, select = names(tbl) %in% c(id_columns, remaining_cols))
  )
  reduced_tbl = base::subset(tbl, select = names(tbl) %in% columns_to_process)
  reduced_tbl$types___reduced___l9vuK2F6lw = reduced_tbl[[type_columns[1]]]
  types = unique(reduced_tbl$types___reduced___l9vuK2F6lw)
  if (is.factor(reduced_tbl$types___reduced___l9vuK2F6lw) && !identical(drop, TRUE)) {
    types = base::levels(reduced_tbl$types___reduced___l9vuK2F6lw)
  }
  if (length(type_columns) > 1) {
    .NotYetImplemented()
    lst = as.list(base::subset(reduced_tbl, select = names(reduced_tbl) %in% type_columns))
    types = do.call(interaction, lst)
    skeleton$types___reduced___l9vuK2F6lw = types
  }
  for (type in types) {
    type___l9vuK2F6lw = type
    merge_type = reduced_tbl[reduced_tbl$types___reduced___l9vuK2F6lw == type___l9vuK2F6lw,]
    merge_type = base::subset(merge_type, select = names(merge_type) %in% c(id_columns, cast_columns))
    colnms = names(merge_type)
    names_to_change = colnms[colnms %in% cast_columns]
	if (prefix_type) {
		names_to_change = paste(type, names_to_change, sep = sep_cast)
	} else {
		names_to_change = paste(names_to_change, type, sep = sep_cast)
	}
    
    colnms[colnms %in% cast_columns] = names_to_change
    names(merge_type) = colnms
    skeleton = merge(skeleton, merge_type, by = id_columns, all.x = TRUE)
  }
  return(skeleton)
}


#' Melt table
#' 
#' Melt using base R.
#' 
#' Using base R for robustness and flexibility, not speed necessarily.
#' Since this will be used primarily for sample/pairs table manipulation.
#' 
#' @export
meltski = function(
    tbl,
    id.vars,
    measure.vars,
    is_measure_regex = FALSE,
    variable.name = "variable",
    value.name = "value",
    group_regex = "",
    group_select = "\\1",
    replacement_regex = "",
    replacement = "",
    drop = FALSE,
    keep_first_variable_col = FALSE,
    keep_remaining_cols = FALSE,
    keep_original_cols = FALSE,
    return_as_data_table = FALSE
    ) {
  is_drop_na_specified = ( is.character(drop) && any(drop %in% c("na.omit.all", "na.omit.some")) )
  do_drop = (
    ( is.logical(drop) && identical(drop, TRUE) )
    || ( is.character(drop) && identical(tolower(drop), "true") )
    || ( is.character(drop) && drop %in% c("na.omit.all", "na.omit.some") )
  )
  drop_type = "na.omit.all"
  if (is_drop_na_specified && identical(drop, "na.omit.all")) {
    drop_type = "na.omit.all"
  } else if (is_drop_na_specified && identical(drop, "na.omit.some")) {
    drop_type = "na.omit.some"
  } else if (do_drop && !is_drop_na_specified) {
    message("No drop type specified, setting drop to 'na.omit.all', removing all rows where id.var fields have any NA.")
    message("To keep rows with at least one none NA entry, use 'na.omit.some'")
    drop_type = "na.omit.all"
  }
  keep_first_variable_col = identical(keep_first_variable_col, TRUE)
  keep_remaining_cols = identical(keep_remaining_cols, TRUE)
  keep_original_cols = identical(keep_original_cols, TRUE)

  is_measure_vars_missing = missing(measure.vars)
  is_id_vars_missing = missing(id.vars)
  
  
  is_table = is.table(tbl)
  
  dimensions = dim(tbl)
  is_dim_null = is.null(dimensions)
  dim_NR = NROW(dimensions)
  is_table_matrix_like = is_table && !is_dim_null && dim_NR == 2
  is_table_1d = is_table && !is_dim_null && dim_NR == 1
  is_table_array = is_table && !is_dim_null && dim_NR > 2
  if (is_table_array) stop("melting more than 2d not supported")
  if (is_table_1d) {
    tbl = as.data.frame.matrix(t(as.matrix(tbl)))
  }
  if (is_table_matrix_like) {
    tbl = as.data.frame.matrix(tbl)
  }

  if (is_table) measure.vars = colnames(tbl)

  is_data_frame = inherits(tbl, "data.frame")

  if (!is_data_frame) stop("Input tbl must be a data.table/data.frame or coercible to a data.frame-like object")

  all_names = names(tbl)

  is_measure_vars_list = is.list(measure.vars)
  all_measure_vars = measure.vars
  if (is_measure_vars_list) all_measure_vars = unlist(measure.vars)
    
  if (is_id_vars_missing && ! is_measure_vars_missing) {
    id.vars = all_names
    id.vars = id.vars[!id.vars %in% all_measure_vars]
  } else if (is_measure_vars_missing && !is_id_vars_missing) {
    all_measure_vars = base::Filter(function(x) !x %in% id.vars, list(all_names))
  }
  skel = NULL
  collected_var_names = character(0)
  if (is_measure_regex) {
    message("!!WARNING!!: Regex using measure.vars does not guarantee ordered outputs.")
    message("!!WARNING!!: You must ensure that input columns are ordered with respect to the regex that you provide")
    message("!!WARNING!!: Otherwise, you should check that your output value columns are not mixed.")
    message("!!WARNING!!: Attempting to help by sorting column names first.")
    all_names = sort(all_names)
  }
  for (var_i in seq_along(measure.vars)) {
    var = measure.vars[var_i]
    if (is_measure_regex) var = grep(var, all_names, value = TRUE)
    if (is.list(var)) var = unlist(var)
    tbl_to_rbind = base::subset(tbl, select = names(tbl) %in% c(id.vars, var))
    if (do_drop) {
      na_mat = is.na(base::subset(tbl_to_rbind, select = names(tbl_to_rbind) %in% var))
      if (identical(drop_type, "na.omit.some")) {
        is_row_passing_na_test = rowSums(na_mat) < NCOL(tbl_to_rbind)
      } else {
        is_row_passing_na_test = !rowSums(na_mat) > 0
      }
      
      ## is_none_na = stats::complete.cases(
      ##   base::subset(tbl_to_rbind, select = names(tbl_to_rbind) %in% var)
      ## )
      tbl_to_rbind = base::subset(tbl_to_rbind, is_row_passing_na_test)
    }
    nm = names(tbl_to_rbind)
    for (i in seq_along(var)) {
      len_value_name = NROW(value.name)
      if (!(len_value_name > 1 && len_value_name == length(var))) {
        value_col_name = paste(value.name, "_", i, sep = "")
      } else {
        value_col_name = value.name[i]
      }
      nm[nm %in% var[i]] = value_col_name
    }
    names(tbl_to_rbind) = nm
    for (i in seq_along(var)) {
      var.col = paste(variable.name, "_", i, sep = "")
      tbl_to_rbind[[var.col]] = rep_len(var[i], NROW(tbl_to_rbind))
      ## tbl_to_rbind[[var.col]] = var[i]
      collected_var_names = c(collected_var_names, var.col)
    }
    ## if (inherits(tbl_to_rbind[["value_1"]], "character")) browser()
    colnames_skel = skel_names = names(skel)
    colnames_tbl_to_rbind = tbl_to_rbind_names = names(tbl_to_rbind)
    commons = intersect(colnames_skel, colnames_tbl_to_rbind)
    for (nm in commons) {
        x_skel = skel[[which(colnames_skel == nm)]]
        x_tbl = tbl_to_rbind[[which(colnames_tbl_to_rbind == nm)]]
        class_skel = class(x_skel)
        class_tbl = class(x_tbl)
        is_skel_character = inherits(x_skel, "character")
        is_tbl_character = inherits(x_tbl, "character")
        is_either_character = is_skel_character || is_tbl_character
        is_skel_numeric = is.numeric(x_skel)
        is_tbl_numeric = is.numeric(x_tbl)
        is_class_same = identical(class_skel, class_tbl)
        is_the_same = (
            ( is_skel_numeric && is_tbl_numeric )
            || is_class_same
        )
        is_different_but_numeric = (
            ( is_skel_numeric && is_tbl_numeric )
            && !is_class_same
        )
        do_change_to_character = !is_the_same && is_either_character
        do_change_to_double = is_different_but_numeric
        if (do_change_to_character) {
            skel[[which(colnames_skel == nm)]] = as.character(x_skel)
            tbl_to_rbind[[which(colnames_tbl_to_rbind == nm)]] = as.character(x_tbl)
        }
        if (do_change_to_double) {
            skel[[which(colnames_skel == nm)]] = as.double(x_skel)
            tbl_to_rbind[[which(colnames_tbl_to_rbind == nm)]] = as.double(x_tbl)
        }
    }
    skel = data.table:::rbind.data.table(skel, tbl_to_rbind, fill = TRUE, ignore.attr = TRUE)
  }
  collected_var_names = unique(collected_var_names)
  if (nzchar(group_regex)) {
    for (variable in collected_var_names) {
      skel[[variable]] = gsub(group_regex, group_select, skel[[variable]])
    }
  }
  if (nzchar(replacement_regex)) {
    for (variable in collected_var_names) {
      skel[[variable]] = gsub(replacement_regex, replacement, skel[[variable]])
    }    
  }
  remaining_var_names = collected_var_names[-1]
  remaining_names = names(skel)[!names(skel) %in% remaining_var_names]
  if (keep_first_variable_col && NROW(remaining_names) > 0) {
    skel = base::subset(skel, select = names(skel) %in% remaining_names)
    names(skel)[names(skel) == collected_var_names[1]] = gsub("_[0-9]+$", "", collected_var_names[1])
  }
  is_keep_remaining_flag_on = keep_remaining_cols || keep_original_cols
  
  if (is_keep_remaining_flag_on) {
    is_id_var = all_names %in% id.vars
    is_selection = rep_len(TRUE, length(all_names))
    if (!keep_original_cols) {
      is_selection = all_names %in% id.vars | (!all_names %in% c(all_measure_vars, value.name))
    }      
    remaining_tbl = base::subset(tbl, select = is_selection)
    skel = merge(skel, remaining_tbl, by = id.vars, all.x = TRUE)
  }
  
  return(skel)
}


#' Merge Cohort objects
#'
#' Combines two or more Cohort objects into a single Cohort
#'
#' @param x Cohort object to merge
#' @param y Cohort object to merge
#' @param ... Arbitrary remaining Cohort objects to merge
#' @param warn_duplicates Logical indicating whether to warn about duplicate pairs (default TRUE)
#' @param rename_duplicates Logical indicating whether to rename duplicate pairs instead of overwriting (default FALSE)
#' @return A new Cohort object containing all data from input Cohorts
#' 
#' @export merge.Cohort 
#' @export
merge.Cohort <- function(
	x, 
	y, 
	..., 
	prefer_x = TRUE, 
	prefer_y = FALSE, 
	prefer_y_na = FALSE, 
	warn_duplicates = TRUE, 
	rename_duplicates = FALSE
) {
  cohorts_dots <- list(...)
  is_x_missing = missing(x)
  is_y_missing = missing(y)
  is_x_or_y_missing = is_x_missing || is_y_missing
  number_cohorts_dots = NROW(cohorts_dots)
  length_cohorts = sum(as.integer(!is_x_missing), as.integer(!is_y_missing), number_cohorts_dots)
  # Validate inputs are all Cohorts
  if (length_cohorts < 2) {
    stop("At least two Cohort objects must be provided")
  }
  if (is_x_or_y_missing) {
    if (is_x_missing) print("x argument not provided!")
    if (is_y_missing) print("y argument not provided!")
    stop("Both x and y must be provided as Cohort objects")
  }
  cohorts = c(list(x), list(y), cohorts_dots)
  for (cohort in cohorts) {
    if (!inherits(cohort, "Cohort")) {
      stop("All arguments must be Cohort objects")
    }
  }

  cohorts_type = unlist(lapply(cohorts, function(cohort) cohort$type))
  is_cohort_type_same_in_all = all(cohorts_type == cohorts_type[1])
  if (!is_cohort_type_same_in_all) {
	stop(
		"Cohorts to be merged have different types!\n", 
		"Cohort type is defined at cohort object level, not at a sample level, currently.\n"
	)
  }

  # Get first cohort to initialize merged result
  merged_dt <- data.table::copy(cohorts[[1]]$inputs)

  # Merge remaining cohorts
  for (i in 2:length(cohorts)) {
    current_dt <- data.table::copy(cohorts[[i]]$inputs)

    # Check for duplicate pairs
    duplicate_pairs <- intersect(merged_dt$pair, current_dt$pair)
    if (length(duplicate_pairs) > 0) {
      if (warn_duplicates) {
        message(sprintf(
          "Found %d duplicate pair(s): %s",
          length(duplicate_pairs),
          paste(duplicate_pairs, collapse = ", ")
        ))
      }

      if (rename_duplicates) {
        # Add incrementing suffix to duplicate pairs
        for (dup_pair in duplicate_pairs) {
          suffix <- 1
          while (paste0(dup_pair, "_", suffix) %in% merged_dt$pair) {
            suffix <- suffix + 1
          }
          current_dt[pair == dup_pair, pair := paste0(pair, "_", suffix)]
        }
	  }
    }

    # Merge inputs data.tables
    merged_dt <- Skilift::merge.repl(
      merged_dt, 
      current_dt,
      by="pair", 
      all = TRUE, ## Need these two on to do outer join, which should be expected behavior, you don't want to lose anything,
	  prefer_x = prefer_x,
	  prefer_y = prefer_y,
	  prefer_y_na = prefer_y_na
    )
  }

  # Create new Cohort with merged data
  result = Skilift::copy(cohorts[[1]])
  result$inputs = merged_dt

  return(result)
}

#' Test path
#' 
#' Test if path exists robustly
#' 
#' @export
test_path = function(
  object, 
  rds_regex = ".rds$",
  gff_regex = ".gtf(.gz){0,}$|.gff([0-9]){0,}(.gz){0,}$",
  bcf_regex = ".bcf(.bgz|.gz){0,}$",
  vcf_regex = ".vcf(.bgz|.gz){0,}$",
  verbose = TRUE
) {
  is_null = is.null(object)
  is_character = is.character(object)
  is_len_one = NROW(object) == 1
  is_not_valid = is_character && ! NROW(object) == 1
  is_na = is_len_one && all(Skilift::is_loosely_na(object, other_nas = base::nullfile()))
  is_possible_path = is_character && is_len_one && !is_na
  is_existent_path = is_possible_path && all(file.exists(object))
  is_rds = is_possible_path && all(grepl(rds_regex, object))
  is_vcf = is_possible_path && all(grepl(vcf_regex, object))
  is_bcf = is_possible_path && all(grepl(bcf_regex, object))
  is_gff = is_possible_path && all(grepl(gff_regex, object))
  logicals = as.list(data.frame(
      is_null,
      is_character,
      is_len_one,
      is_not_valid,
      is_na,
      is_possible_path,
      is_existent_path,
      is_rds,
      is_vcf,
      is_bcf,
      is_gff
  ))
  if (verbose) {
    nms = names(logicals)
    message("Assigning:")
    for (nm in nms) {
      message(nm)
    }
  }
  list2env(logicals, envir = parent.frame())
  return(logicals)
}

#' Test path vector
#' 
#' Test if paths exist robustly
#' 
#' @export
test_paths = function(
  objects, 
  rds_regex = ".rds$",
  gff_regex = ".gtf(.gz){0,}$|.gff([0-9]){0,}(.gz){0,}$",
  bcf_regex = ".bcf(.bgz|.gz){0,}$",
  vcf_regex = ".vcf(.bgz|.gz){0,}$",
  verbose = TRUE
) {
  default_lgl = rep_len(FALSE, NROW(objects))
  is_null = is.null(objects)
  is_character = is.character(objects)
  is_na = Skilift::is_loosely_na(objects, other_nas = base::nullfile())
  is_possible_path = default_lgl
  if (is_character) {
    is_possible_path = !is_na
  }
  if (!is_character) {
	  objects = as.character(objects)
  }
  is_robust_file_exists = tryCatch(file.exists(objects), error = function(e) rep_len(FALSE, NROW(objects)))
  is_existent_path = is_possible_path & is_robust_file_exists
  is_rds = is_possible_path & grepl(rds_regex, objects)
  is_vcf = is_possible_path & grepl(vcf_regex, objects)
  is_bcf = is_possible_path & grepl(bcf_regex, objects)
  is_gff = is_possible_path & grepl(gff_regex, objects)
  logicals = list(
      is_null = is_null,
      is_character = is_character,
      is_na = is_na,
      is_possible_path = is_possible_path,
      is_existent_path = is_existent_path,
      is_rds = is_rds,
      is_vcf = is_vcf,
      is_bcf = is_bcf,
      is_gff = is_gff
  )
  if (verbose) {
    nms = names(logicals)
    message("Assigning:")
    for (nm in nms) {
      message(nm)
    }
  }
  list2env(logicals, envir = parent.frame())
  return(logicals)
}

#' Read jabba
#' 
#' Function to flexibly read in jabba files whether providing raw jabba list or ggraph
#' 
#' @export
process_jabba = function(jabba, allow_return_null = FALSE) {
  logicals = test_path(jabba, verbose = FALSE)
  do_stop = FALSE
  if (is_existent_path && is_rds) {
    jabba <- readRDS(jabba)
  } else if (is_existent_path) {
    msg = sprintf("Path exists but is not rds: %s", jabba)
    do_stop = TRUE
  } else if (is_character && (is_len_one || is_na)) {
    msg = sprintf("Path provided does not exist %s", jabba)
    do_stop = TRUE
  } else if (is_not_valid) {
    msg = sprintf("Path provided must be a length one string %s", jabba)
    do_stop = TRUE
  } else if (is_null) {
    msg = sprintf("Path provided is NULL")
    do_stop = TRUE
  }

  do_return_null = do_stop && allow_return_null
  do_error = do_stop && !allow_return_null
  if (do_return_null) return(NULL)
  if (do_error) stop(msg)

  is_jabba_list = is.list(jabba) && all(c("segstats", "purity", "ploidy", "junctions") %in% names(jabba))
  
  gg = jabba
  if (is_jabba_list) gg = gG(jabba = jabba)
  is_jabba_gg = inherits(gg, "gGraph")
  if (!is_jabba_gg) {
    stop("jabba must be a gGraph object or jabba like object")
  }
  return(gg)
}


#' robust name()
#'
#' gives back character vector same length of input regardless whether named or not
#'
#' @param str a path string
#' @return a string with multiple parentheses replaced with a single parenthesis
#' @export
names2 = function(x) {
    nm = names(x)
    if (is.null(nm))
        return(rep("", length.out = length(x)))
    else
        return(nm)
}

#' convert columns with NA to false
#'
#' coerce NA in columns of class "logical" to FALSE
#'
#' @param dt data.table
#' @param these_cols NULL by default, will select columns of class logical, otherwise will be specified
#' @return A data.table
#' @export
dt_na2false = function(dt, these_cols = NULL) {
    na2false = function(v)
    {
        ## v = ifelse(is.na(v), v, FALSE)
        v[is.na(v)] = FALSE
        as.logical(v)
    }
    if (is.null(these_cols)) {
        these_cols = which(sapply(dt, class) == "logical")
    }
    for (this_col in these_cols) {
        ## this_val = as.data.frame(dt[, this_col, with = FALSE])[,1]
        this_val = dt[[this_col]]
        data.table::set(dt, j = this_col, value = na2false(this_val))
    }
    return(dt)
}

#' Kind of NA
#' 
#' Test for NAs of different types
#' 
#' NA may not be the only type that we want to test for
#' 
#' If it's a character, we may want to loosely test for other "NAs"
#' @export
is_loosely_na = function(values, character_nas = c("NA", "na", "N/A", "n/a", "NULL", "Null", "null"), other_nas = NULL) {
	is_proper_na = is.na(values)
	is_values_character = is.character(values)
	is_empty = is_other_na_type = rep_len(FALSE, NROW(values))
	if (is.null(other_nas) || NROW(other_nas) == 0 || all(is.na(other_nas))) other_nas = character(0)
	if (!is.character(other_nas)) other_nas = as.character(other_nas)
	if (is_values_character) {
		is_other_na_type = tolower(values) %in% c(character_nas, other_nas)
		is_empty = nchar(values) == 0
	}
	is_na = is_proper_na | is_other_na_type | is_empty
	return(is_na)
}


#' merging data tables with collapsing columns with the same name
#'
#' Merge two data tables with various replacing strategies
#' for columns common between x and y that are not used to merge
#' (i.e. not specified in the "by" argument)
#'
#' @param replace_NA logical, only use values in dt.y, any dt.x not in dt.y is clobbered (NA)
#' @param delete_xiny logical, delete columns in x that intersect with y columns (remove previous columns)
#' @param force_y logical, should x and y common columns be merged?
#' @param prefer_y logical, for x and y entries sharing common by keys, prefer y (logic to control whether to ignore na or not encoded by prefer_y_na)
#' @param prefer_y_na logical, for x and y entries sharing common by keys, prefer y and ignore NAs
#' @param overwrite_x logical, if force_y = TRUE, should NA values in y replace x?
#' @return A data.table
#' @export merge.repl
merge.repl = function(dt.x,
                      dt.y,
                      sep = "_",
                      replace_NA = TRUE,
					  delete_xiny,
                      force_y = TRUE,
					  prefer_y,
					  prefer_x,
                      overwrite_x = FALSE,
					  prefer_y_na,
                      keep_order = FALSE,
                      keep_colorder = TRUE,
                      keep_factor = TRUE,
					  suffixes = c(".x", ".y"),
                      ...) {
    
    arg_lst = as.list(match.call())
    by.y = eval(arg_lst[['by.y']], parent.frame())
    by.x = eval(arg_lst[['by.x']], parent.frame())
    by = eval(arg_lst[['by']], parent.frame())
    all.x = eval(arg_lst[['all.x']], parent.frame())
    all.y = eval(arg_lst[['all.y']], parent.frame())
    all = eval(arg_lst[['all']], parent.frame())
    allow.cartesian = eval(arg_lst[['allow.cartesian']])
	
    key_x = key(dt.x)
    is_all.x_not_provided = is.null(all.x)
    is_all.y_not_provided = is.null(all.y)
    is_all.y_provided = !is.null(all.y)
    is_all_provided = !is.null(all)
    if (is_all.x_not_provided && is_all.y_not_provided) {
        all.x = TRUE
        all.y = FALSE
    }
    if (is_all.x_not_provided && is_all.y_provided) {
        all.x = FALSE
    }
    if (is_all_provided && identical(all, TRUE)) {
        all.y = TRUE
        all.x = TRUE
    }
    if (is.null(allow.cartesian)) {
        allow.cartesian = FALSE
    }
    if (!inherits(dt.x, "data.table")) {
        dt.x = as.data.table(dt.x)
    }
    if (!inherits(dt.y, "data.table")) {
        dt.y = as.data.table(dt.y)
    }
    if (keep_order == TRUE) {
        dt.x[['tmp.2345098712340987']] = seq_len(nrow(dt.x))
    }

	call_replace_NA = eval(arg_lst[['replace_NA']], parent.frame())
	was_replace_NA_provided = !is.null(call_replace_NA)


	call_delete_xiny = eval(arg_lst[['delete_xiny']], parent.frame())
	was_delete_xiny_provided = !is.null(call_delete_xiny)

	if (was_replace_NA_provided || !was_delete_xiny_provided) {
		message("replace_NA is deprecated, please provide delete_xiny instead next time..")
		message("using !replace_NA value provided: ", !replace_NA)
		delete_xiny = !replace_NA
	}


	call_force_y = eval(arg_lst[['force_y']], parent.frame())
	# call_replace_na_x = eval(arg_lst[['replace_na_x']], parent.frame())
	was_force_y_provided = !is.null(call_force_y)

    call_prefer_y = eval(arg_lst[['prefer_y']], parent.frame())
	was_prefer_y_provided = !is.null(call_prefer_y)

    
	if (was_force_y_provided || !was_prefer_y_provided) {
		message("force_y is deprecated, please provide prefer_y instead next time..")
		message("using force_y value provided: ", force_y)
		prefer_y = force_y
	}


	call_overwrite_x = eval(arg_lst[['overwrite_x']], parent.frame())
	was_overwrite_x_provided = !is.null(call_overwrite_x)

    call_prefer_y_na = eval(arg_lst[['prefer_y_na']], parent.frame())
	was_prefer_y_na_provided = !is.null(call_prefer_y_na)

    
	if (was_overwrite_x_provided || !was_prefer_y_na_provided) {
		message("overwrite_x is deprecated, please provide prefer_y_na instead next time..")
		message("using prefer_y_na value provided: ", overwrite_x)
		prefer_y_na = overwrite_x
	}

	call_prefer_x = eval(arg_lst[['prefer_x']], parent.frame())
	was_prefer_x_provided = !is.null(call_prefer_x)


    if (was_prefer_x_provided && identical(prefer_x, prefer_y)) {
        prefer_y = !prefer_x
        prefer_y_na = !prefer_x
    }

  # was_prefer_y_and_not_prefer_x_provided = was_prefer_y_provided && !was_prefer_x_provided
  # if (was_prefer_y_provided && !was_prefer_x_provided) {
  #   prefer_x = !prefer_y
  # }

  if (!was_prefer_x_provided) {
    prefer_x = !prefer_y
  }

  if (was_prefer_y_na_provided && !was_prefer_x_provided) {
    prefer_x = !prefer_y_na
  }

	is_preference_invalid = identical(prefer_y, prefer_x)
	if (is_preference_invalid) {
		stop("prefer_y and prefer_x are mutually exlusive")
	}


	is_only_delete_provided_and_true = was_delete_xiny_provided && !was_prefer_y_provided && identical(delete_xiny, TRUE)

	is_delete_and_prefer_choice_invalid = (
		identical(delete_xiny, TRUE) 
		&& (
			identical(delete_xiny, prefer_y) 
			|| identical(delete_xiny, prefer_y_na)
		)
	)
	if ( ! is_only_delete_provided_and_true && is_delete_and_prefer_choice_invalid) {
		message("delete_xiny: ", delete_xiny)
		message("prefer_y: ", prefer_y)
		message("prefer_y_na: ", prefer_y_na)
		stop("delete_x must be mutually exclusive with both prefer_y and prefer_y_na")
	}

	is_prefer_y_na_invalid = identical(prefer_y_na, TRUE) && !identical(prefer_y_na, prefer_y)
	if (is_prefer_y_na_invalid) {
		message("prefer_y_na and prefer_y args are incompatible")
		message("If prefer_y_na is set to TRUE, specify explicitly that you would prefer y values for joined columns by setting prefer_y to TRUE also")
		stop("prefer_y_na set to FALSE, but prefer_y set to TRUE")
	}
	

	is_suffixes_unique = identical(anyDuplicated(suffixes), 0L)
	is_suffixes_all_nonempty_string = is.character(suffixes) && all(nzchar(suffixes))
	is_suffixes_len_2 = NROW(suffixes) == 2
	if (!is_suffixes_len_2 || !is_suffixes_unique || !is_suffixes_all_nonempty_string) {
		stop("suffixes argument must be provided as two non empty, unique strings, e.g. suffixes = c('.x', '.y')")
	}

    dt.x[['in.x.2345098712340987']] = rep(TRUE, length.out = nrow(dt.x))
    dt.y[['in.y.2345098712340987']] = rep(TRUE, length.out = nrow(dt.y))

    new_ddd_args = list(
      by = by, by.x = by.x, by.y = by.y,
      all.x = all.x, all.y = all.y,
      allow.cartesian = allow.cartesian,
	  suffixes = suffixes
    )

    if (is.null(by.y) && is.null(by.x) && is.null(by)) {

        if (
			length(attributes(dt.x)[['sorted']]) > 0 
			&& length(attributes(dt.y)[['sorted']]) > 0
		) {
            k.x = data.table::key(dt.x)
            k.y = data.table::key(dt.y)
        } else {
            k.y = k.x = intersect(names2(dt.x), names2(dt.y))
            if (length(k.x) == 0)
                stop("no common columns to merge by!")
            message("intersecting by: ", paste(k.x, collapse = ", "))
            new_ddd_args[['by']] = k.x
        }
        if ((!is.null(k.x) && !is.null(k.y)) && !identical(k.x, k.y)) {
          stop(
            "neither by.x/by.y nor by are supplied, ",
            "keys of dt.x and dt.y ",
            "must be identical and non NULL"
          )
        }
        x.cols = setdiff(names(dt.x), k.x)
        y.cols = setdiff(names(dt.y), k.y)

    } else if (!is.null(by.x) && !is.null(by.y)) {

        x.cols = setdiff(names(dt.x), by.x)
        y.cols = setdiff(names(dt.y), by.y)
        new_ddd_args = new_ddd_args[setdiff(names(new_ddd_args), c("by"))]

    } else if (!is.null(by)) {

      x.cols = setdiff(names(dt.x), by)
      y.cols = setdiff(names(dt.y), by)
      if (! all(by %in% colnames(dt.x)) || ! all(by %in% colnames(dt.y))) {
        stop(
          "column ",
          by,
          " does not exist in one of the tables supplied",
          "\nCheck the column names"
        )
      }
      new_ddd_args = new_ddd_args[setdiff(names(new_ddd_args), c("by.y", "by.x"))]

    }
    intersecting_colnames = intersect(x.cols, y.cols)
    ## if (replace_in_x) {
    # if (!replace_NA) {
	dt.x.tomerge = dt.x
	if (delete_xiny) {
		dt.x.tomerge = data.table::copy(dt.x.tomerge)
		for (this_col in intersecting_colnames) {
			data.table::set(dt.x.tomerge, i = NULL, j = this_col, value = NULL)
		}
	}
	dt.repl = suppressWarnings(
		do.call(
			"merge",
			args = c(list(x = dt.x.tomerge, y = dt.y), new_ddd_args)
		)
	)
	dt_na2false(dt.repl, c("in.x.2345098712340987", "in.y.2345098712340987"))
	in.x = which(dt.repl[["in.x.2345098712340987"]])
	in.y = which(dt.repl[["in.y.2345098712340987"]])
	this_env = environment()
	
	for (this_col in intersecting_colnames) {
		x_cname = paste0(this_col, suffixes[1])
		y_cname = paste0(this_col, suffixes[2])
		x_col = dt.repl[[x_cname]]
		y_col = dt.repl[[y_cname]]
		is_x_factor = inherits(x_col, "factor")
		is_y_factor = inherits(y_col, "factor")
		is_either_xy_factor = is_x_factor || is_y_factor
		if ( (is_either_xy_factor) && keep_factor) {
			if (!is_x_factor) { x_col = factor(x_col); is_x_factor = TRUE }
			if (!is_y_factor) { y_col = factor(y_col); is_y_factor = TRUE }
		}
		if (is_x_factor && !keep_factor) { x_col = as.character(x_col); is_x_factor = FALSE } 
		if (is_y_factor && !keep_factor) { y_col = as.character(y_col); is_y_factor = FALSE }
		is_either_xy_factor = is_x_factor || is_y_factor
		
		if (prefer_y) {
			## overwrite_x means that y NAs in keys that overlap between the
			## two x and y tables will be preferred 
			if (!prefer_y_na) {
				if (is_either_xy_factor) {
					new_col = factor(y_col, forcats::lvls_union(list(y_col, x_col)))
					new_col[is.na(new_col)] = x_col[is.na(new_col)]
				} else {
					new_col = ifelse(!Skilift::is_loosely_na(y_col), y_col, x_col)
				}
			} else {
				if (is_either_xy_factor) {
					new_col = factor(x_col, forcats::lvls_union(list(y_col, x_col)))
				} else {
					new_col = x_col
				}
				new_col[in.y] = y_col[in.y]
			}
		} else if (prefer_x) {
			## Only take X column if 
			if (is_either_xy_factor) {
				new_col = factor(x_col, forcats::lvls_union(list(x_col, y_col)))
				new_col[Skilift::is_loosely_na(new_col) & !Skilift::is_loosely_na(y_col)] = y_col[is.na(new_col) & !is.na(y_col)]
			} else {
				new_col = ifelse(Skilift::is_loosely_na(x_col) & !Skilift::is_loosely_na(y_col), y_col, x_col)
			}
		} else {
			stop("How did this happen?")
		}
		data.table::set(
			dt.repl,
			j = c(x_cname, y_cname, this_col),
			value = list(NULL, NULL, this_env[["new_col"]])
		)
	}
    if (identical(keep_order, TRUE)) {
        data.table::setorderv(dt.repl, "tmp.2345098712340987")
        dt.repl[['tmp.2345098712340987']] = NULL
    }
    data.table::set(
      dt.repl,
      j = c("in.y.2345098712340987", "in.x.2345098712340987"),
      value = list(NULL, NULL)
    )
    if (keep_colorder) {
        x_cols = colnames(dt.x)
        ## get the order of columns in dt.repl in order of X with
        ## additional columns tacked on end
        data.table::setcolorder(
          dt.repl,
          intersect(
            union(
              colnames(dt.x),
              colnames(dt.repl)),
            colnames(dt.repl)
          )
        )
    }
    return(dt.repl)
}

#' make deep copy, recursively
#'
#' useful for dev
#' makes deep copy of R6 object, S4 object, or anything else really
#'
#' @name copy
#' @export copy
copy = function (x, recurse_list = TRUE, depth = 0L) {
  out = tryCatch(
    Skilift:::copy_internal(x,  recurse_list = TRUE, depth = 0L),
    error = function(e) {
      return(e$return_obj)
    }
  )
  return(out)

}

copy_internal = function (x, recurse_list = TRUE, verbose = FALSE, depth = 0L) {
    is_r6 = inherits(x, "R6")
    is_s4 = base::isS4(x)
    is_list = inherits(x, c("list"))
    is_datatable = inherits(x, "data.table")
    if (identical(depth, 0L)) top_env = environment()
    if (is_r6) {
      x2 = rlang::duplicate(x$clone(deep = T))
      if (identical(depth, 0L)) top_env$x2 = x2
      encenv = ".__enclos_env__"
      names_to_copy = names(x2[[encenv]])
      names_to_copy = names_to_copy[!names_to_copy %in% encenv]
      active_field = grep("active", names_to_copy, value = TRUE)
      active_names = names(x2[[encenv]][[active_field]])
      for (name in names_to_copy) {
        is_function = is.function(x2[[encenv]][[name]])
        names_in_env = names(x2[[encenv]][[name]])
        names_in_env = names_in_env[!names_in_env %in% encenv]
        for (nname in names_in_env) {
            if (name %in% "self" && nname %in% active_names) next
            obj = x2[[encenv]][[name]][[nname]]
            is_fun = is.function(obj)
            if (is_fun) next
            objname = paste(name, nname)
            is_nested_r6 = inherits(obj, "R6")
            topenv_obj = dynGet("top_env")$x2
            are_objects_equivalent = suppressWarnings(tryCatch(
                topenv_obj == obj,
                error = function(e) {
                    identical(topenv_obj, obj)
                }
            ))
            if (is_nested_r6 && all(are_objects_equivalent)) {
              cond = structure(
                list(
                  message = "Self-referential field detected",
                  return_obj = obj
                ),
                class = c("self_reference_error", "error", "condition")
              )
              stop(cond)
            }
            x2[[encenv]][[name]][[nname]] = Skilift:::copy_internal(obj, depth = depth + 1L)
        }
      }
      return(x2)
    } else if (is_s4) {
        x2 = rlang::duplicate(x)
        slns = slotNames(x2)
        for (sln in slns) {
            tryCatch({
                slot(x2, sln) = Skilift:::copy_internal(slot(x2, sln), depth = depth + 1L)
            }, error = function(e) NULL)
        }
        return(x2)
    } else if (is_list) {
        x2 = rlang::duplicate(x)
        if (identical(recurse_list, TRUE)) x2 = rapply(x2, Skilift:::copy_internal, how = "replace", depth = depth + 1L)
        return(x2)
    } else if (is_datatable) {
        x2 = data.table::copy(x)
        return(x2)
    } else {
        x2 = rlang::duplicate(x)
        return(x2)
    }
}


#' Version of utils::assignInNamespace
#'
#' can be used to reassign function into a namespace
#' USE WITH CAUTION
#'
#' @export
assign_in_namespace = function (x, value, ns, pos = -1, envir = as.environment(pos)) {
    nf <- sys.nframe()
    if (missing(ns)) {
        nm <- attr(envir, "name", exact = TRUE)
        if (is.null(nm) || substr(nm, 1L, 8L) != "package:")
            stop("environment specified is not a package")
        ns <- asNamespace(substring(nm, 9L))
    }
    else ns <- asNamespace(ns)
    ns_name <- getNamespaceName(ns)
    ## if (nf > 1L) {
    ##     if (ns_name %in% tools:::.get_standard_package_names()$base)
    ##         stop("locked binding of ", sQuote(x), " cannot be changed",
    ##             domain = NA)
    ## }
    if (bindingIsLocked(x, ns)) {
        in_load <- Sys.getenv("_R_NS_LOAD_")
        if (nzchar(in_load)) {
            if (in_load != ns_name) {
                msg <- gettextf("changing locked binding for %s in %s whilst loading %s",
                  sQuote(x), sQuote(ns_name), sQuote(in_load))
                if (!in_load %in% c("Matrix", "SparseM"))
                  warning(msg, call. = FALSE, domain = NA, immediate. = TRUE)
            }
        }
        else if (nzchar(Sys.getenv("_R_WARN_ON_LOCKED_BINDINGS_"))) {
            warning(gettextf("changing locked binding for %s in %s",
                sQuote(x), sQuote(ns_name)), call. = FALSE, domain = NA,
                immediate. = TRUE)
        }
        unlockBinding(x, ns)
        assign(x, value, envir = ns, inherits = FALSE)
        w <- options("warn")
        on.exit(options(w))
        options(warn = -1)
        lockBinding(x, ns)
    }
    else {
        assign(x, value, envir = ns, inherits = FALSE)
    }
    if (!isBaseNamespace(ns)) {
        S3 <- .getNamespaceInfo(ns, "S3methods")
        if (!length(S3))
            return(invisible(NULL))
        S3names <- S3[, 3L]
        if (x %in% S3names) {
            i <- match(x, S3names)
            genfun <- get(S3[i, 1L], mode = "function", envir = parent.frame())
            if (.isMethodsDispatchOn() && methods::is(genfun,
                "genericFunction"))
                genfun <- methods::slot(genfun, "default")@methods$ANY
            defenv <- if (typeof(genfun) == "closure")
                environment(genfun)
            else .BaseNamespaceEnv
            S3Table <- get(".__S3MethodsTable__.", envir = defenv)
            remappedName <- paste(S3[i, 1L], S3[i, 2L], sep = ".")
            if (exists(remappedName, envir = S3Table, inherits = FALSE))
                assign(remappedName, value, S3Table)
        }
    }
    invisible(NULL)
}

#' Test coverage values
#' 
#' Test for mean normalized coverage values
#' 
#' Dryclean, fragcounter, cobalt, or some other
#' binned coverage counter may emit coverage values in  
#' units of reads or mean normalized, gc- and/or mappability-bias
#' corrected coverage units.
#'
#' @export
test_coverage_normalized = function(coverage_values, tolerance = 0.1, fraction_near_1 = 0.9) {
	is_mean_all_equal = identical(all.equal(
		target = 1, 
		current = mean(coverage_values, na.rm = TRUE), 
		tolerance = tolerance
	), TRUE)
	is_median_all_equal = identical(all.equal(
		target = 1, 
		current = median(coverage_values, na.rm = TRUE), 
		tolerance = tolerance
	), TRUE)
	is_cov_na = is.na(coverage_values)
	ix_cov_na = which(is_cov_na)
	if (NROW(ix_cov_na)) {
		coverage_values[ix_cov_na] = -3e9
	}
	histdt = Skilift::test_hist(coverage_values, integer_breaks = -1:5)
	fraction_of_values_inside_integer_breaks = histdt[histdt$is_in_integer_breaks == TRUE, max(cfrac, na.rm = TRUE)]
	is_cov_near_one = fraction_of_values_inside_integer_breaks > fraction_near_1
	is_cov_likely_normalized = is_median_all_equal || is_mean_all_equal
	return(
		list(
			is_cov_likely_normalized = is_cov_likely_normalized,
			is_cov_near_one = is_cov_near_one
		)
	)
}


#' Test histogram
#' 
#' Get histogram of values + custom integer breaks
#' 
#' @export
test_hist = function(values, integer_breaks = -1:5, tolerance = 1e-12) {
	is_integer_breaks_empty = is.null(integer_breaks) || NROW(integer_breaks) == 0
	is_integer_breaks_na = any(is.na(integer_breaks)) 
	# (NROW(integer_breaks == 1) && is.na(integer_breaks)) || any(is.na(integer_breaks))
	if (is_integer_breaks_empty || is_integer_breaks_na) {
		integer_breaks = integer(0)
	}
	hist_breaks = c(
		integer_breaks, 
		min(values, na.rm = TRUE),
		max(values, na.rm = TRUE)
	)
	hist_breaks = unique(hist_breaks)
	histobj = graphics::hist(
		values, 
		breaks = hist_breaks,
    plot = FALSE
	)
	histdt = data.table(from = histobj$breaks[-NROW(histobj$breaks)], to = histobj$breaks[-1])
	histdt$counts = histobj$counts
	is_min_integer_break = abs(integer_breaks - min(integer_breaks, na.rm = TRUE)) <= tolerance
	integer_breaks_no_min = integer_breaks[!is_min_integer_break]
	is_break_min_int = abs(histdt$from - min(integer_breaks_no_min, na.rm = TRUE)) <= tolerance
	is_break_max_int = abs(histdt$to - max(integer_breaks, na.rm = TRUE)) <= tolerance
	ix_is_break_min_int = which(is_break_min_int)
	ix_is_break_max_int = which(is_break_max_int)
	ix_histdt_select = seq(from = ix_is_break_min_int, to = ix_is_break_max_int, by = 1)
	histdt[, csum := cumsum(counts)]
	histdt[, total := sum(counts)]
	histdt[, cfrac := csum / total]
	histdt[, is_in_integer_breaks := FALSE]
	histdt[ix_histdt_select, is_in_integer_breaks := TRUE]
	return(histdt)
}


nacharacter = function(df) {
  dm = dim(df)
  is_no_dimensions = is.null(dm)
  if (is_no_dimensions) return(df)
  nafun = function(x) {
    trimmed = trimws(x)
    xna = ifelse(
      is_loosely_na(trimmed) | !nzchar(trimmed),
      NA_character_,
      x
    )
    return(xna)
  }
  jx = seq_len(NCOL(df))
  for (j in jx) {
    v = df[[j]]
    is_character = is.character(v)
    if (!is_character) next
    vna = nafun(v)
    df[[j]] = vna
  }
  return(df)
}

#' Order to Rank
#'
#' Convert order index to rank
#'
#' Useful for ordering based on multiple factors
#' @export
order_to_rank <- function(x, ties.method = "average", order_fun = base::order) {
  o = order_fun(x)
  ## o <- stringr::str_order(x, numeric = TRUE)
  xs <- x[o]

  # identify ties under natural comparison
  is_new <- c(TRUE, xs[-1] != xs[-length(xs)])
  group <- cumsum(is_new)

  # rank unique groups
  group_rank <- rank(group, ties.method = ties.method)

  # expand back
  r <- numeric(length(x))
  r[o] <- group_rank
  r
}



#' deparse1 copy
#'
#' Robustly deparse object
#'
deparse1 <- function(expr, collapse = " ", width.cutoff = 500L, ...) {
  paste(deparse(expr, width.cutoff, ...), collapse = collapse)
}


#' get S4 Slot
#' 
#' Simple function that returns NULL if slot not present
#' instead of erroring out
#' 
#' @export
getslot = function(object, name, default = NULL) {
    suppressWarnings({
        is_character = tryCatch(is.character(name), error = function(e) FALSE)
        is_symbol_name = tryCatch(is.symbol(name), error = function(e) FALSE)
        is_symbol_substitute_name = tryCatch(is.symbol(substitute(name)), error = function(e) FALSE)
        is_to_be_deparsed = is_symbol_name || is_symbol_substitute_name
    })
    if (is_character) {
        nm = name
    }
    if (is_to_be_deparsed) {
        if (is_symbol_substitute_name) nm = substitute(name)
        nm = deparse1(nm)
    }
    ## Note object can be NULL
    if (!methods::.hasSlot(object, nm)) return(default)
    return(methods::slot(object, nm))
}

#' Get chain of S4 methods
#' 
#' Function that goes through the chain of arguments and returns a default
#' instead of erroring out
#' 
#' @export
getslotchain = function(object, ..., default = NULL) {
    args = match.call(expand.dots = FALSE)$...
    out_object = object
    for (arg in args) {
        out_object = getslot(out_object, as.character(arg), default = default)
    }
    return(out_object)
}

`%@%` = getslot


correct_ggplot_theme = function(ggplot_obj) {
  # The unexported function Skilift:::`%@%` is defined in utils.R
  ggplot_theme = ggplot_obj %@% theme
  do_populate_plot_margin = (
    ! is.null(ggplot_theme)
    && (
      (
        ! exists("plot.margin", ggplot_theme)
        && exists("margins", ggplot_theme)
      ) || (
        is.null(ggplot_theme[["plot.margin"]])
        && !is.null(ggplot_theme[["margins"]])
      )
    )
  )
    do_populate_plot_default_margin = (
    ! is.null(ggplot_theme)
    && (
      (
        ! exists("plot.margin", ggplot_theme)
        && ! exists("margins", ggplot_theme)
      ) || (
        is.null(ggplot_theme[["plot.margin"]])
        && is.null(ggplot_theme[["margins"]])
      )
    )
  )
  if (do_populate_plot_margin) {
    ggplot_theme[["plot.margin"]] = ggplot_theme[["margins"]]
    ggplot_obj@theme = ggplot_theme
  }
  if (do_populate_plot_default_margin) {
    ggplot_theme[["margins"]] = Skilift:::default_s7_ggplot2_margin()
    ggplot_theme[["plot.margin"]] = ggplot_theme[["margins"]]
    ggplot_obj@theme = ggplot_theme
  }
  return(ggplot_obj)
}


default_s7_ggplot2_margin = function() {
    main = function() {
      out = structure(c(5.5, 5.5, 5.5, 5.5), class = c("ggplot2::margin", 
      "simpleUnit", "unit", "unit_v2", "S7_object"), S7_class = structure(function (t = 0, 
          r = 0, b = 0, l = 0, unit = "pt", ...) 
      {
          warn_dots_empty()
          lens <- c(length(t), length(r), length(b), length(l))
          if (any(lens != 1)) {
              incorrect <- c("t", "r", "b", "l")[lens != 1]
              s <- if (length(incorrect) > 1) 
                  "s"
              else ""
              cli::cli_warn(c("In {.fn margin}, the argument{s} {.and {.arg {incorrect}}} should \\\n        have length 1, not length {.and {lens[lens != 1]}}.", 
                  i = "Argument{s} get(s) truncated to length 1."))
              t <- t[1]
              r <- r[1]
              b <- b[1]
              l <- l[1]
          }
          u <- unit(c(t, r, b, l), unit)
          S7::new_object(u)
      }, name = "margin", parent = structure(list(class = c("simpleUnit", 
      "unit", "unit_v2"), constructor = function (.data) 
      {
          stop(sprintf("S3 class <%s> doesn't have a constructor", 
              class[[1]]), call. = FALSE)
      }, validator = NULL), class = "S7_S3_class"), package = "ggplot2", properties = list(), abstract = FALSE, constructor = function (t = 0, 
          r = 0, b = 0, l = 0, unit = "pt", ...) 
      {
          warn_dots_empty()
          lens <- c(length(t), length(r), length(b), length(l))
          if (any(lens != 1)) {
              incorrect <- c("t", "r", "b", "l")[lens != 1]
              s <- if (length(incorrect) > 1) 
                  "s"
              else ""
              cli::cli_warn(c("In {.fn margin}, the argument{s} {.and {.arg {incorrect}}} should \\\n        have length 1, not length {.and {lens[lens != 1]}}.", 
                  i = "Argument{s} get(s) truncated to length 1."))
              t <- t[1]
              r <- r[1]
              b <- b[1]
              l <- l[1]
          }
          u <- unit(c(t, r, b, l), unit)
          S7::new_object(u)
      }, class = c("S7_class", "S7_object")), unit = 8L)
      return(out)
    }
    tryCatch(
      main(), 
      error = function(e) {
        c(5.5, 5.5, 5.5, 5.5)
      }
    )
}

#' Generic coverage parser
#' 
#' Read any coverage file or object 
#' 
#' @author GPT 5.4 + Kevin Hadi
read_coverage_any <- function(tumor_coverage) {
    as_cov_granges <- function(x) {
        if (inherits(x, "GRanges")) {
            return(x)
        }

        node_gr <- tryCatch(x$nodes$gr, error = function(e) NULL)
        if (!is.null(node_gr) && inherits(node_gr, "GRanges")) {
            return(node_gr)
        }

        if (is.data.frame(x) || data.table::is.data.table(x)) {
            return(gUtils::dt2gr(data.table::as.data.table(x)))
        }

        NULL
    }

    if (is.null(tumor_coverage)) {
        stop("Please provide a valid path to a coverage file.")
    }

    if (!is.character(tumor_coverage)) {
        cov <- as_cov_granges(tumor_coverage)
        if (is.null(cov)) {
            stop("tumor_coverage must be a GRanges or a GRanges-compatible object.")
        }
        return(cov)
    }

    text_try <- tryCatch(
        {
            out <- gGnome:::readCov(tumor_coverage)
            cov <- as_cov_granges(out)
            if (is.null(cov)) {
                stop("Text coverage parser did not return coverage GRanges")
            }
            cov
        },
        error = function(e) e
    )
    if (!inherits(text_try, "error")) {
        return(text_try)
    }

    rds_try <- tryCatch(
        {
            out <- readRDS(tumor_coverage)
            cov <- as_cov_granges(out)
            if (is.null(cov)) {
                stop("RDS parser did not return a GRanges-compatible coverage object")
            }
            cov
        },
        error = function(e) e
    )
    if (!inherits(rds_try, "error")) {
        return(rds_try)
    }

    stop(
        paste0(
            "Could not parse coverage file with JaBbA, text, or RDS readers. ",
            "Text error: ", conditionMessage(text_try), "; ",
            "RDS error: ", conditionMessage(rds_try)
        )
    )
}


#' Generic segmentation parser
#' 
#' Read any segmentation file or object 
#' 
#' @author GPT 5.4 + Kevin Hadi
load_segmentation_any <- function(seg_path) {
  ## Try multiple segmentation readers so jabba_path can be a JaBbA gGraph,
  ## a generic RDS, or a text file coercible to GRanges via gUtils::dt2gr().
  as_seg_granges <- function(x) {
    if (inherits(x, "GRanges")) {
      return(x)
    }
    node_gr <- tryCatch(x$nodes$gr, error = function(e) NULL)
    if (!is.null(node_gr) && inherits(node_gr, "GRanges")) {
      return(node_gr)
    }
    if (is.data.frame(x) || data.table::is.data.table(x)) {
      return(gUtils::dt2gr(data.table::as.data.table(x)))
    }
    NULL
  }

  jabba_try <- tryCatch(
    {
      jab <- Skilift:::process_jabba(seg_path)
      seg_gr <- as_seg_granges(jab)
      if (is.null(seg_gr)) {
        stop("JaBbA parser succeeded but did not return segmentation GRanges")
      }
      list(seg_gr = seg_gr, pp_source = jab, segstats_source = jab)
    },
    error = function(e) e
  )
  if (!inherits(jabba_try, "error")) {
    return(jabba_try)
  }

  rds_try <- tryCatch(
    {
      out <- readRDS(seg_path)
      seg_gr <- as_seg_granges(out)
      if (is.null(seg_gr)) {
        stop("RDS parser did not return a GRanges-compatible segmentation object")
      }
      pp_source <- tryCatch({
        if (!is.null(out$purity) || !is.null(out$ploidy) || !is.null(out$meta)) out else NULL
      }, error = function(e) NULL)
      segstats_source <- tryCatch({
        if (!is.null(out$nodes$dt)) out else NULL
      }, error = function(e) NULL)
      list(seg_gr = seg_gr, pp_source = pp_source, segstats_source = segstats_source)
    },
    error = function(e) e
  )
  if (!inherits(rds_try, "error")) {
    return(rds_try)
  }

  text_try <- tryCatch(
    {
      seg_dt <- data.table::fread(seg_path)
      list(
        seg_gr = gUtils::dt2gr(seg_dt),
        pp_source = NULL,
        segstats_source = NULL
      )
    },
    error = function(e) e
  )
  if (!inherits(text_try, "error")) {
    return(text_try)
  }

  stop(
    paste0(
      "Could not parse segmentation file with JaBbA, RDS, or text readers. ",
      "JaBbA error: ", conditionMessage(jabba_try), "; ",
      "RDS error: ", conditionMessage(rds_try), "; ",
      "Text error: ", conditionMessage(text_try)
    )
  )
}

# Helpers for flexible variant reading and column heuristics
.variant_column_aliases <- list(
    seqnames = c("seqnames", "seqname", "chromosome", "chrom", "chr", "contig", "rname", "space"),
    start = c("start", "start_position", "pos", "position", "pos1", "loc.start", "begin"),
    end = c("end", "end_position", "stop", "pos2", "loc.end"),
    strand = c("strand", "str"),
    REF = c("ref", "reference_allele", "ref_allele", "reference"),
    ALT = c("alt", "tumor_seq_allele2", "tum_allele2", "tumor_allele2", "alternate_allele", "alt_allele", "alternate",
            "tumor_seq_allele1", "tum_allele1", "tumor_allele1")
)

# Read the raw input into a data.table but do not mutate an in-memory data.table the caller provided.
.read_variant_input <- function(variants, genome = "hg19", ...) {
    allele_text <- function(x) {
        if (inherits(x, "List")) x <- as.list(x)
        if (is.list(x)) return(vapply(x, function(alleles) paste(as.character(alleles), collapse = ","), character(1)))
        as.character(x)
    }

    if (is.character(variants)) {
        if (length(variants) != 1L || is.na(variants) || !nzchar(variants)) {
            stop("variants must be a single non-missing file path.")
        }
        path <- path.expand(variants)
        if (!file.exists(path) || dir.exists(path)) {
            stop("Variant file does not exist: ", path)
        }
        if (grepl("\\.rds$", path, ignore.case = TRUE)) {
            variants <- readRDS(path)
        } else {
            if (grepl("\\.(gz|bgz)$", path, ignore.case = TRUE)) {
                unpacked <- tempfile(fileext = ".vcf")
                on.exit(unlink(unpacked), add = TRUE)
                decompress <- function() {
                    input <- gzfile(path, "rb")
                    on.exit(close(input), add = TRUE)
                    output <- file(unpacked, "wb")
                    on.exit(close(output), add = TRUE)
                    repeat {
                        chunk <- readBin(input, "raw", n = 1048576L)
                        if (!length(chunk)) break
                        writeBin(chunk, output)
                    }
                }
                decompress()
                path <- unpacked
            }
            find_header <- function() {
                input <- file(path, "rt", encoding = "UTF-8")
                on.exit(close(input))
                line_number <- 0L
                repeat {
                    line <- readLines(input, n = 1L, warn = FALSE)
                    if (!length(line)) stop("Variant file has no header: ", variants)
                    line_number <- line_number + 1L
                    if (grepl("^#CHROM\\t", line)) {
                        return(list(vcf = TRUE, skip = line_number - 1L, line = line))
                    }
                    if (nzchar(trimws(line)) && !grepl("^\\s*#", line)) {
                        return(list(vcf = FALSE, skip = line_number - 1L, line = line))
                    }
                }
            }
            header <- find_header()
            if (header$vcf) {
                variants <- gGnome:::read_vcf(path, hg = genome, ...)
            } else if (grepl("VARIANT_SUMMARY|MUTATION_EFFECT_DESCRIPTION", header$line, ignore.case = TRUE)) {
                # read.delim handles quoted tabs, embedded newlines and doubled quotes in descriptive MAF fields.
                variants <- utils::read.delim(file = path, skip = header$skip, header = TRUE,
                    sep = "\t", quote = "\"", comment.char = "", check.names = FALSE,
                    stringsAsFactors = FALSE, colClasses = "character", na.strings = character(),
                    fileEncoding = "UTF-8")
            } else {
                variants <- data.table::fread(file = path, skip = header$skip, header = TRUE,
                    check.names = FALSE, keepLeadingZeros = TRUE)
            }
        }
    }

    if (inherits(variants, "GRanges")) {
        if (!is.null(variants$REF)) variants$REF <- allele_text(variants$REF)
        if (!is.null(variants$ALT)) variants$ALT <- allele_text(variants$ALT)
        return(gUtils::gr2dt(variants))
    }
    if (data.table::is.data.table(variants)) return(variants)
    if (is.data.frame(variants)) return(data.table::as.data.table(variants))
    stop("variants must be a file path, data.frame, data.table or GRanges.")
}

# Parse ordered breakpoint loci without turning a fusion into an interchromosomal range.
.variant_fusion_coordinates <- function(values, detect_only = FALSE) {
    point <- "[^[:space:]:,-]+:[0-9]+"
    rows <- which(!is.na(values) & grepl(paste0("^", point, "(?:-", point, ")+$"), values, perl = TRUE))
    if (detect_only) return(length(rows) > 0L)
    if (!length(rows)) return(NULL)
    points <- regmatches(values[rows], gregexpr(paste0(point, "(?:-|$)"), values[rows], perl = TRUE))
    counts <- base::lengths(points)
    points <- sub("-$", "", unlist(points, use.names = FALSE))
    positions <- as.numeric(sub("^.*:", "", points))
    if (any(!is.finite(positions) | positions < 1 | positions > .Machine$integer.max)) {
        stop("Fusion breakpoints must contain positive, non-missing integer coordinates.")
    }
    positions <- as.integer(positions)
    chromosomes <- gUtils::remap_seqlevels(sub(":[0-9]+$", "", points), style = "NCBI")
    first <- cumsum(counts) - counts + 1L
    intervals <- paste0(chromosomes, ":", positions, "-", positions)
    coords <- vapply(seq_along(rows), function(i) {
        paste(intervals[seq.int(first[i], length.out = counts[i])], collapse = ",")
    }, character(1))
    list(rows = rows, seqnames = chromosomes[first], start = positions[first],
        end = positions[first], fusion_gene_coords = coords)
}

# Probe columns for locus-like values in the first up-to-3 rows.
# Point loci span the reference allele; explicit ranges keep their supplied end.
.variant_locus_coordinates <- function(variants, column = NULL, ref = NULL) {
    locus_pattern <- "^([^[:space:]:]+):([0-9]+)(?:-([0-9]+))?$"
    if (is.null(column)) {
        probe_rows <- seq_len(min(3L, nrow(variants)))
        candidates <- which(vapply(variants, function(values) {
            if (!is.atomic(values) || !is.null(dim(values))) return(FALSE)
            probe <- trimws(as.character(values[probe_rows]))
            any(!is.na(probe) & grepl(locus_pattern, probe, perl = TRUE)) ||
                .variant_fusion_coordinates(probe, detect_only = TRUE)
        }, logical(1)))
        if (length(candidates) > 1L) {
            stop("Ambiguous locus columns in first three rows: ", paste(names(variants)[candidates], collapse = ", "))
        }
        if (!length(candidates)) return(NULL)
        column <- candidates
    }
    values <- trimws(as.character(variants[[column]]))
    matches <- !is.na(values) & grepl(locus_pattern, values, perl = TRUE)
    chromosome <- rep(NA_character_, length(values))
    position <- finish <- rep(NA_real_, length(values))
    chromosome[matches] <- sub(locus_pattern, "\\1", values[matches], perl = TRUE)
    position[matches] <- as.numeric(sub(locus_pattern, "\\2", values[matches], perl = TRUE))
    end_text <- sub(locus_pattern, "\\3", values[matches], perl = TRUE)
    explicit_range <- nzchar(end_text)
    finish[matches] <- ifelse(explicit_range, as.numeric(end_text), position[matches])
    point_rows <- which(matches)[!explicit_range]
    if (length(point_rows)) {
        ref_length <- if (is.null(ref)) rep(1L, length(values)) else pmax(1L, nchar(as.character(ref)), na.rm = TRUE)
        finish[point_rows] <- position[point_rows] + ref_length[point_rows] - 1L
    }
    out <- list(seqnames = chromosome, start = position, end = finish)
    fusion <- .variant_fusion_coordinates(values)
    if (!is.null(fusion)) {
        for (field in c("seqnames", "start", "end")) out[[field]][fusion$rows] <- fusion[[field]]
        out$fusion_gene_coords <- rep(NA_character_, length(values))
        out$fusion_gene_coords[fusion$rows] <- fusion$fusion_gene_coords
    }
    out
}

# Infer nucleotide alleles from one unambiguous slash-delimited column.
.variant_genotype_alleles <- function(variants, exclude = integer()) {
    if (!nrow(variants)) return(NULL)
    allele_pair <- "^[ACGTNacgtn]+/[ACGTNacgtn]+$"
    probe_rows <- seq_len(min(3L, nrow(variants)))
    matching_column <- function(index) {
        values <- variants[[index]]
        if (!is.atomic(values) || !is.null(dim(values))) return(FALSE)
        probe <- trimws(as.character(values[probe_rows]))
        any(!is.na(probe) & grepl(allele_pair, probe, perl = TRUE))
    }
    genotype_columns <- which(tolower(names(variants)) == "genotype")
    genotype_matches <- genotype_columns[vapply(genotype_columns, matching_column, logical(1))]
    if (length(genotype_matches) > 1L) stop("Ambiguous Genotype columns contain nucleotide allele pairs.")
    candidates <- if (length(genotype_matches)) genotype_matches else {
        setdiff(which(vapply(seq_along(variants), matching_column, logical(1))), exclude)
    }
    if (length(candidates) > 1L) {
        stop("Ambiguous genotype allele columns in first three rows: ", paste(names(variants)[candidates], collapse = ", "))
    }
    if (!length(candidates)) return(NULL)
    values <- trimws(as.character(variants[[candidates]]))
    valid <- !is.na(values) & grepl(allele_pair, values, perl = TRUE)
    alleles <- data.table::tstrsplit(values, "/", fixed = TRUE, keep = 1:2, type.convert = FALSE)
    if (length(alleles) < 2L) alleles[[2L]] <- rep(NA_character_, length(values))
    ref <- toupper(alleles[[1L]])
    alt <- toupper(alleles[[2L]])
    ref[!valid] <- NA_character_
    alt[!valid] <- NA_character_
    list(REF = ref, ALT = alt)
}

#' Read variants from common file formats
#'
#' Read VCF, MAF, TSV or CSV files into a data.table with GRanges-style
#' columns: seqnames, start, end, strand, REF and ALT. Additional annotations
#' are retained. Coordinates are 1-based and inclusive; chromosome names are
#' remapped to NCBI style with gUtils::remap_seqlevels(). Allele representations
#' are not changed. VCF records are not filtered or
#' expanded: multiple ALT alleles are comma-separated in a single row.
#'
#' @param variants A local file path, data.frame, data.table or GRanges.
#'   Gzip/BGZF-compressed text files and RDS files containing these objects
#'   are also supported. Text formats are detected from their headers.
#' @param genome Reference genome passed to the VCF reader (default hg19).
#' @param ... Additional arguments to gGnome's VCF reader, such as geno.
#' @param schema Event input-to-output mapping, JSON file/inline object or gOS
#'   descriptors. The source mapped to Variant_g is tried explicitly as a locus
#'   before coordinate aliases or guessing. Other mappings do not rename reader columns.
#'   The mapped source is scanned across all rows. If any locus values conform,
#'   they override existing coordinates; nonconforming rows retain missing coordinates.
#'   If none conform, ordinary aliases and guessing apply. Invalid numeric ranges
#'   still error. Source fields are preserved, and point loci span the REF allele.
#' @details Common coordinate and allele column aliases are recognized,
#'   including MAF's Chromosome, Start_Position, End_Position,
#'   Reference_Allele and Tumor_Seq_Allele2. Tumor_Seq_Allele1 is used when
#'   allele2 is absent or matches the reference and allele1 differs.
#'   If coordinate columns are absent, the first three rows of every column
#'   are inspected for chromosome:position or chromosome:start-end strings.
#'   A unique matching column is parsed for all rows; explicit coordinate
#'   columns take precedence. Non-locus rows (such as negative controls) are
#'   retained with missing inferred coordinates. Ambiguous columns error.
#'   Ordered fusion loci such as `chr22:23631808-chr9:133729451` (two or more
#'   single-base breakpoints) remain one row. The first breakpoint supplies
#'   seqnames/start/end; fusion_gene_coords contains every normalized breakpoint
#'   as comma-separated chr:pos-pos intervals, in input order. REF does not extend
#'   fusion breakpoints. Every breakpoint must be a positive integer coordinate.
#'   Missing REF or ALT columns without a qualifying nucleotide pair are filled
#'   with NA; coding and other non-nucleotide annotations are not used. Alleles
#'   can be inferred when the first three rows of a unique column contain
#'   nucleotide pairs such as `G/T`; a `Genotype` column takes precedence.
#'   Slash-delimited values are split once, case is normalized to uppercase,
#'   and invalid later values become missing. Numeric and phased genotypes are
#'   not inferred. Explicit REF and ALT columns take precedence, including for
#'   rows with missing values.
#'   Without an end column, the reference allele length determines the end (at least one base); point
#'   loci use the same rule, while explicit locus ranges retain their end.
#'   Complete `vcf_pos`, `vcf_ref` and `vcf_alt` columns supply normalized start,
#'   REF and ALT, and the end is derived from REF length while original columns
#'   remain available. Descriptive OncoKB MAF text is parsed with quote-aware
#'   handling of tabs, newlines and doubled quotes.
#'   Missing strand values become `*`. Input tables are not modified by
#'   reference. Invalid explicit coordinates produce an error.
#' @return A data.table with the six standard columns first, followed by
#'   remaining input columns. REF and ALT are character vectors.
#' @export
read_any_variants <- function(variants, genome = "hg19", ..., schema = NULL) {
    event_mapping <- .event_schema_mapping(schema)
    if (!is.null(attr(event_mapping, "event_replay", exact = TRUE))) {
        return(.event_replay_read(variants, event_mapping))
    }
    owned <- !data.table::is.data.table(variants)
    dt <- .read_variant_input(variants, genome = genome, ...)
    if (!owned) dt <- data.table::copy(dt)
    data.table::setalloccol(dt)
    if (anyDuplicated(names(dt))) stop("Variant column names must be unique.")
    locus_source <- names(event_mapping)[event_mapping == "Variant_g"]
    if (length(locus_source) && !locus_source %in% names(dt)) {
        stop("Schema input columns not found: ", locus_source)
    }

    allele_text <- function(x) {
        if (inherits(x, "List")) x <- as.list(x)
        if (is.list(x)) return(vapply(x, function(alleles) paste(as.character(alleles), collapse = ","), character(1)))
        as.character(x)
    }

    aliases <- .variant_column_aliases
    column_names <- sub("^#", "", tolower(names(dt)))
    index_for <- function(aliases) {
        index <- match(aliases, column_names)
        index <- index[!is.na(index)]
        if (length(index)) index[1L] else NA_integer_
    }
    allele1_index <- index_for(c("tumor_seq_allele1", "tum_allele1", "tumor_allele1"))
    source_indices <- setNames(vapply(names(aliases), function(field) index_for(aliases[[field]]), integer(1)), names(aliases))
    vcf_index <- match(c("vcf_pos", "vcf_ref", "vcf_alt"), column_names)
    has_vcf_trio <- !anyNA(vcf_index)
    explicit_ref <- !is.na(source_indices["REF"])
    explicit_alt <- !is.na(source_indices["ALT"])
    for (field in names(aliases)) {
        if (!field %in% names(dt) && !is.na(source_indices[field])) {
            data.table::set(dt, j = field, value = dt[[source_indices[field]]])
        }
    }
    if (has_vcf_trio) {
        data.table::set(dt, j = "start", value = dt[[vcf_index[1L]]])
        data.table::set(dt, j = "REF", value = dt[[vcf_index[2L]]])
        data.table::set(dt, j = "ALT", value = dt[[vcf_index[3L]]])
        explicit_ref <- explicit_alt <- TRUE
    }
    if (!"REF" %in% names(dt)) data.table::set(dt, j = "REF", value = rep(NA_character_, nrow(dt)))
    if (!"ALT" %in% names(dt)) data.table::set(dt, j = "ALT", value = rep(NA_character_, nrow(dt)))
    data.table::set(dt, j = "REF", value = allele_text(dt$REF))
    data.table::set(dt, j = "ALT", value = allele_text(dt$ALT))
    inferred_alleles <- if (!explicit_ref || !explicit_alt) {
        .variant_genotype_alleles(dt, exclude = unname(source_indices[c("REF", "ALT")]))
    } else NULL
    if (!is.null(inferred_alleles)) {
        if (!explicit_ref) data.table::set(dt, j = "REF", value = inferred_alleles$REF)
        if (!explicit_alt) data.table::set(dt, j = "ALT", value = inferred_alleles$ALT)
    }
    if (!has_vcf_trio && !is.na(allele1_index) && !any(c("alt", "alternate_allele", "alt_allele", "alternate") %in% column_names)) {
        allele1 <- allele_text(dt[[allele1_index]])
        use_allele1 <- which(!is.na(dt$ALT) & dt$ALT == dt$REF & allele1 != dt$REF & !is.na(allele1))
        if (length(use_allele1)) data.table::set(dt, i = use_allele1, j = "ALT", value = allele1[use_allele1])
    }
    inferred_missing <- rep(FALSE, nrow(dt))
    inferred_fields <- character()
    locus_coords <- if (length(locus_source)) {
        .variant_locus_coordinates(dt, column = locus_source, ref = dt$REF)
    } else NULL
    explicit_locus <- !is.null(locus_coords) && (nrow(dt) == 0L || any(!is.na(locus_coords$start)))
    if (explicit_locus || !all(c("seqnames", "start") %in% names(dt))) {
        if (!explicit_locus) locus_coords <- .variant_locus_coordinates(dt, ref = dt$REF)
        if (!is.null(locus_coords)) {
            values_seq <- locus_coords$seqnames
            values_start <- locus_coords$start
            values_end <- locus_coords$end
            matches <- !is.na(values_seq) & !is.na(values_start)
            inferred_missing <- !matches
            coordinate_fields <- if (explicit_locus) c("seqnames", "start", "end") else setdiff(c("seqnames", "start", "end"), names(dt))
            for (field in coordinate_fields) {
                value <- switch(field, seqnames = values_seq, start = values_start, end = values_end)
                inferred_fields <- c(inferred_fields, field)
                data.table::set(dt, j = field, value = value)
            }
            if (!is.null(locus_coords$fusion_gene_coords)) {
                data.table::set(dt, j = "fusion_gene_coords", value = locus_coords$fusion_gene_coords)
            }
        }
    }
    missing_columns <- setdiff(c("seqnames", "start"), names(dt))
    if (length(missing_columns)) stop("Missing required variant columns (or aliases): ", paste(missing_columns, collapse = ", "))
    data.table::set(dt, j = "seqnames", value = as.character(dt$seqnames))
    missing_seqnames <- is.na(dt$seqnames) | !nzchar(dt$seqnames)
    if (any(missing_seqnames & !("seqnames" %in% inferred_fields & inferred_missing))) {
        stop("Variant seqnames must not be missing or empty.")
    }
    data.table::set(dt, j = "seqnames", value = gUtils::remap_seqlevels(dt$seqnames, style = "NCBI"))
    coordinate <- function(x, field) {
        value <- if (is.numeric(x)) x else suppressWarnings(as.numeric(as.character(x)))
        if (any(is.na(value) & !(field %in% inferred_fields & inferred_missing)) ||
            any(!is.na(value) & (!is.finite(value) | value < 1 | value > .Machine$integer.max | value != trunc(value)), na.rm = TRUE)) {
            stop("Variant ", field, " must contain positive, non-missing integer coordinates.")
        }
        as.integer(value)
    }
    data.table::set(dt, j = "start", value = coordinate(dt$start, "start"))
    if ((has_vcf_trio && !explicit_locus) || !"end" %in% names(dt)) {
        data.table::set(dt, j = "end", value = as.numeric(dt$start) + pmax(1L, nchar(dt$REF), na.rm = TRUE) - 1L)
    }
    data.table::set(dt, j = "end", value = coordinate(dt$end, "end"))
    if (any(dt$end < dt$start, na.rm = TRUE)) stop("Variant end must be at least start.")
    strand <- if ("strand" %in% names(dt)) as.character(dt$strand) else rep("*", nrow(dt))
    strand[is.na(strand) | strand %in% c("", ".")] <- "*"
    if (any(!strand %in% c("+", "-", "*"))) stop("Variant strand must be +, - or *.")
    data.table::set(dt, j = "strand", value = strand)
    data.table::setcolorder(dt, c("seqnames", "start", "end", "strand", "REF", "ALT"))
    dt
}
