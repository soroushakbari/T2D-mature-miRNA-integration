options(stringsAsFactors = FALSE)

required_pkgs <- c("here")

missing_required <- required_pkgs[
  !vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_required) > 0) {
  stop(
    "Missing required package(s): ",
    paste(missing_required, collapse = ", "),
    "\nInstall first, e.g. install.packages('here')"
  )
}

biobase_available <- requireNamespace("Biobase", quietly = TRUE)

project_root <- here::here()

validation_dir <- file.path(project_root, "results", "tables", "validation")
metadata_dir   <- file.path(project_root, "metadata")
log_dir        <- file.path(project_root, "logs")

dir.create(validation_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(metadata_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(log_dir, "audit_validation_cohort_candidate_coverage_v1.txt")

sink(log_file, split = TRUE)
on.exit({
  sink()
}, add = TRUE)

expected_panel <- c(
  "hsa-miR-1271-5p",
  "hsa-let-7e-5p",
  "hsa-miR-146b-3p"
)

discovery_core_series <- c(
  "GSE176025",
  "GSE185845"
)

sensitivity_series <- c(
  "GSE86069"
)

known_excluded_no_clean_mature_mapping <- c(
  "GSE21232",
  "GSE38291",
  "GSE29221",
  "GSE29226",
  "GSE29231"
)

contrast_of_interest <- "T2D_vs_control"

safe_read_csv <- function(rel_path, required = FALSE) {
  abs_path <- file.path(project_root, rel_path)

  out <- list(
    rel_path = rel_path,
    abs_path = abs_path,
    exists = file.exists(abs_path),
    readable = FALSE,
    data = data.frame(),
    error = NA_character_
  )

  if (!out$exists) {
    out$error <- "file_missing"
    if (required) stop("Required file missing: ", rel_path)
    return(out)
  }

  dat <- tryCatch(
    utils::read.csv(
      abs_path,
      check.names = FALSE,
      stringsAsFactors = FALSE,
      fileEncoding = "UTF-8-BOM"
    ),
    error = function(e) e
  )

  if (inherits(dat, "error")) {
    out$error <- conditionMessage(dat)
    if (required) stop("Could not read required file: ", rel_path, "\nError: ", out$error)
    return(out)
  }

  out$readable <- TRUE
  out$data <- dat
  out
}

clean_chr <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x[x %in% c("", "NA", "NaN", "NULL", "null", "None", "not available", "not_available")] <- NA_character_
  x
}

collapse_unique <- function(x, max_n = 20) {
  x <- unique(clean_chr(x))
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_character_)
  if (length(x) > max_n) {
    return(paste0(paste(head(x, max_n), collapse = "; "), "; ..."))
  }
  paste(x, collapse = "; ")
}

find_first_col <- function(dat, candidates) {
  if (nrow(dat) == 0 && ncol(dat) == 0) return(NA_character_)
  hit <- candidates[candidates %in% colnames(dat)]
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

find_series_col <- function(dat) {
  find_first_col(dat, c(
    "series_id", "geo_series", "GSE", "gse", "Series", "series", "dataset_id", "accession"
  ))
}

find_platform_col <- function(dat) {
  find_first_col(dat, c(
    "platform", "platform_id", "GPL", "gpl", "platform_accession", "platform_id_detected"
  ))
}

detect_series_from_path <- function(path) {
  bn <- basename(path)
  hit <- regmatches(bn, regexpr("GSE[0-9]+", bn, ignore.case = TRUE))
  if (length(hit) == 0 || identical(hit, character(0))) return(NA_character_)
  toupper(hit)
}

safe_num <- function(x) {
  suppressWarnings(as.numeric(x))
}

is_eset <- function(x) {
  biobase_available && inherits(x, "ExpressionSet")
}

extract_esets_recursive <- function(x, max_depth = 5) {
  if (max_depth < 0) return(list())

  if (is_eset(x)) return(list(x))

  if (is.list(x)) {
    out <- list()
    for (i in seq_along(x)) {
      out <- c(out, extract_esets_recursive(x[[i]], max_depth = max_depth - 1))
    }
    return(out)
  }

  list()
}

read_rds_safe <- function(path) {
  obj <- tryCatch(readRDS(path), error = function(e) e)
  if (inherits(obj, "error")) {
    return(list(ok = FALSE, object = NULL, error = conditionMessage(obj)))
  }
  list(ok = TRUE, object = obj, error = NA_character_)
}

extract_eset_summary <- function(rds_path) {
  series_id <- detect_series_from_path(rds_path)

  empty <- list(
    series_id = series_id,
    rds_path = rds_path,
    rds_exists = file.exists(rds_path),
    rds_readable = FALSE,
    rds_error = NA_character_,
    n_esets = 0L,
    n_samples = NA_integer_,
    n_features = NA_integer_,
    platform = NA_character_,
    pheno = data.frame(),
    feature_ids = character(0),
    fdata = data.frame()
  )

  if (!file.exists(rds_path)) {
    empty$rds_error <- "rds_file_missing"
    return(empty)
  }

  rd <- read_rds_safe(rds_path)
  if (!rd$ok) {
    empty$rds_error <- rd$error
    return(empty)
  }

  empty$rds_readable <- TRUE

  if (!biobase_available) {
    empty$rds_error <- "Biobase_not_available_cannot_inspect_ExpressionSet"
    return(empty)
  }

  esets <- extract_esets_recursive(rd$object)

  empty$n_esets <- length(esets)

  if (length(esets) == 0) {
    empty$rds_error <- "no_ExpressionSet_found_in_RDS"
    return(empty)
  }

  eset_sizes <- vapply(esets, function(es) ncol(Biobase::exprs(es)), integer(1))
  es <- esets[[which.max(eset_sizes)]]

  expr <- tryCatch(Biobase::exprs(es), error = function(e) NULL)
  pheno <- tryCatch(Biobase::pData(es), error = function(e) data.frame())
  fdata <- tryCatch(Biobase::fData(es), error = function(e) data.frame())
  feature_ids <- tryCatch(Biobase::featureNames(es), error = function(e) character(0))

  platform <- NA_character_
  ann <- tryCatch(Biobase::annotation(es), error = function(e) NA_character_)
  if (!is.null(ann) && length(ann) > 0 && !is.na(ann[1]) && nzchar(ann[1])) {
    platform <- ann[1]
  }

  if (nrow(pheno) > 0) {
    if (!"geo_accession" %in% colnames(pheno)) {
      pheno$geo_accession <- rownames(pheno)
    }
  }

  empty$n_samples <- if (!is.null(expr)) ncol(expr) else nrow(pheno)
  empty$n_features <- if (!is.null(expr)) nrow(expr) else length(feature_ids)
  empty$platform <- platform
  empty$pheno <- pheno
  empty$feature_ids <- feature_ids
  empty$fdata <- fdata

  empty
}

make_text_blob <- function(dat) {
  if (nrow(dat) == 0 || ncol(dat) == 0) return(character(0))
  apply(dat, 1, function(z) {
    paste(clean_chr(z), collapse = " | ")
  })
}

infer_t2d_control_from_text <- function(text) {
  text_l <- tolower(clean_chr(text))

  out <- rep(NA_character_, length(text_l))

  t2d_regex <- paste(c(
    "type 2 diabetes",
    "type ii diabetes",
    "t2d",
    "t2dm",
    "diabetic",
    "diabetes mellitus type 2",
    "type 2 diabetic",
    "non insulin dependent"
  ), collapse = "|")

  control_regex <- paste(c(
    "control",
    "healthy",
    "normal",
    "non[-_ ]?diabetic",
    "nondiabetic",
    "non diabetic",
    "normoglycemic",
    "normoglycaemic"
  ), collapse = "|")

  has_t2d <- grepl(t2d_regex, text_l, perl = TRUE)
  has_control <- grepl(control_regex, text_l, perl = TRUE)

  out[has_t2d & !has_control] <- "T2D"
  out[has_control & !has_t2d] <- "control"

  out[has_t2d & has_control] <- "ambiguous"

  out
}

standardize_group_labels <- function(x) {
  x0 <- tolower(clean_chr(x))

  out <- rep(NA_character_, length(x0))

  t2d_regex <- paste(c(
    "t2d",
    "t2dm",
    "type 2",
    "type ii",
    "diabetic",
    "diabetes"
  ), collapse = "|")

  control_regex <- paste(c(
    "control",
    "healthy",
    "normal",
    "non[-_ ]?diabetic",
    "nondiabetic",
    "non diabetic",
    "normogly"
  ), collapse = "|")

  has_t2d <- grepl(t2d_regex, x0, perl = TRUE)
  has_control <- grepl(control_regex, x0, perl = TRUE)

  out[has_t2d & !has_control] <- "T2D"
  out[has_control & !has_t2d] <- "control"
  out[has_t2d & has_control] <- "ambiguous"

  out
}

get_group_def_for_series <- function(group_def, series_id) {
  if (nrow(group_def) == 0) return(data.frame())

  series_col <- find_series_col(group_def)
  if (is.na(series_col)) return(data.frame())

  sub <- group_def[toupper(clean_chr(group_def[[series_col]])) == toupper(series_id), , drop = FALSE]

  contrast_col <- find_first_col(sub, c("contrast", "contrast_id", "comparison", "comparison_id"))
  if (!is.na(contrast_col)) {
    sub2 <- sub[clean_chr(sub[[contrast_col]]) == contrast_of_interest, , drop = FALSE]
    if (nrow(sub2) > 0) sub <- sub2
  }

  include_col <- find_first_col(sub, c("include", "included", "use", "use_sample", "keep"))
  if (!is.na(include_col)) {
    inc <- tolower(clean_chr(sub[[include_col]]))
    sub <- sub[is.na(inc) | inc %in% c("true", "yes", "1", "include", "included", "keep"), , drop = FALSE]
  }

  sub
}

get_labels_from_group_def <- function(group_def_series, pheno) {
  out <- data.frame(
    sample_id = character(0),
    validation_group = character(0),
    label_source = character(0),
    stringsAsFactors = FALSE
  )

  if (nrow(group_def_series) == 0) return(out)

  sample_col <- find_first_col(group_def_series, c(
    "sample_id", "geo_accession", "GSM", "gsm", "sample", "Sample", "sample_accession"
  ))

  group_col <- find_first_col(group_def_series, c(
    "group", "group_label", "group_clean", "condition", "disease_status",
    "phenotype", "class", "case_control", "T2D_status"
  ))

  if (is.na(sample_col) || is.na(group_col)) return(out)

  sample_id <- clean_chr(group_def_series[[sample_col]])
  raw_group <- clean_chr(group_def_series[[group_col]])
  validation_group <- standardize_group_labels(raw_group)

  out <- data.frame(
    sample_id = sample_id,
    validation_group = validation_group,
    label_source = "metadata/GEO_group_definition_template.csv",
    stringsAsFactors = FALSE
  )

  out <- out[!is.na(out$sample_id), , drop = FALSE]
  out
}

get_labels_from_pheno <- function(pheno) {
  out <- data.frame(
    sample_id = character(0),
    validation_group = character(0),
    label_source = character(0),
    stringsAsFactors = FALSE
  )

  if (nrow(pheno) == 0) return(out)

  sample_id <- if ("geo_accession" %in% colnames(pheno)) {
    clean_chr(pheno$geo_accession)
  } else {
    clean_chr(rownames(pheno))
  }

  candidate_cols <- colnames(pheno)[
    grepl(
      "title|source|character|disease|status|group|phenotype|description|diagnosis",
      colnames(pheno),
      ignore.case = TRUE
    )
  ]

  if (length(candidate_cols) == 0) {
    text <- make_text_blob(pheno)
  } else {
    text <- make_text_blob(pheno[, candidate_cols, drop = FALSE])
  }

  validation_group <- infer_t2d_control_from_text(text)

  out <- data.frame(
    sample_id = sample_id,
    validation_group = validation_group,
    label_source = "inferred_from_GEO_pheno_text",
    stringsAsFactors = FALSE
  )

  out
}

detect_pheno_fields <- function(pheno) {
  field_defs <- list(
    HbA1c = "hba1c|a1c|glycat",
    glucose = "glucose|glycemia|glycaemia|glycemic|glycaemic|blood sugar|fasting plasma",
    BMI = "\\bbmi\\b|body mass index",
    age = "\\bage\\b|years old|year old",
    sex = "\\bsex\\b|gender|male|female",
    medication = "medication|drug|treatment|therapy|treated|untreated|metformin|insulin|statin|oral hypogly",
    metformin = "metformin|glucophage",
    sample_source = "source|tissue|cell|blood|serum|plasma|pbmc|monocyte|adipose|islet"
  )

  if (nrow(pheno) == 0) {
    return(data.frame(
      field_category = names(field_defs),
      matched_columns = NA_character_,
      matched_value_examples = NA_character_,
      stringsAsFactors = FALSE
    ))
  }

  rows <- lapply(names(field_defs), function(cat) {
    pattern <- field_defs[[cat]]

    col_hits <- colnames(pheno)[grepl(pattern, colnames(pheno), ignore.case = TRUE, perl = TRUE)]

    value_hits_cols <- character(0)
    examples <- character(0)

    for (cc in colnames(pheno)) {
      vals <- clean_chr(pheno[[cc]])
      vals <- vals[!is.na(vals)]
      if (length(vals) == 0) next

      hit <- grepl(pattern, vals, ignore.case = TRUE, perl = TRUE)
      if (any(hit)) {
        value_hits_cols <- c(value_hits_cols, cc)
        examples <- c(examples, head(vals[hit], 5))
      }
    }

    data.frame(
      field_category = cat,
      matched_columns = collapse_unique(c(col_hits, value_hits_cols), max_n = 20),
      matched_value_examples = collapse_unique(examples, max_n = 8),
      stringsAsFactors = FALSE
    )
  })

  do.call(rbind, rows)
}

extract_sample_source_preview <- function(pheno) {
  if (nrow(pheno) == 0) return(NA_character_)

  cols <- colnames(pheno)[grepl(
    "source|tissue|cell|blood|serum|plasma|pbmc|monocyte|adipose|islet|characteristics",
    colnames(pheno),
    ignore.case = TRUE
  )]

  if (length(cols) == 0) {
    cols <- colnames(pheno)[grepl("title|description", colnames(pheno), ignore.case = TRUE)]
  }

  if (length(cols) == 0) return(NA_character_)

  values <- unlist(pheno[, cols, drop = FALSE], use.names = FALSE)
  collapse_unique(values, max_n = 10)
}

overview_obj <- safe_read_csv("metadata/GEO_core_series_overview.csv", required = FALSE)
catalog_obj <- safe_read_csv("metadata/GEO_dataset_catalog_candidates_curated.csv", required = FALSE)
group_def_obj <- safe_read_csv("metadata/GEO_group_definition_template.csv", required = FALSE)

mapping_obj <- safe_read_csv(
  "metadata/annotation/miRNA_feature_to_mature_FINAL_by_series.csv",
  required = TRUE
)

mapping_qc_obj <- safe_read_csv(
  "metadata/annotation/miRNA_mapping_FINAL_QC_by_series.csv",
  required = FALSE
)

inclusion_obj <- safe_read_csv(
  "metadata/annotation/miRNA_cohort_core_inclusion_status.csv",
  required = FALSE
)

locked_panel_obj <- safe_read_csv(
  "results/tables/wetlab_design/downstream_assay_provisional_panel_LOCKED_v1.csv",
  required = TRUE
)

de_index_obj <- safe_read_csv(
  "metadata/GEO_DE_per_cohort_index.csv",
  required = FALSE
)

overview <- overview_obj$data
catalog <- catalog_obj$data
group_def <- group_def_obj$data
mapping <- mapping_obj$data
mapping_qc <- mapping_qc_obj$data
inclusion <- inclusion_obj$data
locked_panel <- locked_panel_obj$data
de_index <- de_index_obj$data

panel_col <- find_first_col(locked_panel, c(
  "mirna_mature_id", "miRNA", "miRNA_ID", "mirna", "candidate_miRNA"
))

if (is.na(panel_col)) {
  stop("Could not detect candidate miRNA column in locked panel file.")
}

locked_panel_miRNAs <- unique(clean_chr(locked_panel[[panel_col]]))
locked_panel_miRNAs <- locked_panel_miRNAs[!is.na(locked_panel_miRNAs)]

panel_missing <- setdiff(expected_panel, locked_panel_miRNAs)

if (length(panel_missing) > 0) {
  stop(
    "Locked panel does not contain all expected miRNAs. Missing: ",
    paste(panel_missing, collapse = "; ")
  )
}

mapping_series_col <- find_series_col(mapping)
mapping_feature_col <- find_first_col(mapping, c(
  "feature_id", "probe_id", "ID", "id", "feature", "probe", "platform_feature_id"
))
mapping_mature_col <- find_first_col(mapping, c(
  "mirna_mature_id", "mature_miRNA", "mature_id", "miRNA", "miRNA_ID", "mature_mirna"
))

if (is.na(mapping_series_col)) stop("Could not detect series column in miRNA mapping file.")
if (is.na(mapping_feature_col)) stop("Could not detect feature/probe column in miRNA mapping file.")
if (is.na(mapping_mature_col)) stop("Could not detect mature miRNA column in miRNA mapping file.")

mapping[[mapping_series_col]] <- toupper(clean_chr(mapping[[mapping_series_col]]))
mapping[[mapping_feature_col]] <- clean_chr(mapping[[mapping_feature_col]])
mapping[[mapping_mature_col]] <- clean_chr(mapping[[mapping_mature_col]])

series_from_mapping <- unique(mapping[[mapping_series_col]])
series_from_mapping <- series_from_mapping[!is.na(series_from_mapping)]

series_from_inclusion <- character(0)
if (nrow(inclusion) > 0) {
  sc <- find_series_col(inclusion)
  if (!is.na(sc)) {
    series_from_inclusion <- unique(toupper(clean_chr(inclusion[[sc]])))
    series_from_inclusion <- series_from_inclusion[!is.na(series_from_inclusion)]
  }
}

series_from_de_index <- character(0)
if (nrow(de_index) > 0) {
  sc <- find_series_col(de_index)
  data_type_col <- find_first_col(de_index, c("data_type", "omics_type", "assay_type", "modality"))
  status_col <- find_first_col(de_index, c("status", "de_status", "DE_status"))

  if (!is.na(sc)) {
    tmp <- de_index

    if (!is.na(data_type_col)) {
      tmp <- tmp[grepl("mir|miRNA|micro", tmp[[data_type_col]], ignore.case = TRUE), , drop = FALSE]
    }

    series_from_de_index <- unique(toupper(clean_chr(tmp[[sc]])))
    series_from_de_index <- series_from_de_index[!is.na(series_from_de_index)]
  }
}

raw_dir <- file.path(project_root, "data", "raw")
raw_rds_files <- list.files(raw_dir, pattern = "\\.rds$", full.names = TRUE, recursive = FALSE)
raw_series <- unique(vapply(raw_rds_files, detect_series_from_path, character(1)))
raw_series <- raw_series[!is.na(raw_series)]

series_universe <- unique(c(
  series_from_mapping,
  series_from_inclusion,
  series_from_de_index,
  discovery_core_series,
  sensitivity_series,
  known_excluded_no_clean_mature_mapping
))

series_universe <- series_universe[!is.na(series_universe)]
series_universe <- sort(series_universe)

coverage_rows <- list()
pheno_rows <- list()

for (series_id in series_universe) {

  rds_path <- file.path(raw_dir, paste0(series_id, "_GEO.rds"))
  if (!file.exists(rds_path)) {

    hits <- raw_rds_files[grepl(series_id, basename(raw_rds_files), ignore.case = TRUE)]
    if (length(hits) > 0) rds_path <- hits[1]
  }

  eset_sum <- extract_eset_summary(rds_path)
  pheno <- eset_sum$pheno

  map_series <- mapping[mapping[[mapping_series_col]] == series_id, , drop = FALSE]

  candidate_map <- map_series[
    map_series[[mapping_mature_col]] %in% expected_panel,
    ,
    drop = FALSE
  ]

  detected_candidates <- unique(candidate_map[[mapping_mature_col]])
  detected_candidates <- detected_candidates[!is.na(detected_candidates)]

  n_detected_candidates <- length(detected_candidates)

  features_present_in_raw <- NA
  n_candidate_features_present_in_raw <- NA_integer_

  if (length(eset_sum$feature_ids) > 0 && nrow(candidate_map) > 0) {
    candidate_features <- unique(clean_chr(candidate_map[[mapping_feature_col]]))
    candidate_features <- candidate_features[!is.na(candidate_features)]
    present <- candidate_features %in% clean_chr(eset_sum$feature_ids)
    features_present_in_raw <- all(present)
    n_candidate_features_present_in_raw <- sum(present)
  }

  is_discovery_core <- series_id %in% discovery_core_series
  is_sensitivity <- series_id %in% sensitivity_series
  is_known_excluded <- series_id %in% known_excluded_no_clean_mature_mapping

  inclusion_status <- NA_character_
  if (nrow(inclusion) > 0) {
    sc <- find_series_col(inclusion)
    status_col <- find_first_col(inclusion, c(
      "final_inclusion_status", "inclusion_status", "status", "include_as", "analysis_role"
    ))
    if (!is.na(sc) && !is.na(status_col)) {
      hit <- inclusion[toupper(clean_chr(inclusion[[sc]])) == series_id, , drop = FALSE]
      if (nrow(hit) > 0) {
        inclusion_status <- collapse_unique(hit[[status_col]], max_n = 5)
      }
    }
  }

  platform <- eset_sum$platform

  if (is.na(platform) && nrow(mapping_qc) > 0) {
    sc <- find_series_col(mapping_qc)
    pc <- find_platform_col(mapping_qc)
    if (!is.na(sc) && !is.na(pc)) {
      hit <- mapping_qc[toupper(clean_chr(mapping_qc[[sc]])) == series_id, , drop = FALSE]
      if (nrow(hit) > 0) platform <- collapse_unique(hit[[pc]], max_n = 3)
    }
  }

  sample_source_preview <- extract_sample_source_preview(pheno)

  group_def_series <- get_group_def_for_series(group_def, series_id)
  labels_group_def <- get_labels_from_group_def(group_def_series, pheno)
  labels_pheno <- get_labels_from_pheno(pheno)

  labels_final <- labels_group_def
  label_source <- "group_definition_template"

  valid_labels_group_def <- labels_group_def[
    labels_group_def$validation_group %in% c("T2D", "control"),
    ,
    drop = FALSE
  ]

  if (nrow(valid_labels_group_def) == 0) {
    labels_final <- labels_pheno
    label_source <- "pheno_text_inference"
  }

  valid_labels <- labels_final[
    labels_final$validation_group %in% c("T2D", "control"),
    ,
    drop = FALSE
  ]

  n_T2D <- sum(valid_labels$validation_group == "T2D", na.rm = TRUE)
  n_control <- sum(valid_labels$validation_group == "control", na.rm = TRUE)
  n_labeled <- nrow(valid_labels)

  label_status <- "no_usable_T2D_control_labels"
  if (n_T2D > 0 && n_control > 0) {
    label_status <- "usable_T2D_control_labels"
  } else if (n_T2D > 0 && n_control == 0) {
    label_status <- "T2D_only_no_control"
  } else if (n_T2D == 0 && n_control > 0) {
    label_status <- "control_only_no_T2D"
  }

  pheno_field_df <- detect_pheno_fields(pheno)
  pheno_field_df$series_id <- series_id
  pheno_field_df$n_samples <- eset_sum$n_samples
  pheno_field_df$platform <- platform
  pheno_field_df$sample_source_preview <- sample_source_preview

  pheno_rows[[series_id]] <- pheno_field_df[, c(
    "series_id",
    "platform",
    "n_samples",
    "sample_source_preview",
    "field_category",
    "matched_columns",
    "matched_value_examples"
  ), drop = FALSE]

  has_candidate_coverage_for_validation <- n_detected_candidates >= 2
  has_usable_labels <- n_T2D > 0 && n_control > 0

  candidate_for_external_validation <- FALSE
  candidate_for_LOCO_validation <- FALSE
  candidate_for_sensitivity_validation <- FALSE

  reason <- character(0)

  if (is_discovery_core) {
    candidate_for_LOCO_validation <- has_candidate_coverage_for_validation && has_usable_labels
    reason <- c(reason, "discovery_core_not_external")
  } else if (is_sensitivity) {
    candidate_for_sensitivity_validation <- has_candidate_coverage_for_validation && has_usable_labels
    reason <- c(reason, "sensitivity_only_dataset")
  } else if (is_known_excluded) {
    reason <- c(reason, "excluded_no_clean_mature_mapping")
  } else {
    candidate_for_external_validation <- has_candidate_coverage_for_validation && has_usable_labels
    reason <- c(reason, "not_discovery_or_sensitivity")
  }

  if (!has_candidate_coverage_for_validation) {
    reason <- c(
      reason,
      paste0("candidate_coverage_insufficient_n_detected_", n_detected_candidates)
    )
  }

  if (!has_usable_labels) {
    reason <- c(reason, paste0("label_status_", label_status))
  }

  if (!eset_sum$rds_readable) {
    reason <- c(reason, paste0("raw_RDS_not_readable_", eset_sum$rds_error))
  }

  if (is.na(platform)) {
    reason <- c(reason, "platform_unknown")
  }

  coverage_rows[[series_id]] <- data.frame(
    series_id = series_id,
    platform = platform,
    sample_source = sample_source_preview,
    n_samples = eset_sum$n_samples,
    n_features = eset_sum$n_features,
    n_esets_in_RDS = eset_sum$n_esets,
    raw_RDS_exists = eset_sum$rds_exists,
    raw_RDS_readable = eset_sum$rds_readable,
    raw_RDS_error = eset_sum$rds_error,

    is_discovery_core = is_discovery_core,
    is_sensitivity = is_sensitivity,
    is_known_excluded_no_clean_mature_mapping = is_known_excluded,
    inclusion_status = inclusion_status,

    candidate_miRNAs_detected = collapse_unique(detected_candidates, max_n = 10),
    n_candidate_miRNAs_detected = n_detected_candidates,
    missing_candidate_miRNAs = paste(setdiff(expected_panel, detected_candidates), collapse = "; "),
    n_mapping_rows_for_series = nrow(map_series),
    n_candidate_mapping_rows = nrow(candidate_map),
    candidate_features_present_in_raw = features_present_in_raw,
    n_candidate_features_present_in_raw = n_candidate_features_present_in_raw,

    n_labeled_samples = n_labeled,
    n_T2D = n_T2D,
    n_control = n_control,
    label_status = label_status,
    label_source = label_source,

    has_HbA1c_field = any(!is.na(pheno_field_df$matched_columns[pheno_field_df$field_category == "HbA1c"])),
    has_glucose_field = any(!is.na(pheno_field_df$matched_columns[pheno_field_df$field_category == "glucose"])),
    has_BMI_field = any(!is.na(pheno_field_df$matched_columns[pheno_field_df$field_category == "BMI"])),
    has_age_field = any(!is.na(pheno_field_df$matched_columns[pheno_field_df$field_category == "age"])),
    has_sex_field = any(!is.na(pheno_field_df$matched_columns[pheno_field_df$field_category == "sex"])),
    has_medication_field = any(!is.na(pheno_field_df$matched_columns[pheno_field_df$field_category == "medication"])),
    has_metformin_field = any(!is.na(pheno_field_df$matched_columns[pheno_field_df$field_category == "metformin"])),

    candidate_for_external_validation = candidate_for_external_validation,
    candidate_for_LOCO_validation = candidate_for_LOCO_validation,
    candidate_for_sensitivity_validation = candidate_for_sensitivity_validation,
    reason = paste(unique(reason), collapse = "; "),

    stringsAsFactors = FALSE
  )
}

coverage_audit <- do.call(rbind, coverage_rows)
pheno_field_audit <- do.call(rbind, pheno_rows)

validation_cohort_table <- coverage_audit[, c(
  "series_id",
  "platform",
  "sample_source",
  "n_samples",
  "n_T2D",
  "n_control",
  "candidate_miRNAs_detected",
  "n_candidate_miRNAs_detected",
  "is_discovery_core",
  "is_sensitivity",
  "is_known_excluded_no_clean_mature_mapping",
  "candidate_for_external_validation",
  "candidate_for_LOCO_validation",
  "candidate_for_sensitivity_validation",
  "reason"
), drop = FALSE]

external_ready <- coverage_audit[
  coverage_audit$candidate_for_external_validation == TRUE,
  ,
  drop = FALSE
]

loco_ready <- coverage_audit[
  coverage_audit$candidate_for_LOCO_validation == TRUE,
  ,
  drop = FALSE
]

sensitivity_ready <- coverage_audit[
  coverage_audit$candidate_for_sensitivity_validation == TRUE,
  ,
  drop = FALSE
]

n_external_ready <- nrow(external_ready)
n_loco_ready <- nrow(loco_ready)
n_sensitivity_ready <- nrow(sensitivity_ready)

status_reason <- character(0)

if (n_external_ready >= 1) {
  status_reason <- c(
    status_reason,
    paste0("external_validation_ready_series: ", paste(external_ready$series_id, collapse = "; "))
  )
} else if (n_sensitivity_ready >= 1 || n_loco_ready >= 2) {

  if (n_sensitivity_ready >= 1) {
    status_reason <- c(
      status_reason,
      paste0("sensitivity_validation_ready_series: ", paste(sensitivity_ready$series_id, collapse = "; "))
    )
  }

  if (n_loco_ready >= 2) {
    status_reason <- c(
      status_reason,
      paste0("LOCO_ready_discovery_series: ", paste(loco_ready$series_id, collapse = "; "))
    )
  }
} else {
  status_reason <- c(
    status_reason,
    "no_independent_or_sensitivity_or_LOCO_validation_dataset_with_at_least_two_candidate_miRNAs_and_usable_T2D_control_labels"
  )
}

qc <- data.frame(
  audit_version = "v1",
  timestamp = as.character(Sys.time()),
  project_root = project_root,
  Biobase_available = biobase_available,

  n_series_audited = nrow(coverage_audit),
  n_discovery_core_series = sum(coverage_audit$is_discovery_core, na.rm = TRUE),
  n_sensitivity_series = sum(coverage_audit$is_sensitivity, na.rm = TRUE),
  n_known_excluded_no_clean_mature_mapping = sum(coverage_audit$is_known_excluded_no_clean_mature_mapping, na.rm = TRUE),

  n_series_with_raw_RDS_readable = sum(coverage_audit$raw_RDS_readable, na.rm = TRUE),
  n_series_with_usable_T2D_control_labels = sum(coverage_audit$label_status == "usable_T2D_control_labels", na.rm = TRUE),
  n_series_with_at_least_2_candidate_miRNAs = sum(coverage_audit$n_candidate_miRNAs_detected >= 2, na.rm = TRUE),
  n_series_with_all_3_candidate_miRNAs = sum(coverage_audit$n_candidate_miRNAs_detected >= 3, na.rm = TRUE),

  n_external_validation_ready = n_external_ready,
  external_validation_ready_series = paste(external_ready$series_id, collapse = "; "),

  n_LOCO_validation_ready = n_loco_ready,
  LOCO_validation_ready_series = paste(loco_ready$series_id, collapse = "; "),

  n_sensitivity_validation_ready = n_sensitivity_ready,
  sensitivity_validation_ready_series = paste(sensitivity_ready$series_id, collapse = "; "),

  n_series_with_HbA1c_field = sum(coverage_audit$has_HbA1c_field, na.rm = TRUE),
  n_series_with_glucose_field = sum(coverage_audit$has_glucose_field, na.rm = TRUE),
  n_series_with_BMI_field = sum(coverage_audit$has_BMI_field, na.rm = TRUE),
  n_series_with_medication_field = sum(coverage_audit$has_medication_field, na.rm = TRUE),
  n_series_with_metformin_field = sum(coverage_audit$has_metformin_field, na.rm = TRUE),

  status = status,
  status_reason = paste(unique(status_reason), collapse = "; "),

  stringsAsFactors = FALSE
)

validation_cohort_out <- file.path(
  metadata_dir,
  "T2D_validation_miRNA_cohorts_v1.csv"
)

coverage_out <- file.path(
  validation_dir,
  "validation_candidate_coverage_audit_v1.csv"
)

pheno_out <- file.path(
  validation_dir,
  "validation_cohort_pheno_field_audit_v1.csv"
)

qc_out <- file.path(
  validation_dir,
  "validation_audit_QC_v1.csv"
)

utils::write.csv(validation_cohort_table, validation_cohort_out, row.names = FALSE)
utils::write.csv(coverage_audit, coverage_out, row.names = FALSE)
utils::write.csv(pheno_field_audit, pheno_out, row.names = FALSE)
utils::write.csv(qc, qc_out, row.names = FALSE)
