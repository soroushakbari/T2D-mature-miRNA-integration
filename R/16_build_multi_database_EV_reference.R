options(stringsAsFactors = FALSE)

if (!requireNamespace("here", quietly = TRUE)) {
  stop("Package 'here' is required. Install it first: install.packages('here')")
}

readxl_available <- requireNamespace("readxl", quietly = TRUE)

project_root <- here::here()

integration_dir <- file.path(project_root, "results", "tables", "integration")
log_dir <- file.path(project_root, "logs")

dir.create(integration_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(log_dir, "build_multi_database_EV_reference_v1.txt")

sink(log_file, split = TRUE)
on.exit({
  sink()
}, add = TRUE)

expected_panel <- c(
  "hsa-miR-1271-5p",
  "hsa-let-7e-5p",
  "hsa-miR-146b-3p"
)

major_database_types <- c(
  "ExoCarta",
  "Vesiclepedia",
  "EVmiRNA",
  "EVAtlas"
)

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

safe_num <- function(x) {
  suppressWarnings(as.numeric(x))
}

normalize_mirna_id <- function(x) {
  x <- clean_chr(x)
  x <- gsub("_", "-", x)
  x <- gsub("\\s+", "", x)

  x <- gsub("^HSA-", "hsa-", x, ignore.case = TRUE)
  x <- gsub("^hsa-mir-", "hsa-miR-", x, ignore.case = TRUE)
  x <- gsub("^hsa-miR-", "hsa-miR-", x, ignore.case = TRUE)
  x <- gsub("^hsa-let-", "hsa-let-", x, ignore.case = TRUE)

  x
}

arm_agnostic_id <- function(x) {
  x <- normalize_mirna_id(x)
  sub("-[35]p$", "", x, ignore.case = TRUE)
}

extract_mirna_like_values <- function(dat, preferred_cols = character(0)) {
  if (nrow(dat) == 0 || ncol(dat) == 0) return(data.frame())

  candidate_cols_by_name <- colnames(dat)[
    grepl(
      "mir|mirna|micro.?rna|mature|accession|gene.?symbol|name|id",
      colnames(dat),
      ignore.case = TRUE
    )
  ]

  cols <- unique(c(preferred_cols, candidate_cols_by_name))
  cols <- cols[cols %in% colnames(dat)]

  if (length(cols) == 0) cols <- colnames(dat)

  rows <- list()
  k <- 1L

  for (cc in cols) {
    vals <- clean_chr(dat[[cc]])
    vals <- vals[!is.na(vals)]

    if (length(vals) == 0) next

    hit <- grepl(
      "hsa-(miR|mir|let)-[A-Za-z0-9]+[A-Za-z0-9.-]*(-[35]p)?",
      vals,
      ignore.case = TRUE,
      perl = TRUE
    )

    if (!any(hit)) next

    hit_vals <- vals[hit]

    rows[[k]] <- data.frame(
      source_column = cc,
      raw_mirna_value = hit_vals,
      mirna_id = normalize_mirna_id(hit_vals),
      mirna_arm_agnostic_id = arm_agnostic_id(hit_vals),
      stringsAsFactors = FALSE
    )

    k <- k + 1L
  }

  if (length(rows) == 0) return(data.frame())

  out <- do.call(rbind, rows)
  out <- out[!is.na(out$mirna_id), , drop = FALSE]
  unique(out)
}

guess_delimiter <- function(path) {
  lines <- tryCatch(readLines(path, n = 5, warn = FALSE), error = function(e) character(0))
  if (length(lines) == 0) return(",")

  tab_count <- sum(vapply(gregexpr("\t", lines, fixed = TRUE), function(z) sum(z > 0), integer(1)))
  comma_count <- sum(vapply(gregexpr(",", lines, fixed = TRUE), function(z) sum(z > 0), integer(1)))
  semi_count <- sum(vapply(gregexpr(";", lines, fixed = TRUE), function(z) sum(z > 0), integer(1)))

  if (tab_count >= comma_count && tab_count >= semi_count && tab_count > 0) return("\t")
  if (semi_count > comma_count && semi_count > 0) return(";")
  return(",")
}

read_table_flexible <- function(path) {
  ext <- tolower(tools::file_ext(path))

  out <- list(
    readable = FALSE,
    data = data.frame(),
    error = NA_character_,
    reader = NA_character_
  )

  if (!file.exists(path)) {
    out$error <- "file_missing"
    return(out)
  }

  if (ext %in% c("csv", "txt", "tsv", "tab")) {
    sep <- if (ext %in% c("tsv", "tab")) "\t" else guess_delimiter(path)

    dat <- tryCatch(
      utils::read.table(
        path,
        sep = sep,
        header = TRUE,
        quote = "\"",
        comment.char = "",
        fill = TRUE,
        check.names = FALSE,
        stringsAsFactors = FALSE,
        fileEncoding = "UTF-8-BOM"
      ),
      error = function(e) e
    )

    if (inherits(dat, "error")) {
      out$error <- conditionMessage(dat)
      return(out)
    }

    out$readable <- TRUE
    out$data <- dat
    out$reader <- paste0("read.table_header_sep_", ifelse(sep == "\t", "tab", sep))
    return(out)
  }

  if (ext %in% c("xlsx", "xls")) {
    if (!readxl_available) {
      out$error <- "readxl_not_available_for_excel_file"
      return(out)
    }

    dat <- tryCatch(
      as.data.frame(readxl::read_excel(path, sheet = 1)),
      error = function(e) e
    )

    if (inherits(dat, "error")) {
      out$error <- conditionMessage(dat)
      return(out)
    }

    out$readable <- TRUE
    out$data <- dat
    out$reader <- "readxl_sheet_1"
    return(out)
  }

  if (ext == "rds") {
    obj <- tryCatch(readRDS(path), error = function(e) e)

    if (inherits(obj, "error")) {
      out$error <- conditionMessage(obj)
      return(out)
    }

    if (is.data.frame(obj)) {
      out$readable <- TRUE
      out$data <- obj
      out$reader <- "readRDS_data.frame"
      return(out)
    }

    if (is.list(obj)) {
      dfs <- obj[vapply(obj, is.data.frame, logical(1))]
      if (length(dfs) > 0) {
        sizes <- vapply(dfs, nrow, integer(1))
        out$readable <- TRUE
        out$data <- dfs[[which.max(sizes)]]
        out$reader <- "readRDS_largest_data.frame_in_list"
        return(out)
      }
    }

    out$error <- "RDS_readable_but_no_data_frame_found"
    return(out)
  }

  out$error <- paste0("unsupported_extension_", ext)
  out
}

source_class_from_inventory_row <- function(resource_type, rel_path) {
  rel_path_l <- tolower(rel_path)

  if (resource_type %in% major_database_types && grepl("^metadata/external/", rel_path_l)) {
    return("primary_external_database_raw")
  }

  if (resource_type %in% major_database_types && grepl("^results/tables/integration/", rel_path_l)) {
    return("derived_or_previous_project_EV_database_file")
  }

  if (resource_type == "Local_EV_evidence") {
    return("local_candidate_EV_evidence")
  }

  return("previous_project_or_candidate_file_not_independent_EV_database")
}

choose_mirna_column_priority <- function(dat, resource_type) {
  cols <- colnames(dat)

  if (resource_type == "ExoCarta") {
    preferred <- cols[grepl("^MIRNA ID$|miRNA ID|mirna_id|mirna id|mature", cols, ignore.case = TRUE)]
    if (length(preferred) > 0) return(preferred)
  }

  preferred <- cols[grepl("mir|mirna|micro.?rna|mature|id", cols, ignore.case = TRUE)]
  preferred
}

make_context_examples <- function(dat, row_idx, max_cols = 8) {
  if (length(row_idx) == 0 || nrow(dat) == 0) return(NA_character_)

  cols <- colnames(dat)
  cols <- cols[seq_len(min(length(cols), max_cols))]

  examples <- character(0)

  for (ii in head(row_idx, 5)) {
    vals <- paste(cols, clean_chr(dat[ii, cols, drop = TRUE]), sep = "=")
    examples <- c(examples, paste(vals, collapse = " | "))
  }

  collapse_unique(examples, max_n = 5)
}

inventory_path <- file.path(
  integration_dir,
  "EV_database_resource_inventory_v1.csv"
)

coverage_path <- file.path(
  integration_dir,
  "EV_database_candidate_coverage_probe_v1.csv"
)

audit_qc_path <- file.path(
  integration_dir,
  "EV_database_resource_audit_QC_v1.csv"
)

if (!file.exists(inventory_path)) {
  stop("Missing Step 3A inventory: results/tables/integration/EV_database_resource_inventory_v1.csv")
}

if (!file.exists(audit_qc_path)) {
  stop("Missing Step 3A QC: results/tables/integration/EV_database_resource_audit_QC_v1.csv")
}

inventory <- utils::read.csv(
  inventory_path,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  fileEncoding = "UTF-8-BOM"
)

coverage_probe <- if (file.exists(coverage_path)) {
  utils::read.csv(
    coverage_path,
    check.names = FALSE,
    stringsAsFactors = FALSE,
    fileEncoding = "UTF-8-BOM"
  )
} else {
  data.frame()
}

audit_qc <- utils::read.csv(
  audit_qc_path,
  check.names = FALSE,
  stringsAsFactors = FALSE,
  fileEncoding = "UTF-8-BOM"
)

if ("status" %in% colnames(audit_qc)) {
}
if ("status_reason" %in% colnames(audit_qc)) {
}

required_inventory_cols <- c(
  "resource_id",
  "resource_type_guess",
  "rel_path",
  "readable",
  "miRNA_signal_detected"
)

missing_inventory_cols <- setdiff(required_inventory_cols, colnames(inventory))

if (length(missing_inventory_cols) > 0) {
  stop(
    "EV inventory missing required columns: ",
    paste(missing_inventory_cols, collapse = "; ")
  )
}

inventory$source_class <- mapply(
  source_class_from_inventory_row,
  inventory$resource_type_guess,
  inventory$rel_path
)

inventory$eligible_for_reference_build <- inventory$readable == TRUE &
  inventory$miRNA_signal_detected == TRUE &
  inventory$resource_type_guess %in% major_database_types &
  inventory$source_class %in% c(
    "primary_external_database_raw",
    "derived_or_previous_project_EV_database_file"
  )

primary_raw <- inventory[
  inventory$eligible_for_reference_build == TRUE &
    inventory$source_class == "primary_external_database_raw",
  ,
  drop = FALSE
]

derived_db <- inventory[
  inventory$eligible_for_reference_build == TRUE &
    inventory$source_class == "derived_or_previous_project_EV_database_file",
  ,
  drop = FALSE
]

selected_resources <- primary_raw

if (nrow(selected_resources) == 0 && nrow(derived_db) > 0) {
  selected_resources <- derived_db
}

if (nrow(selected_resources) == 0) {
  stop(
    "No eligible external EV database resource found. ",
    "Do not build EV reference from old candidate/priority files."
  )
}

reference_rows <- list()
resource_qc_rows <- list()

for (i in seq_len(nrow(selected_resources))) {
  res <- selected_resources[i, , drop = FALSE]

  abs_path <- file.path(project_root, res$rel_path)
  resource_id <- res$resource_id
  resource_type <- res$resource_type_guess
  source_class <- res$source_class

  read_obj <- read_table_flexible(abs_path)

  if (!read_obj$readable) {
    resource_qc_rows[[resource_id]] <- data.frame(
      resource_id = resource_id,
      resource_type = resource_type,
      source_class = source_class,
      rel_path = res$rel_path,
      readable = FALSE,
      read_error = read_obj$error,
      n_raw_rows = NA_integer_,
      n_raw_cols = NA_integer_,
      n_mirna_rows_extracted = 0L,
      n_unique_miRNAs = 0L,
      stringsAsFactors = FALSE
    )
    next
  }

  dat <- read_obj$data
  preferred_cols <- choose_mirna_column_priority(dat, resource_type)

  mirna_values <- extract_mirna_like_values(dat, preferred_cols = preferred_cols)

  if (nrow(mirna_values) == 0) {
    resource_qc_rows[[resource_id]] <- data.frame(
      resource_id = resource_id,
      resource_type = resource_type,
      source_class = source_class,
      rel_path = res$rel_path,
      readable = TRUE,
      read_error = NA_character_,
      n_raw_rows = nrow(dat),
      n_raw_cols = ncol(dat),
      n_mirna_rows_extracted = 0L,
      n_unique_miRNAs = 0L,
      stringsAsFactors = FALSE
    )
    next
  }

  unique_miRNAs <- unique(mirna_values$mirna_id)

  ref_one <- lapply(unique_miRNAs, function(mm) {
    sub <- mirna_values[mirna_values$mirna_id == mm, , drop = FALSE]

    row_hits <- integer(0)
    for (cc in unique(sub$source_column)) {
      if (!cc %in% colnames(dat)) next
      vals <- normalize_mirna_id(dat[[cc]])
      row_hits <- unique(c(row_hits, which(vals == mm)))
    }

    context_examples <- make_context_examples(dat, row_hits, max_cols = 8)

    data.frame(
      resource_id = resource_id,
      resource_type = resource_type,
      source_class = source_class,
      rel_path = res$rel_path,
      mirna_id = mm,
      mirna_arm_agnostic_id = arm_agnostic_id(mm),
      n_records_in_resource = length(row_hits),
      source_columns = collapse_unique(sub$source_column, max_n = 10),
      raw_mirna_values = collapse_unique(sub$raw_mirna_value, max_n = 10),
      context_examples = context_examples,
      is_major_external_database = resource_type %in% major_database_types,
      is_primary_raw_external_database = source_class == "primary_external_database_raw",
      stringsAsFactors = FALSE
    )
  })

  ref_one <- do.call(rbind, ref_one)

  reference_rows[[resource_id]] <- ref_one

  resource_qc_rows[[resource_id]] <- data.frame(
    resource_id = resource_id,
    resource_type = resource_type,
    source_class = source_class,
    rel_path = res$rel_path,
    readable = TRUE,
    read_error = NA_character_,
    n_raw_rows = nrow(dat),
    n_raw_cols = ncol(dat),
    n_mirna_rows_extracted = nrow(mirna_values),
    n_unique_miRNAs = length(unique_miRNAs),
    stringsAsFactors = FALSE
  )
}

if (length(reference_rows) == 0) {
  ev_reference <- data.frame()
} else {
  ev_reference_raw <- do.call(rbind, reference_rows)

  all_miRNAs <- sort(unique(ev_reference_raw$mirna_id))

  ev_reference <- do.call(rbind, lapply(all_miRNAs, function(mm) {
    sub <- ev_reference_raw[ev_reference_raw$mirna_id == mm, , drop = FALSE]

    external_db_types <- unique(sub$resource_type[sub$is_major_external_database])
    external_db_types <- external_db_types[!is.na(external_db_types)]

    primary_db_types <- unique(sub$resource_type[sub$is_primary_raw_external_database])
    primary_db_types <- primary_db_types[!is.na(primary_db_types)]

    data.frame(
      mirna_id = mm,
      mirna_arm_agnostic_id = arm_agnostic_id(mm),
      n_supporting_resources = length(unique(sub$resource_id)),
      n_supporting_major_database_types = length(unique(external_db_types)),
      supporting_major_database_types = paste(sort(unique(external_db_types)), collapse = "; "),
      n_supporting_primary_raw_database_types = length(unique(primary_db_types)),
      supporting_primary_raw_database_types = paste(sort(unique(primary_db_types)), collapse = "; "),
      total_records_across_resources = sum(sub$n_records_in_resource, na.rm = TRUE),
      resource_ids = paste(sort(unique(sub$resource_id)), collapse = "; "),
      source_paths = paste(sort(unique(sub$rel_path)), collapse = "; "),
      source_columns = collapse_unique(sub$source_columns, max_n = 20),
      raw_mirna_values = collapse_unique(sub$raw_mirna_values, max_n = 20),
      context_examples = collapse_unique(sub$context_examples, max_n = 8),
      evidence_scope = ifelse(
        length(unique(external_db_types)) >= 2,
        "multi_major_EV_database_support",
        ifelse(
          "ExoCarta" %in% external_db_types,
          "ExoCarta_only_major_EV_database_support",
          "single_or_nonmajor_EV_resource_support"
        )
      ),
      claim_guardrail = ifelse(
        length(unique(external_db_types)) >= 2,
        "Can be described as multi-database EV-reported, not MSC-EV validated.",
        "Can be described only as ExoCarta-supported or EV-compatible; do NOT call multi-database validated."
      ),
      stringsAsFactors = FALSE
    )
  }))
}

resource_build_qc <- if (length(resource_qc_rows) > 0) {
  do.call(rbind, resource_qc_rows)
} else {
  data.frame()
}

candidate_coverage <- lapply(expected_panel, function(candidate) {
  candidate_norm <- normalize_mirna_id(candidate)
  candidate_armfree <- arm_agnostic_id(candidate)

  exact <- ev_reference[
    ev_reference$mirna_id == candidate_norm,
    ,
    drop = FALSE
  ]

  arm <- ev_reference[
    ev_reference$mirna_arm_agnostic_id == candidate_armfree,
    ,
    drop = FALSE
  ]

  exact_detected <- nrow(exact) > 0
  arm_detected <- nrow(arm) > 0

  supporting_major_exact <- if (exact_detected) {
    collapse_unique(exact$supporting_major_database_types, max_n = 10)
  } else {
    NA_character_
  }

  supporting_major_arm <- if (arm_detected) {
    collapse_unique(arm$supporting_major_database_types, max_n = 10)
  } else {
    NA_character_
  }

  local_exact_detected <- FALSE
  local_resource_ids <- NA_character_

  if (nrow(coverage_probe) > 0 &&
      all(c("resource_type_guess", "candidate_miRNA", "exact_detected", "resource_id") %in% colnames(coverage_probe))) {
    loc <- coverage_probe[
      coverage_probe$resource_type_guess == "Local_EV_evidence" &
        normalize_mirna_id(coverage_probe$candidate_miRNA) == candidate_norm &
        coverage_probe$exact_detected == TRUE,
      ,
      drop = FALSE
    ]

    local_exact_detected <- nrow(loc) > 0
    local_resource_ids <- collapse_unique(loc$resource_id, max_n = 10)
  }

  evidence_label <- "no_EV_reference_support_detected"
  if (exact_detected) {
    if (grepl(";", supporting_major_exact, fixed = TRUE)) {
      evidence_label <- "multi_major_EV_database_exact_support"
    } else if (!is.na(supporting_major_exact) && nzchar(supporting_major_exact)) {
      evidence_label <- paste0(supporting_major_exact, "_exact_support")
    }
  } else if (arm_detected) {
    evidence_label <- "arm_agnostic_EV_database_support_only"
  }

  if (local_exact_detected && exact_detected) {
    evidence_label <- paste0(evidence_label, "_plus_local_EV_evidence")
  } else if (local_exact_detected && !exact_detected) {
    evidence_label <- "local_EV_evidence_only"
  }

  data.frame(
    candidate_miRNA = candidate_norm,
    exact_detected_in_EV_reference = exact_detected,
    arm_agnostic_detected_in_EV_reference = arm_detected,
    exact_supporting_major_database_types = supporting_major_exact,
    arm_agnostic_supporting_major_database_types = supporting_major_arm,
    exact_total_records_across_resources = ifelse(
      exact_detected,
      sum(exact$total_records_across_resources, na.rm = TRUE),
      0
    ),
    arm_agnostic_matching_miRNAs = ifelse(
      arm_detected,
      collapse_unique(arm$mirna_id, max_n = 10),
      NA_character_
    ),
    local_EV_evidence_exact_detected = local_exact_detected,
    local_EV_evidence_resource_ids = local_resource_ids,
    evidence_label = evidence_label,
    claim_guardrail = ifelse(
      exact_detected && !grepl("multi_major_EV_database", evidence_label),
      "EV-compatible / ExoCarta-supported only; do NOT claim multi-database EV validation or MSC-EV validation.",
      ifelse(
        grepl("multi_major_EV_database", evidence_label),
        "Multi-database EV-reported, but still not MSC-EV validated.",
        "No robust EV reference support; use only if other evidence layers justify."
      )
    ),
    stringsAsFactors = FALSE
  )
})

candidate_coverage <- do.call(rbind, candidate_coverage)

major_database_types_ready <- unique(ev_reference$supporting_primary_raw_database_types)
major_database_types_ready <- unlist(strsplit(paste(major_database_types_ready, collapse = "; "), ";", fixed = TRUE))
major_database_types_ready <- trimws(major_database_types_ready)
major_database_types_ready <- unique(major_database_types_ready[!is.na(major_database_types_ready) & nzchar(major_database_types_ready)])

n_major_database_types_ready <- length(major_database_types_ready)

n_candidates_exact <- sum(candidate_coverage$exact_detected_in_EV_reference, na.rm = TRUE)
n_candidates_local <- sum(candidate_coverage$local_EV_evidence_exact_detected, na.rm = TRUE)

status_reason <- character(0)

if (n_major_database_types_ready >= 2 && n_candidates_exact == length(expected_panel)) {
  status_reason <- c(
    status_reason,
    "multiple_major_external_EV_database_types_available",
    "all_panel_candidates_have_exact_EV_reference_support"
  )
} else if (n_major_database_types_ready == 1 &&
           "ExoCarta" %in% major_database_types_ready &&
           n_candidates_exact == length(expected_panel)) {
  status_reason <- c(
    status_reason,
    "only_ExoCarta_major_external_EV_database_available",
    "all_panel_candidates_have_exact_ExoCarta_support",
    "must_report_as_ExoCarta_supported_not_multi_database_validated"
  )
} else if (n_candidates_exact >= 1) {
  status_reason <- c(
    status_reason,
    paste0("only_", n_candidates_exact, "_panel_candidates_have_exact_EV_reference_support")
  )
} else if (n_candidates_local >= 1) {
  status <- "conditional_support_LOCAL_EV_EVIDENCE_ONLY"
  status_reason <- c(
    status_reason,
    "no_external_EV_reference_support_but_local_EV_evidence_exists"
  )
} else {
  status_reason <- c(
    status_reason,
    "no_candidate_panel_support_in_available_EV_reference"
  )
}

qc <- data.frame(
  audit_version = "v1",
  timestamp = as.character(Sys.time()),
  project_root = project_root,

  n_selected_resources = nrow(selected_resources),
  selected_resource_ids = paste(selected_resources$resource_id, collapse = "; "),
  selected_resource_types = paste(unique(selected_resources$resource_type_guess), collapse = "; "),
  selected_source_classes = paste(unique(selected_resources$source_class), collapse = "; "),

  n_resource_build_qc_rows = nrow(resource_build_qc),
  n_reference_miRNAs = nrow(ev_reference),
  n_major_external_EV_database_types_ready = n_major_database_types_ready,
  major_external_EV_database_types_ready = paste(major_database_types_ready, collapse = "; "),

  ExoCarta_in_reference = "ExoCarta" %in% major_database_types_ready,
  Vesiclepedia_in_reference = "Vesiclepedia" %in% major_database_types_ready,
  EVmiRNA_in_reference = "EVmiRNA" %in% major_database_types_ready,
  EVAtlas_in_reference = "EVAtlas" %in% major_database_types_ready,

  n_panel_candidates_exact_detected_in_EV_reference = n_candidates_exact,
  panel_candidates_exact_detected_in_EV_reference = paste(
    candidate_coverage$candidate_miRNA[candidate_coverage$exact_detected_in_EV_reference],
    collapse = "; "
  ),

  n_panel_candidates_with_local_EV_evidence = n_candidates_local,
  panel_candidates_with_local_EV_evidence = paste(
    candidate_coverage$candidate_miRNA[candidate_coverage$local_EV_evidence_exact_detected],
    collapse = "; "
  ),

  status = status,
  status_reason = paste(unique(status_reason), collapse = "; "),

  stringsAsFactors = FALSE
)

reference_out <- file.path(
  integration_dir,
  "EV_reference_multi_database_miRNA_v1.csv"
)

qc_out <- file.path(
  integration_dir,
  "EV_reference_multi_database_QC_v1.csv"
)

candidate_coverage_out <- file.path(
  integration_dir,
  "EV_reference_candidate_panel_coverage_v1.csv"
)

resource_build_qc_out <- file.path(
  integration_dir,
  "EV_reference_resource_build_QC_v1.csv"
)

utils::write.csv(ev_reference, reference_out, row.names = FALSE)
utils::write.csv(qc, qc_out, row.names = FALSE)
utils::write.csv(candidate_coverage, candidate_coverage_out, row.names = FALSE)
utils::write.csv(resource_build_qc, resource_build_qc_out, row.names = FALSE)

if (qc$n_major_external_EV_database_types_ready == 1 &&
    qc$ExoCarta_in_reference == TRUE) {
} else if (qc$n_major_external_EV_database_types_ready >= 2) {
} else {
}
