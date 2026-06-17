options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  if (!requireNamespace("here", quietly = TRUE)) stop("Missing package: here")
})

project_root <- here::here()

out_dir <- file.path(project_root, "results", "tables", "integration")
log_dir <- file.path(project_root, "logs")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(log_dir, "finalize_EV_layer_status_v1.txt")
sink(log_file, split = TRUE)
on.exit(sink(), add = TRUE)

panel_miRNAs <- c(
  "hsa-miR-1271-5p",
  "hsa-let-7e-5p",
  "hsa-miR-146b-3p"
)

read_csv_required <- function(path) {
  if (!file.exists(path)) stop("Missing required file: ", path)

  tryCatch(
    utils::read.csv(
      path,
      check.names = FALSE,
      stringsAsFactors = FALSE,
      fileEncoding = "UTF-8-BOM"
    ),
    error = function(e) stop("Could not read file: ", path, "\n", conditionMessage(e))
  )
}

read_csv_optional <- function(path) {
  if (!file.exists(path)) return(data.frame())

  tryCatch(
    utils::read.csv(
      path,
      check.names = FALSE,
      stringsAsFactors = FALSE,
      fileEncoding = "UTF-8-BOM"
    ),
    error = function(e) data.frame()
  )
}

clean_chr <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x[x %in% c("", "NA", "NaN", "NULL", "null", "None")] <- NA_character_
  x
}

as_logical_clean <- function(x) {
  if (is.logical(x)) return(x)
  z <- tolower(clean_chr(x))
  out <- rep(FALSE, length(z))
  out[z %in% c("true", "t", "yes", "y", "1")] <- TRUE
  out
}

collapse_unique <- function(x, max_n = 20) {
  x <- unique(clean_chr(x))
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_character_)
  if (length(x) > max_n) return(paste0(paste(head(x, max_n), collapse = "; "), "; ..."))
  paste(x, collapse = "; ")
}

find_col <- function(dat, candidates) {
  hit <- candidates[candidates %in% colnames(dat)]
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

normalize_mirna <- function(x) {
  x <- clean_chr(x)
  x <- gsub("_", "-", x, fixed = TRUE)
  x <- gsub("\\s+", "", x, perl = TRUE)
  x <- gsub("^HSA-", "hsa-", x, ignore.case = TRUE, perl = TRUE)
  x <- gsub("^hsa-mir-", "hsa-miR-", x, ignore.case = TRUE, perl = TRUE)
  x <- gsub("^hsa-miR-", "hsa-miR-", x, ignore.case = TRUE, perl = TRUE)
  x <- gsub("^hsa-let-", "hsa-let-", x, ignore.case = TRUE, perl = TRUE)
  x
}

first_value <- function(x, default = NA_character_) {
  x <- clean_chr(x)
  x <- x[!is.na(x)]
  if (length(x) == 0) return(default)
  x[1]
}

candidate_ev <- read_csv_required(file.path(
  out_dir,
  "candidate_panel_with_multi_EV_evidence_v1.csv"
))

ev_annotation_qc <- read_csv_required(file.path(
  out_dir,
  "candidate_panel_EV_annotation_QC_v1.csv"
))

msc_context_qc <- read_csv_required(file.path(
  out_dir,
  "MSC_EV_priority_GEO_file_structure_QC_v1.csv"
))

msc_context_summary <- read_csv_required(file.path(
  out_dir,
  "MSC_EV_priority_GEO_file_structure_series_summary_v1.csv"
))

msc_context_scan <- read_csv_optional(file.path(
  out_dir,
  "MSC_EV_priority_GEO_file_structure_scan_v1.csv"
))

resource_qc <- read_csv_optional(file.path(
  out_dir,
  "EV_reference_multi_database_QC_v1.csv"
))

mi_col <- find_col(candidate_ev, c("mirna_mature_id", "candidate_miRNA", "miRNA", "mirna"))
if (is.na(mi_col)) stop("Could not find miRNA column in candidate_panel_with_multi_EV_evidence_v1.csv")

candidate_ev$miRNA_clean <- normalize_mirna(candidate_ev[[mi_col]])

candidate_rows <- lapply(panel_miRNAs, function(miR) {
  sub <- candidate_ev[candidate_ev$miRNA_clean == miR, , drop = FALSE]

  if (nrow(sub) == 0) {
    return(data.frame(
      mirna_mature_id = miR,
      ExoCarta_support = FALSE,
      local_EV_evidence = FALSE,
      multi_database_EV_support = FALSE,
      direct_MSC_EV_panel_support = FALSE,
      EV_layer_status = "missing_candidate_EV_annotation",
      EV_claim_level = "no_EV_claim",
      EV_evidence_summary = "Candidate missing from EV annotation table.",
      stringsAsFactors = FALSE
    ))
  }

  sub <- sub[1, , drop = FALSE]

  exocarta <- if ("ExoCarta_supported_claim_allowed" %in% colnames(sub)) {
    as_logical_clean(sub$ExoCarta_supported_claim_allowed[1])
  } else {
    FALSE
  }

  local_ev <- if ("local_EV_evidence_exact_detected" %in% colnames(sub)) {
    as_logical_clean(sub$local_EV_evidence_exact_detected[1])
  } else {
    FALSE
  }

  multi_db <- if ("multi_database_EV_claim_allowed" %in% colnames(sub)) {
    as_logical_clean(sub$multi_database_EV_claim_allowed[1])
  } else {
    FALSE
  }

  exact_db <- if ("exact_supporting_major_database_types" %in% colnames(sub)) {
    first_value(sub$exact_supporting_major_database_types[1])
  } else {
    NA_character_
  }

  records <- if ("exact_total_records_across_resources" %in% colnames(sub)) {
    suppressWarnings(as.integer(sub$exact_total_records_across_resources[1]))
  } else {
    NA_integer_
  }

  layer_status <- "no_EV_support"
  claim_level <- "no_EV_claim"

  if (multi_db) {
    layer_status <- "multi_database_EV_reported"
    claim_level <- "multi_database_EV_reported_not_validated"
  } else if (exocarta && local_ev) {
    layer_status <- "ExoCarta_supported_plus_local_EV_evidence"
    claim_level <- "EV_compatible_ExoCarta_supported"
  } else if (exocarta) {
    layer_status <- "ExoCarta_supported"
    claim_level <- "EV_compatible_ExoCarta_supported"
  } else if (local_ev) {
    layer_status <- "local_EV_evidence_only"
    claim_level <- "local_EV_support_only"
  }

  data.frame(
    mirna_mature_id = miR,
    ExoCarta_support = exocarta,
    local_EV_evidence = local_ev,
    multi_database_EV_support = multi_db,
    direct_MSC_EV_panel_support = FALSE,
    supporting_major_database_types = exact_db,
    exact_total_records_across_resources = records,
    EV_layer_status = layer_status,
    EV_claim_level = claim_level,
    EV_evidence_summary = paste(
      c(
        if (exocarta) "exact ExoCarta support" else NULL,
        if (local_ev) "local EV evidence" else NULL,
        if (multi_db) "multiple major EV databases" else NULL
      ),
      collapse = "; "
    ),
    interpretation_boundary = "Not MSC-EV validated; not metformin-EV regulated; not a validated EV biomarker.",
    stringsAsFactors = FALSE
  )
})

candidate_final <- do.call(rbind, candidate_rows)

msc_context_status <- first_value(msc_context_qc$status)
msc_context_reason <- first_value(msc_context_qc$status_reason)
msc_context_boundary <- first_value(msc_context_qc$interpretation_boundary)

n_direct_msc_context <- if ("n_series_with_expression_like_exact_panel_coverage" %in% colnames(msc_context_qc)) {
  suppressWarnings(as.integer(msc_context_qc$n_series_with_expression_like_exact_panel_coverage[1]))
} else {
  0L
}

n_arm_msc_context <- if ("n_series_with_expression_like_arm_agnostic_panel_signal" %in% colnames(msc_context_qc)) {
  suppressWarnings(as.integer(msc_context_qc$n_series_with_expression_like_arm_agnostic_panel_signal[1]))
} else {
  0L
}

n_text_msc_context <- if ("n_series_with_text_level_panel_signal" %in% colnames(msc_context_qc)) {
  suppressWarnings(as.integer(msc_context_qc$n_series_with_text_level_panel_signal[1]))
} else {
  0L
}

msc_context_context_status <- "no_direct_MSC_EV_panel_support"

if (!is.na(n_direct_msc_context) && n_direct_msc_context > 0) {
  msc_context_context_status <- "direct_MSC_EV_expression_context_available"
} else if (!is.na(n_arm_msc_context) && n_arm_msc_context > 0) {
  msc_context_context_status <- "arm_agnostic_MSC_EV_expression_signal_only"
} else if (!is.na(n_text_msc_context) && n_text_msc_context > 0) {
  msc_context_context_status <- "text_level_MSC_EV_signal_only"
}

n_panel <- length(panel_miRNAs)
n_exocarta <- sum(candidate_final$ExoCarta_support, na.rm = TRUE)
n_local <- sum(candidate_final$local_EV_evidence, na.rm = TRUE)
n_multi <- sum(candidate_final$multi_database_EV_support, na.rm = TRUE)

claim_scope <- "no_EV_claim"

if (n_exocarta == n_panel && n_local == n_panel && n_multi == 0 && msc_context_context_status == "no_direct_MSC_EV_panel_support") {
  overall_status <- "conditional_support_EV_compatible_ExoCarta_supported_no_direct_MSC_EV"
  claim_scope <- "EV_compatible_ExoCarta_supported_candidates"
} else if (n_multi == n_panel && msc_context_context_status == "no_direct_MSC_EV_panel_support") {
  overall_status <- "supported_multi_database_EV_reported_no_direct_MSC_EV"
  claim_scope <- "multi_database_EV_reported_candidates"
} else if (n_exocarta >= 1 || n_local >= 1) {
  overall_status <- "conditional_support_partial_EV_support"
  claim_scope <- "partial_EV_support"
}

layer_status <- data.frame(
  audit_version = "v1",
  timestamp = as.character(Sys.time()),
  project_root = project_root,
  n_panel_miRNAs = n_panel,
  n_panel_with_ExoCarta_support = n_exocarta,
  n_panel_with_local_EV_evidence = n_local,
  n_panel_with_multi_database_EV_support = n_multi,
  MSC_EV_context_status = msc_context_context_status,
  MSC_EV_GEO_status = msc_context_status,
  MSC_EV_GEO_status_reason = msc_context_reason,
  EV_layer_final_status = overall_status,
  EV_layer_claim_scope = claim_scope,
  allowed_summary_sentence = ifelse(
    claim_scope == "EV_compatible_ExoCarta_supported_candidates",
    "The prioritized miRNAs were EV-compatible and ExoCarta-supported, with local EV evidence, but direct MSC-EV panel support was not confirmed.",
    ifelse(
      claim_scope == "multi_database_EV_reported_candidates",
      "The prioritized miRNAs were reported across multiple EV resources, but direct MSC-EV panel support was not confirmed.",
      "EV support was partial and should be used cautiously."
    )
  ),
  forbidden_claims = paste(
    c(
      "MSC-EV-validated miRNAs",
      "metformin-regulated EV cargo",
      "multi-database EV-validated candidates unless >=2 major databases support all candidates",
      "validated EV biomarkers",
      "therapeutic EV cargo"
    ),
    collapse = "; "
  ),
  interpretation_boundary = msc_context_boundary,
  stringsAsFactors = FALSE
)

claim_boundaries <- data.frame(
  evidence_domain = c(
    "EV database support",
    "Local EV evidence",
    "Multi-database EV claim",
    "Direct MSC-EV panel support",
    "Metformin-EV regulation",
    "Biomarker/therapeutic claim"
  ),
  current_status = c(
    ifelse(n_exocarta == n_panel, "all_panel_candidates_ExoCarta_supported", "partial_or_absent_ExoCarta_support"),
    ifelse(n_local == n_panel, "all_panel_candidates_have_local_EV_evidence", "partial_or_absent_local_EV_evidence"),
    ifelse(n_multi == n_panel, "allowed_as_reported_across_multiple_EV_databases", "not_allowed_currently"),
    msc_context_context_status,
    "not_evaluated_or_not_supported_in_EV_layer",
    "not_allowed"
  ),
  allowed_wording = c(
    "EV-compatible and ExoCarta-supported",
    "locally EV-supported",
    "EV-reported across multiple databases only if supported by >=2 major EV resources",
    "direct MSC-EV support only if expression-like files contain >=2 exact panel miRNAs",
    "metformin-contextualized only after separate metformin overlay audit",
    "computationally prioritized candidate panel"
  ),
  forbidden_wording = c(
    "EV-validated biomarker",
    "independently validated EV cargo",
    "multi-database EV-validated when only ExoCarta is available",
    "MSC-EV-validated miRNAs",
    "metformin-regulated EV cargo",
    "clinical-grade biomarker or therapeutic EV cargo"
  ),
  stringsAsFactors = FALSE
)

qc <- data.frame(
  audit_version = "v1",
  timestamp = as.character(Sys.time()),
  project_root = project_root,
  expected_panel_all_present = all(panel_miRNAs %in% candidate_final$mirna_mature_id),
  n_candidate_final_rows = nrow(candidate_final),
  n_panel_with_ExoCarta_support = n_exocarta,
  n_panel_with_local_EV_evidence = n_local,
  n_panel_with_multi_database_EV_support = n_multi,
  MSC_EV_context_status = msc_context_context_status,
  EV_layer_final_status = overall_status,
  status_reason = "EV_layer_closed_with_limited_claim_scope",
  stringsAsFactors = FALSE
)

candidate_out <- file.path(out_dir, "EV_layer_final_candidate_annotation_v1.csv")
status_out <- file.path(out_dir, "EV_layer_final_status_v1.csv")
guardrail_out <- file.path(out_dir, "EV_layer_final_claim_boundaries_v1.csv")
qc_out <- file.path(out_dir, "EV_layer_final_QC_v1.csv")

utils::write.csv(candidate_final, candidate_out, row.names = FALSE)
utils::write.csv(layer_status, status_out, row.names = FALSE)
utils::write.csv(claim_boundaries, guardrail_out, row.names = FALSE)
utils::write.csv(qc, qc_out, row.names = FALSE)
