options(stringsAsFactors = FALSE)

if (!requireNamespace("here", quietly = TRUE)) {
  stop("Package 'here' is required. Install it first: install.packages('here')")
}

project_root <- here::here()

integration_dir <- file.path(project_root, "results", "tables", "integration")
panel_dir       <- file.path(project_root, "results", "tables", "panel")
wetlab_dir      <- file.path(project_root, "results", "tables", "wetlab_design")
log_dir         <- file.path(project_root, "logs")

dir.create(integration_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(panel_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(wetlab_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(log_dir, "annotate_candidate_panel_with_multi_EV_evidence_v1.txt")

sink(log_file, split = TRUE)
on.exit({
  sink()
}, add = TRUE)

expected_panel <- c(
  "hsa-miR-1271-5p",
  "hsa-let-7e-5p",
  "hsa-miR-146b-3p"
)

safe_read_csv <- function(rel_path, required = TRUE) {
  abs_path <- file.path(project_root, rel_path)

  if (!file.exists(abs_path)) {
    if (required) {
      stop("Required file missing: ", rel_path)
    } else {
      warning("Optional file missing: ", rel_path)
      return(data.frame())
    }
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
    if (required) {
      stop("Could not read file: ", rel_path, "\nError: ", conditionMessage(dat))
    } else {
      warning("Could not read optional file: ", rel_path, "\nError: ", conditionMessage(dat))
      return(data.frame())
    }
  }

  dat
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

safe_num <- function(x) {
  suppressWarnings(as.numeric(x))
}

find_first_col <- function(dat, candidates) {
  if (nrow(dat) == 0 && ncol(dat) == 0) return(NA_character_)
  hit <- candidates[candidates %in% colnames(dat)]
  if (length(hit) == 0) return(NA_character_)
  hit[1]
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

as_logical_safe <- function(x) {
  if (is.logical(x)) return(x)

  z <- tolower(clean_chr(x))
  out <- rep(FALSE, length(z))
  out[z %in% c("true", "t", "yes", "y", "1")] <- TRUE
  out
}

get_optional_value <- function(dat, row_idx, col_candidates, default = NA_character_) {
  col <- find_first_col(dat, col_candidates)
  if (is.na(col)) return(default)
  if (nrow(dat) < row_idx) return(default)
  val <- dat[[col]][row_idx]
  if (length(val) == 0 || is.na(val)) return(default)
  as.character(val)
}

ev_qc <- safe_read_csv(
  "results/tables/integration/EV_reference_multi_database_QC_v1.csv",
  required = TRUE
)

ev_candidate <- safe_read_csv(
  "results/tables/integration/EV_reference_candidate_panel_coverage_v1.csv",
  required = TRUE
)

ev_resource_qc <- safe_read_csv(
  "results/tables/integration/EV_reference_resource_build_QC_v1.csv",
  required = TRUE
)

locked_panel <- safe_read_csv(
  "results/tables/wetlab_design/downstream_assay_provisional_panel_LOCKED_v1.csv",
  required = TRUE
)

panel_scoring <- safe_read_csv(
  "results/tables/panel/candidate_miRNA_panel_scoring_v1.csv",
  required = FALSE
)

panel_review <- safe_read_csv(
  "results/tables/panel/provisional_downstream_miRNA_panel_review_v1.csv",
  required = FALSE
)

rationale_matrix <- safe_read_csv(
  "results/tables/panel/provisional_panel_candidate_experimentalionale_matrix_v1.csv",
  required = FALSE
)

required_ev_candidate_cols <- c(
  "candidate_miRNA",
  "exact_detected_in_EV_reference",
  "arm_agnostic_detected_in_EV_reference",
  "exact_supporting_major_database_types",
  "exact_total_records_across_resources",
  "arm_agnostic_matching_miRNAs",
  "local_EV_evidence_exact_detected",
  "evidence_label",
  "claim_guardrail"
)

missing_ev_cols <- setdiff(required_ev_candidate_cols, colnames(ev_candidate))

if (length(missing_ev_cols) > 0) {
  stop(
    "EV candidate coverage file is missing required columns: ",
    paste(missing_ev_cols, collapse = "; ")
  )
}

required_ev_qc_cols <- c(
  "n_major_external_EV_database_types_ready",
  "major_external_EV_database_types_ready",
  "ExoCarta_in_reference",
  "Vesiclepedia_in_reference",
  "EVmiRNA_in_reference",
  "EVAtlas_in_reference",
  "status",
  "status_reason"
)

missing_ev_qc_cols <- setdiff(required_ev_qc_cols, colnames(ev_qc))

if (length(missing_ev_qc_cols) > 0) {
  stop(
    "EV reference QC file is missing required columns: ",
    paste(missing_ev_qc_cols, collapse = "; ")
  )
}

panel_col <- find_first_col(
  locked_panel,
  c("mirna_mature_id", "miRNA", "miRNA_ID", "mirna", "candidate_miRNA")
)

if (is.na(panel_col)) {
  stop("Could not detect miRNA column in locked panel.")
}

locked_panel$mirna_mature_id_standard <- normalize_mirna_id(locked_panel[[panel_col]])

missing_from_locked <- setdiff(expected_panel, locked_panel$mirna_mature_id_standard)

if (length(missing_from_locked) > 0) {
  stop(
    "Locked panel does not contain expected candidate(s): ",
    paste(missing_from_locked, collapse = "; ")
  )
}

extract_optional_panel_info <- function(dat, candidate) {
  if (nrow(dat) == 0) return(data.frame())

  mir_col <- find_first_col(
    dat,
    c("mirna_mature_id", "candidate_miRNA", "miRNA", "miRNA_ID", "mirna", "mirna_id")
  )

  if (is.na(mir_col)) return(data.frame())

  dat$.__mirna_standard <- normalize_mirna_id(dat[[mir_col]])
  sub <- dat[dat$.__mirna_standard == candidate, , drop = FALSE]

  if (nrow(sub) == 0) return(data.frame())

  sub[1, , drop = FALSE]
}

n_major_db_ready <- suppressWarnings(as.integer(ev_qc$n_major_external_EV_database_types_ready[1]))
if (is.na(n_major_db_ready)) n_major_db_ready <- 0L

major_db_ready <- clean_chr(ev_qc$major_external_EV_database_types_ready[1])

exocarta_ready <- as_logical_safe(ev_qc$ExoCarta_in_reference[1])
vesiclepedia_ready <- as_logical_safe(ev_qc$Vesiclepedia_in_reference[1])
evmirna_ready <- as_logical_safe(ev_qc$EVmiRNA_in_reference[1])
evatlas_ready <- as_logical_safe(ev_qc$EVAtlas_in_reference[1])

rows <- list()

for (candidate in expected_panel) {
  ev_candidate$candidate_miRNA_standard <- normalize_mirna_id(ev_candidate$candidate_miRNA)

  ev_row <- ev_candidate[
    ev_candidate$candidate_miRNA_standard == candidate,
    ,
    drop = FALSE
  ]

  if (nrow(ev_row) == 0) {
    ev_row <- data.frame(
      candidate_miRNA = candidate,
      exact_detected_in_EV_reference = FALSE,
      arm_agnostic_detected_in_EV_reference = FALSE,
      exact_supporting_major_database_types = NA_character_,
      arm_agnostic_supporting_major_database_types = NA_character_,
      exact_total_records_across_resources = 0,
      arm_agnostic_matching_miRNAs = NA_character_,
      local_EV_evidence_exact_detected = FALSE,
      local_EV_evidence_resource_ids = NA_character_,
      evidence_label = "no_EV_reference_support_detected",
      claim_guardrail = "No EV reference support detected.",
      stringsAsFactors = FALSE
    )
  } else {
    ev_row <- ev_row[1, , drop = FALSE]
  }

  exact_detected <- as_logical_safe(ev_row$exact_detected_in_EV_reference[1])
  arm_detected <- as_logical_safe(ev_row$arm_agnostic_detected_in_EV_reference[1])
  local_detected <- as_logical_safe(ev_row$local_EV_evidence_exact_detected[1])

  exact_db_types <- clean_chr(ev_row$exact_supporting_major_database_types[1])
  exact_records <- suppressWarnings(as.integer(ev_row$exact_total_records_across_resources[1]))
  if (is.na(exact_records)) exact_records <- 0L

  arm_matches <- clean_chr(ev_row$arm_agnostic_matching_miRNAs[1])

  arm_specificity_caution <- FALSE
  if (!is.na(arm_matches)) {
    arm_specificity_caution <- grepl("-3p", arm_matches, ignore.case = TRUE) &&
      grepl("-5p", arm_matches, ignore.case = TRUE)
  }

  let7_family_specificity_caution <- grepl("^hsa-let-7", candidate, ignore.case = TRUE)

  ev_support_class <- "no_EV_reference_support"

  if (exact_detected && n_major_db_ready >= 2 && local_detected) {
    ev_support_class <- "multi_major_EV_database_exact_support_plus_local_EV_evidence"
  } else if (exact_detected && n_major_db_ready >= 2) {
    ev_support_class <- "multi_major_EV_database_exact_support"
  } else if (exact_detected && !is.na(exact_db_types) && grepl("ExoCarta", exact_db_types, fixed = TRUE) && local_detected) {
    ev_support_class <- "ExoCarta_exact_support_plus_local_EV_evidence"
  } else if (exact_detected && !is.na(exact_db_types) && grepl("ExoCarta", exact_db_types, fixed = TRUE)) {
    ev_support_class <- "ExoCarta_exact_support"
  } else if (exact_detected) {
    ev_support_class <- "single_EV_database_exact_support"
  } else if (arm_detected && local_detected) {
    ev_support_class <- "arm_agnostic_EV_support_plus_local_EV_evidence"
  } else if (arm_detected) {
    ev_support_class <- "arm_agnostic_EV_support_only"
  } else if (local_detected) {
    ev_support_class <- "local_EV_evidence_only"
  }

  multi_database_EV_claim_allowed <- exact_detected && n_major_db_ready >= 2
  exocarta_supported_claim_allowed <- exact_detected &&
    !is.na(exact_db_types) &&
    grepl("ExoCarta", exact_db_types, fixed = TRUE)

  MSC_EV_validation_claim_allowed <- FALSE
  metformin_EV_regulation_claim_allowed <- FALSE

  if (multi_database_EV_claim_allowed) {
    EV_layer_status <- "GO_multi_database_EV_reported"
  } else if (exocarta_supported_claim_allowed && local_detected) {
    EV_layer_status <- "conditional_support_ExoCarta_supported_plus_local_EV_evidence"
  } else if (exocarta_supported_claim_allowed) {
    EV_layer_status <- "conditional_support_ExoCarta_supported_only"
  } else if (local_detected) {
    EV_layer_status <- "conditional_support_local_EV_evidence_only"
  }

  EV_only_score <- 0
  if (exact_detected) EV_only_score <- EV_only_score + 2
  if (local_detected) EV_only_score <- EV_only_score + 1
  if (n_major_db_ready >= 2 && exact_detected) EV_only_score <- EV_only_score + 1
  if (arm_detected && !exact_detected) EV_only_score <- EV_only_score + 0.5
  if (arm_specificity_caution) EV_only_score <- EV_only_score - 0.25
  if (let7_family_specificity_caution) EV_only_score <- EV_only_score - 0.25
  if (EV_only_score < 0) EV_only_score <- 0

  allowed_wording <- if (multi_database_EV_claim_allowed) {
    "EV-reported candidate with support from multiple major EV databases; not MSC-EV validated."
  } else if (exocarta_supported_claim_allowed && local_detected) {
    "ExoCarta-supported and locally EV-supported candidate; EV-compatible, not multi-database validated and not MSC-EV validated."
  } else if (exocarta_supported_claim_allowed) {
    "ExoCarta-supported EV-compatible candidate; not multi-database validated."
  } else if (local_detected) {
    "Locally EV-supported candidate; external EV database support limited or absent."
  } else {
    "No strong EV-reference claim; retain only if other evidence layers justify."
  }

  forbidden_wording <- paste(
    c(
      "multi-database EV-validated candidate",
      "MSC-EV-validated miRNA",
      "metformin-regulated EV cargo",
      "therapeutic EV cargo",
      "validated EV biomarker"
    ),
    collapse = "; "
  )

  scoring_row <- extract_optional_panel_info(panel_scoring, candidate)
  review_row <- extract_optional_panel_info(panel_review, candidate)
  rationale_row <- extract_optional_panel_info(rationale_matrix, candidate)

  prior_panel_score <- get_optional_value(
    scoring_row,
    1,
    c("panel_score", "score", "total_score", "candidate_score"),
    default = NA_character_
  )

  prior_panel_role <- get_optional_value(
    scoring_row,
    1,
    c("candidate_role", "role", "panel_role", "recommended_role"),
    default = NA_character_
  )

  review_status <- get_optional_value(
    review_row,
    1,
    c("panel_status", "status", "include_status", "final_status"),
    default = NA_character_
  )

  rationale_summary <- get_optional_value(
    rationale_row,
    1,
    c("overall_experimentalionale", "rationale", "candidate_experimentalionale", "summary"),
    default = NA_character_
  )

  rows[[candidate]] <- data.frame(
    mirna_mature_id = candidate,
    mirna_arm_agnostic_id = arm_agnostic_id(candidate),

    EV_layer_status = EV_layer_status,
    EV_support_class = ev_support_class,
    EV_only_evidence_score = EV_only_score,

    exact_detected_in_EV_reference = exact_detected,
    arm_agnostic_detected_in_EV_reference = arm_detected,
    exact_supporting_major_database_types = exact_db_types,
    n_major_external_EV_database_types_ready = n_major_db_ready,
    major_external_EV_database_types_ready = major_db_ready,
    exact_total_records_across_resources = exact_records,
    arm_agnostic_matching_miRNAs = arm_matches,

    local_EV_evidence_exact_detected = local_detected,
    local_EV_evidence_resource_ids = clean_chr(ev_row$local_EV_evidence_resource_ids[1]),

    ExoCarta_in_reference = exocarta_ready,
    Vesiclepedia_in_reference = vesiclepedia_ready,
    EVmiRNA_in_reference = evmirna_ready,
    EVAtlas_in_reference = evatlas_ready,

    multi_database_EV_claim_allowed = multi_database_EV_claim_allowed,
    ExoCarta_supported_claim_allowed = exocarta_supported_claim_allowed,
    MSC_EV_validation_claim_allowed = MSC_EV_validation_claim_allowed,
    metformin_EV_regulation_claim_allowed = metformin_EV_regulation_claim_allowed,

    arm_specificity_caution = arm_specificity_caution,
    let7_family_specificity_caution = let7_family_specificity_caution,

    allowed_wording = allowed_wording,
    forbidden_wording = forbidden_wording,
    claim_guardrail = clean_chr(ev_row$claim_guardrail[1]),

    prior_panel_score = prior_panel_score,
    prior_panel_role = prior_panel_role,
    prior_panel_review_status = review_status,
    prior_experimentalionale_summary = rationale_summary,

    stringsAsFactors = FALSE
  )
}

annotated_panel <- do.call(rbind, rows)
rownames(annotated_panel) <- NULL

claim_guardrails <- data.frame(
  claim_domain = c(
    "EV database support",
    "Multi-database EV validation",
    "MSC-EV validation",
    "Metformin-regulated EV cargo",
    "experimental_assay panel use",
    "Arm-specific assay design"
  ),
  allowed_claim = c(
    "The candidates are EV-compatible and ExoCarta-supported when exact ExoCarta support is present.",
    "Allowed only if at least two major external EV databases support the candidate.",
    "Not allowed unless a real MSC-EV expression dataset or wet-lab experiment supports it.",
    "Not allowed unless direct metformin-preconditioned EV data supports it.",
    "The panel is a computationally prioritized experimental_assay candidate panel.",
    "The exact mature arm must be preserved in assay design and manuscript wording."
  ),
  current_project_status = c(
    ifelse(
      all(annotated_panel$ExoCarta_supported_claim_allowed),
      "All three candidates have exact ExoCarta support.",
      "Not all candidates have exact ExoCarta support."
    ),
    ifelse(
      all(annotated_panel$multi_database_EV_claim_allowed),
      "Multi-database EV claim allowed.",
      "Not allowed: only one major external EV database is currently available."
    ),
    "Not allowed: no MSC-EV dataset has been validated in this layer.",
    "Not allowed: no direct metformin-EV regulation dataset has been validated in this layer.",
    "Allowed with cautious wording: provisional computational experimental_assay panel.",
    ifelse(
      any(annotated_panel$arm_specificity_caution | annotated_panel$let7_family_specificity_caution),
      "Caution required for arm/family specificity, especially let-7e and arm-pair matches.",
      "No major arm-specificity warning detected."
    )
  ),
  forbidden_wording = c(
    "validated EV biomarker",
    "multi-database EV-validated candidate",
    "MSC-EV-validated miRNA",
    "metformin-regulated EV cargo",
    "clinical-grade diagnostic panel",
    "arm-agnostic miRNA claim when mature-arm-specific evidence is used"
  ),
  stringsAsFactors = FALSE
)

n_candidates <- nrow(annotated_panel)
n_exact <- sum(annotated_panel$exact_detected_in_EV_reference, na.rm = TRUE)
n_exocarta <- sum(annotated_panel$ExoCarta_supported_claim_allowed, na.rm = TRUE)
n_local <- sum(annotated_panel$local_EV_evidence_exact_detected, na.rm = TRUE)
n_multi_allowed <- sum(annotated_panel$multi_database_EV_claim_allowed, na.rm = TRUE)
n_msc_context_allowed <- sum(annotated_panel$MSC_EV_validation_claim_allowed, na.rm = TRUE)
n_metformin_allowed <- sum(annotated_panel$metformin_EV_regulation_claim_allowed, na.rm = TRUE)

status_reason <- character(0)

if (
  n_candidates == length(expected_panel) &&
  n_exact == length(expected_panel) &&
  n_exocarta == length(expected_panel) &&
  n_local == length(expected_panel) &&
  n_multi_allowed == 0
) {
  status_reason <- c(
    status_reason,
    "all_panel_candidates_have_exact_ExoCarta_support",
    "all_panel_candidates_have_local_EV_evidence",
    "multi_database_EV_claim_not_allowed_because_only_one_major_external_EV_database_available",
    "proceed_to_MSC_MSC_EV_dataset_screening_to_test_direct_contextual_EV_relevance"
  )
} else if (
  n_candidates == length(expected_panel) &&
  n_exact >= 1 &&
  n_multi_allowed == 0
) {
  status <- "conditional_support_PARTIAL_EV_SUPPORT_TO_NEXT_3D"
  status_reason <- c(
    status_reason,
    paste0(n_exact, "_panel_candidates_have_exact_EV_reference_support"),
    "multi_database_EV_claim_not_allowed"
  )
} else if (n_multi_allowed == length(expected_panel)) {
  status_reason <- c(
    status_reason,
    "all_panel_candidates_have_multi_major_EV_database_support",
    "still_need_MSC_MSC_EV_dataset_screening_for_context_specificity"
  )
} else {
  status_reason <- c(
    status_reason,
    "EV_support_is_insufficient_or_inconsistent_across_panel"
  )
}

qc <- data.frame(
  audit_version = "v1",
  timestamp = as.character(Sys.time()),
  project_root = project_root,

  n_panel_candidates_annotated = n_candidates,
  n_expected_panel_candidates = length(expected_panel),
  expected_panel_all_present = all(expected_panel %in% annotated_panel$mirna_mature_id),

  n_candidates_exact_detected_in_EV_reference = n_exact,
  n_candidates_with_ExoCarta_support = n_exocarta,
  n_candidates_with_local_EV_evidence = n_local,
  n_candidates_with_multi_database_EV_claim_allowed = n_multi_allowed,

  n_candidates_with_MSC_EV_validation_claim_allowed = n_msc_context_allowed,
  n_candidates_with_metformin_EV_regulation_claim_allowed = n_metformin_allowed,

  n_major_external_EV_database_types_ready = n_major_db_ready,
  major_external_EV_database_types_ready = major_db_ready,

  n_candidates_with_arm_specificity_caution = sum(annotated_panel$arm_specificity_caution, na.rm = TRUE),
  n_candidates_with_let7_family_specificity_caution = sum(annotated_panel$let7_family_specificity_caution, na.rm = TRUE),

  status = status,
  status_reason = paste(unique(status_reason), collapse = "; "),

  stringsAsFactors = FALSE
)

annotated_out <- file.path(
  integration_dir,
  "candidate_panel_with_multi_EV_evidence_v1.csv"
)

guardrail_out <- file.path(
  integration_dir,
  "candidate_panel_EV_evidence_claim_guardrails_v1.csv"
)

qc_out <- file.path(
  integration_dir,
  "candidate_panel_EV_annotation_QC_v1.csv"
)

utils::write.csv(annotated_panel, annotated_out, row.names = FALSE)
utils::write.csv(claim_guardrails, guardrail_out, row.names = FALSE)
utils::write.csv(qc, qc_out, row.names = FALSE)
