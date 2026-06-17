options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  if (!requireNamespace("here", quietly = TRUE)) stop("Missing package: here")
})

project_root <- here::here()

out_dir <- file.path(project_root, "results", "tables", "integration")
qc_dir <- out_dir
log_dir <- file.path(project_root, "logs")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qc_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(log_dir, "build_multilayer_feature_matrix_for_candidate_miRNA_v1.txt")
sink(log_file, split = TRUE)
on.exit(sink(), add = TRUE)

expected_panel <- c(
  "hsa-miR-1271-5p",
  "hsa-let-7e-5p",
  "hsa-miR-146b-3p"
)

clean_chr <- function(x) {
  x <- as.character(x)
  x <- iconv(x, from = "", to = "UTF-8", sub = "byte")
  x <- trimws(x)
  x[x %in% c("", "NA", "NaN", "NULL", "null", "None")] <- NA_character_
  x
}

collapse_unique <- function(x, max_n = 20) {
  x <- unique(clean_chr(x))
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_character_)
  if (length(x) > max_n) return(paste0(paste(head(x, max_n), collapse = "; "), "; ..."))
  paste(x, collapse = "; ")
}

normalize_mirna <- function(x) {
  x <- clean_chr(x)
  x <- gsub("_", "-", x, fixed = TRUE)
  x <- gsub("\\.", "-", x)
  x <- gsub("\\s+", "", x, perl = TRUE)
  x <- gsub("^HSA-", "hsa-", x, ignore.case = TRUE, perl = TRUE)
  x <- gsub("^hsa-mir-", "hsa-miR-", x, ignore.case = TRUE, perl = TRUE)
  x <- gsub("^hsa-miR-", "hsa-miR-", x, ignore.case = TRUE, perl = TRUE)
  x <- gsub("^hsa-let-", "hsa-let-", x, ignore.case = TRUE, perl = TRUE)
  x
}

sanitize_target_set <- function(x) {
  x <- normalize_mirna(x)
  gsub("-", "_", x, fixed = TRUE)
}

as_bool <- function(x) {
  if (is.logical(x)) return(x)
  z <- tolower(clean_chr(x))
  out <- rep(FALSE, length(z))
  out[z %in% c("true", "t", "yes", "y", "1")] <- TRUE
  out
}

as_num1 <- function(x, default = NA_real_) {
  z <- suppressWarnings(as.numeric(x))
  z <- z[!is.na(z)]
  if (length(z) == 0) return(default)
  z[1]
}

as_int1 <- function(x, default = NA_integer_) {
  z <- suppressWarnings(as.integer(x))
  z <- z[!is.na(z)]
  if (length(z) == 0) return(default)
  z[1]
}

first_nonmissing <- function(x, default = NA_character_) {
  x <- clean_chr(x)
  x <- x[!is.na(x)]
  if (length(x) == 0) return(default)
  x[1]
}

safe_read_csv <- function(path) {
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

find_col <- function(dat, candidates) {
  if (nrow(dat) == 0 && ncol(dat) == 0) return(NA_character_)
  hit <- candidates[candidates %in% colnames(dat)]
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

row_by_mirna <- function(dat, mirna, candidates = c("mirna_mature_id", "human_miRNA_id", "miRNA", "mirna", "candidate_miRNA")) {
  if (nrow(dat) == 0) return(data.frame())
  id_col <- find_col(dat, candidates)
  if (is.na(id_col)) return(data.frame())
  dat$.__miRNA_clean <- normalize_mirna(dat[[id_col]])
  out <- dat[dat$.__miRNA_clean == mirna, , drop = FALSE]
  if (nrow(out) == 0) return(data.frame())
  out[1, , drop = FALSE]
}

get_value <- function(row, candidates, default = NA_character_) {
  if (nrow(row) == 0) return(default)
  cc <- find_col(row, candidates)
  if (is.na(cc)) return(default)
  first_nonmissing(row[[cc]], default)
}

get_num <- function(row, candidates, default = NA_real_) {
  if (nrow(row) == 0) return(default)
  cc <- find_col(row, candidates)
  if (is.na(cc)) return(default)
  as_num1(row[[cc]], default)
}

get_int <- function(row, candidates, default = NA_integer_) {
  if (nrow(row) == 0) return(default)
  cc <- find_col(row, candidates)
  if (is.na(cc)) return(default)
  as_int1(row[[cc]], default)
}

get_bool <- function(row, candidates, default = FALSE) {
  if (nrow(row) == 0) return(default)
  cc <- find_col(row, candidates)
  if (is.na(cc)) return(default)
  z <- as_bool(row[[cc]])
  if (length(z) == 0) return(default)
  z[1]
}

file_record <- function(label, rel_path, required = FALSE) {
  path <- file.path(project_root, rel_path)
  dat <- safe_read_csv(path)
  data.frame(
    input_label = label,
    rel_path = rel_path,
    required = required,
    exists = file.exists(path),
    readable = nrow(dat) > 0 || ncol(dat) > 0,
    n_rows = ifelse(nrow(dat) > 0, nrow(dat), 0),
    n_cols = ifelse(ncol(dat) > 0, ncol(dat), 0),
    stringsAsFactors = FALSE
  )
}

input_spec <- data.frame(
  input_label = c(
    "locked_panel",
    "miRNA_meta_core",
    "miRNA_meta_strict",
    "target_summary",
    "target_top_genes",
    "pathway_axis_summary",
    "pathway_axis_wide",
    "EV_candidate_annotation",
    "EV_layer_status",
    "validation_EVcore_QC",
    "metformin_overlay_QC",
    "metformin_resolution_QC",
    "comparative_candidate_status",
    "comparative_layer_status"
  ),
  rel_path = c(
    "results/tables/wetlab_design/downstream_assay_provisional_panel_LOCKED_v1.csv",
    "results/tables/meta/clean_T2D_miRNA_meta_by_miRNA_CORE.csv",
    "results/tables/meta/clean_T2D_miRNA_meta_sets_strict.csv",
    "results/tables/integration/clean_T2D_miRNA_target_integration_summary_by_miRNA.csv",
    "results/tables/integration/clean_T2D_miRNA_target_top_genes_by_miRNA.csv",
    "results/tables/pathway/clean_T2D_core_axes_summary_v1.csv",
    "results/tables/pathway/clean_T2D_miRNA_axis_summary_wide_v1.csv",
    "results/tables/integration/EV_layer_final_candidate_annotation_v1.csv",
    "results/tables/integration/EV_layer_final_status_v1.csv",
    "results/tables/validation/EVcore_score_model_QC_v1.csv",
    "results/tables/integration/metformin_overlay_audit_QC_v1.csv",
    "results/tables/integration/metformin_target_reversal_candidate_resolution_QC_v1.csv",
    "results/tables/translation/comparative_final_candidate_status_v1.csv",
    "results/tables/translation/comparative_translation_final_status_v1.csv"
  ),
  required = c(
    TRUE,
    TRUE,
    TRUE,
    TRUE,
    FALSE,
    TRUE,
    FALSE,
    TRUE,
    TRUE,
    FALSE,
    FALSE,
    FALSE,
    TRUE,
    TRUE
  ),
  stringsAsFactors = FALSE
)

input_inventory <- do.call(rbind, lapply(seq_len(nrow(input_spec)), function(i) {
  file_record(input_spec$input_label[i], input_spec$rel_path[i], input_spec$required[i])
}))

critical_missing <- input_inventory$required & (!input_inventory$exists | !input_inventory$readable)

if (any(critical_missing)) {
}

locked_panel <- safe_read_csv(file.path(project_root, input_spec$rel_path[input_spec$input_label == "locked_panel"]))
miRNA_meta_core <- safe_read_csv(file.path(project_root, input_spec$rel_path[input_spec$input_label == "miRNA_meta_core"]))
miRNA_meta_strict <- safe_read_csv(file.path(project_root, input_spec$rel_path[input_spec$input_label == "miRNA_meta_strict"]))
target_summary <- safe_read_csv(file.path(project_root, input_spec$rel_path[input_spec$input_label == "target_summary"]))
target_top_genes <- safe_read_csv(file.path(project_root, input_spec$rel_path[input_spec$input_label == "target_top_genes"]))
pathway_axis_summary <- safe_read_csv(file.path(project_root, input_spec$rel_path[input_spec$input_label == "pathway_axis_summary"]))
pathway_axis_wide <- safe_read_csv(file.path(project_root, input_spec$rel_path[input_spec$input_label == "pathway_axis_wide"]))
EV_candidate <- safe_read_csv(file.path(project_root, input_spec$rel_path[input_spec$input_label == "EV_candidate_annotation"]))
EV_status <- safe_read_csv(file.path(project_root, input_spec$rel_path[input_spec$input_label == "EV_layer_status"]))
validation_qc <- safe_read_csv(file.path(project_root, input_spec$rel_path[input_spec$input_label == "validation_EVcore_QC"]))
metformin_qc <- safe_read_csv(file.path(project_root, input_spec$rel_path[input_spec$input_label == "metformin_overlay_QC"]))
metformin_resolution_qc <- safe_read_csv(file.path(project_root, input_spec$rel_path[input_spec$input_label == "metformin_resolution_QC"]))
cross_candidate <- safe_read_csv(file.path(project_root, input_spec$rel_path[input_spec$input_label == "comparative_candidate_status"]))
cross_status <- safe_read_csv(file.path(project_root, input_spec$rel_path[input_spec$input_label == "comparative_layer_status"]))

panel_col <- find_col(locked_panel, c("mirna_mature_id", "human_miRNA_id", "miRNA", "mirna", "candidate_miRNA"))

if (!is.na(panel_col)) {
  panel_miRNAs <- unique(normalize_mirna(locked_panel[[panel_col]]))
  panel_miRNAs <- panel_miRNAs[!is.na(panel_miRNAs)]
} else {
  panel_miRNAs <- expected_panel
}

if (length(panel_miRNAs) == 0) panel_miRNAs <- expected_panel

missing_expected_panel <- setdiff(expected_panel, panel_miRNAs)

if (length(missing_expected_panel) > 0) {
  stop("Locked panel missing expected candidate(s): ", paste(missing_expected_panel, collapse = "; "))
}

panel_miRNAs <- expected_panel

strict_ids <- character(0)
strict_col <- find_col(miRNA_meta_strict, c("mirna_mature_id", "miRNA", "mirna", "candidate_miRNA"))

if (!is.na(strict_col)) {
  strict_ids <- unique(normalize_mirna(miRNA_meta_strict[[strict_col]]))
  strict_ids <- strict_ids[!is.na(strict_ids)]
}

pathway_axis_counts <- data.frame(
  mirna_mature_id = panel_miRNAs,
  pathway_n_supported_axes_q_le_0_10 = 0L,
  pathway_supported_axes = NA_character_,
  pathway_best_axis_p_adjust = NA_real_,
  stringsAsFactors = FALSE
)

if (nrow(pathway_axis_summary) > 0) {
  target_col <- find_col(pathway_axis_summary, c("target_set", "mirna_target_set", "miRNA_target_set"))
  axis_col <- find_col(pathway_axis_summary, c("axis_id", "axis_label"))
  p_col <- find_col(pathway_axis_summary, c("best_p_adjust_axis", "best_p.adjust_axis", "p.adjust", "p_adjust", "q_value"))

  if (!is.na(target_col) && !is.na(axis_col)) {
    pathway_axis_summary$.__target_set <- clean_chr(pathway_axis_summary[[target_col]])

    for (miR in panel_miRNAs) {
      target_set <- sanitize_target_set(miR)
      sub <- pathway_axis_summary[pathway_axis_summary$.__target_set == target_set, , drop = FALSE]

      pathway_axis_counts$pathway_n_supported_axes_q_le_0_10[pathway_axis_counts$mirna_mature_id == miR] <- nrow(sub)
      pathway_axis_counts$pathway_supported_axes[pathway_axis_counts$mirna_mature_id == miR] <- if (nrow(sub) > 0) collapse_unique(sub[[axis_col]], 20) else NA_character_

      if (!is.na(p_col) && nrow(sub) > 0) {
        pathway_axis_counts$pathway_best_axis_p_adjust[pathway_axis_counts$mirna_mature_id == miR] <- suppressWarnings(min(as.numeric(sub[[p_col]]), na.rm = TRUE))
      }
    }
  }
}

if (nrow(pathway_axis_wide) > 0 && all(pathway_axis_counts$pathway_n_supported_axes_q_le_0_10 == 0)) {
  id_col <- find_col(pathway_axis_wide, c("mirna_mature_id", "human_miRNA_id", "miRNA", "mirna"))
  if (!is.na(id_col)) {
    pathway_axis_wide$.__miRNA_clean <- normalize_mirna(pathway_axis_wide[[id_col]])
    for (miR in panel_miRNAs) {
      sub <- pathway_axis_wide[pathway_axis_wide$.__miRNA_clean == miR, , drop = FALSE]
      if (nrow(sub) > 0) {
        numeric_cols <- colnames(sub)[vapply(sub, function(z) {
          zz <- suppressWarnings(as.numeric(z))
          any(!is.na(zz) & zz > 0)
        }, logical(1))]
        numeric_cols <- setdiff(numeric_cols, c(id_col))
        pathway_axis_counts$pathway_n_supported_axes_q_le_0_10[pathway_axis_counts$mirna_mature_id == miR] <- length(numeric_cols)
        pathway_axis_counts$pathway_supported_axes[pathway_axis_counts$mirna_mature_id == miR] <- collapse_unique(numeric_cols, 20)
      }
    }
  }
}

pathway_axis_counts$pathway_status <- ifelse(
  pathway_axis_counts$pathway_n_supported_axes_q_le_0_10 > 0,
  "axis_support_detected",
  "no_independent_axis_support_detected"
)

validation_status <- "not_available_or_not_run"
validation_status <- NA_character_

if (nrow(validation_qc) > 0) {
  validation_status <- get_value(validation_qc[1, , drop = FALSE], c("status", "overall_status", "status"))
  validation_status <- ifelse(
    is.na(validation_status),
    "available_without_status",
    validation_status
  )
}

metformin_status <- "contextual_only_or_not_available"
metformin_status <- NA_character_
metformin_resolution_status <- NA_character_

if (nrow(metformin_qc) > 0) {
  metformin_status <- get_value(metformin_qc[1, , drop = FALSE], c("status", "overall_status", "status"))
}

if (nrow(metformin_resolution_qc) > 0) {
  metformin_resolution_status <- get_value(metformin_resolution_qc[1, , drop = FALSE], c("status", "overall_status", "status"))

  if (!is.na(metformin_resolution_status) &&
      grepl("^GO_", metformin_resolution_status)) {
    metformin_status <- "candidate_target_level_reversal_possible"
  } else if (!is.na(metformin_resolution_status) &&
    metformin_status <- "contextual_only_no_resolved_metformin_overlay"
  } else {
    metformin_status <- metformin_resolution_status
  }
} else if (!is.na(metformin_status)) {
  metformin_status <- metformin_status
}

EV_layer_status <- if (nrow(EV_status) > 0) {
  get_value(EV_status[1, , drop = FALSE], c("EV_layer_final_status", "status", "status"))
} else {
  "missing"
}

cross_layer_status <- if (nrow(cross_status) > 0) {
  get_value(cross_status[1, , drop = FALSE], c("final_comparative_status", "status", "status"))
} else {
  "missing"
}

feature_rows <- lapply(panel_miRNAs, function(miR) {
  locked_row <- row_by_mirna(locked_panel, miR)
  meta_row <- row_by_mirna(miRNA_meta_core, miR)
  target_row <- row_by_mirna(target_summary, miR)
  ev_row <- row_by_mirna(EV_candidate, miR)
  cross_row <- row_by_mirna(cross_candidate, miR, candidates = c("human_miRNA_id", "mirna_mature_id", "miRNA", "mirna"))

  path_row <- pathway_axis_counts[pathway_axis_counts$mirna_mature_id == miR, , drop = FALSE]

  disease_strict <- miR %in% strict_ids
  disease_k <- get_int(meta_row, c("k_studies", "n_studies", "k", "n_cohorts"), NA_integer_)
  disease_direction <- get_value(meta_row, c("direction", "meta_direction", "direction_RE", "consensus_direction", "miRNA_direction"), NA_character_)
  disease_fdr <- get_num(meta_row, c("FDR_RE", "FDR", "adj.P.Val", "padj", "q_value", "meta_FDR"), NA_real_)

  disease_status <- if (disease_strict) {
    "strict_clean_T2D_meta"
  } else if (nrow(meta_row) > 0) {
    "present_in_clean_core_meta_not_strict"
  } else {
    "missing_from_clean_meta"
  }

  target_total <- get_int(target_row, c(
    "n_validated_targets_in_clean_mRNA_meta",
    "n_validated_targets_current_meta",
    "n_targets_current_meta",
    "n_target_pairs",
    "n_integrated_pairs"
  ), NA_integer_)

  target_anti <- get_int(target_row, c(
    "n_anti_correlated_targets",
    "n_anticorrelated_targets",
    "n_anti_correlated_orgHs_pairs",
    "n_anticorrelated_orgHs_pairs"
  ), NA_integer_)

  target_strict <- get_int(target_row, c(
    "n_anti_correlated_strict_mRNA_targets",
    "n_anticorrelated_strict_mRNA_targets",
    "n_strict_mRNA_targets",
    "n_strict_targets"
  ), NA_integer_)

  target_support <- get_value(target_row, c(
    "target_support",
    "target_support_level",
    "support",
    "target_support_category"
  ), NA_character_)

  if (is.na(target_support)) {
    if (!is.na(target_strict) && target_strict >= 20) {
      target_support <- "strong"
    } else if (!is.na(target_anti) && target_anti >= 20) {
      target_support <- "moderate"
    } else if (!is.na(target_anti) && target_anti > 0) {
      target_support <- "weak"
    } else {
      target_support <- "missing_or_absent"
    }
  }

  pathway_n_axes <- if (nrow(path_row) > 0) path_row$pathway_n_supported_axes_q_le_0_10[1] else 0L
  pathway_axes <- if (nrow(path_row) > 0) path_row$pathway_supported_axes[1] else NA_character_
  pathway_status <- if (nrow(path_row) > 0) path_row$pathway_status[1] else "missing"

  exocarta_support <- get_bool(ev_row, c("ExoCarta_support", "ExoCarta_supported_claim_allowed"), FALSE)
  local_ev <- get_bool(ev_row, c("local_EV_evidence", "local_EV_evidence_exact_detected"), FALSE)
  multi_ev <- get_bool(ev_row, c("multi_database_EV_support", "multi_database_EV_claim_allowed"), FALSE)
  direct_msc_context_ev <- get_bool(ev_row, c("direct_MSC_EV_panel_support", "direct_MSC_EV_support"), FALSE)
  ev_candidate_status <- get_value(ev_row, c("EV_layer_status", "EV_claim_level"), "missing")

  cross_recommended <- get_bool(cross_row, c("recommended_for_assay", "recommended_for_animal_assay"), FALSE)
  cross_flag <- get_value(cross_row, c("priority_index_flag", "final_comparative_status"), "missing")
  experimental_counterpart <- get_value(cross_row, c("experimental_miRNA_id", "animal_miRNA_id"), NA_character_)
  experimental_action <- get_value(cross_row, c("experimental_panel_action", "assay_label"), NA_character_)

  disease_layer_score_hint <- ifelse(disease_strict, 1, ifelse(nrow(meta_row) > 0, 0.5, 0))
  target_layer_score_hint <- ifelse(target_support == "strong", 1, ifelse(target_support == "moderate", 0.7, ifelse(target_support == "weak", 0.3, 0)))
  pathway_layer_score_hint <- ifelse(pathway_n_axes >= 3, 1, ifelse(pathway_n_axes >= 1, 0.6, 0))
  ev_layer_score_hint <- ifelse(exocarta_support && local_ev, 0.8, ifelse(exocarta_support || local_ev, 0.4, 0))
  validation_layer_score_hint <- NA_real_
  metformin_layer_score_hint <- ifelse(grepl("contextual_only", metformin_status), 0.2, ifelse(grepl("^GO_|possible", metformin_status), 0.6, 0))
  comparative_layer_score_hint <- ifelse(cross_recommended, 1, 0)

  data.frame(
    mirna_mature_id = miR,

    panel_role = get_value(locked_row, c("locked_panel_role", "panel_role", "candidate_role", "role", "final_role"), NA_character_),
    panel_status = get_value(locked_row, c("panel_status", "locked_status", "include_status", "status"), NA_character_),

    disease_meta_status = disease_status,
    disease_meta_strict = disease_strict,
    disease_meta_k_studies = disease_k,
    disease_meta_direction = disease_direction,
    disease_meta_FDR = disease_fdr,

    target_network_status = target_support,
    target_total_validated_or_integrated = target_total,
    target_anticorrelated = target_anti,
    target_anticorrelated_strict_mRNA = target_strict,

    pathway_axis_status = pathway_status,
    pathway_n_supported_axes_q_le_0_10 = pathway_n_axes,
    pathway_supported_axes = pathway_axes,

    EV_layer_status = ev_candidate_status,
    EV_layer_panel_status = EV_layer_status,
    EV_ExoCarta_support = exocarta_support,
    EV_local_evidence = local_ev,
    EV_multi_database_support = multi_ev,
    EV_direct_MSC_EV_panel_support = direct_msc_context_ev,

    validation_layer_status = validation_status,
    validation_status = validation_status,

    metformin_layer_status = metformin_status,
    metformin_audit_status = metformin_status,
    metformin_resolution_status = metformin_resolution_status,

    comparative_layer_status = cross_flag,
    comparative_panel_status = cross_layer_status,
    experimental_counterpart = experimental_counterpart,
    experimental_panel_action = experimental_action,
    recommended_for_assay = cross_recommended,

    disease_layer_score_hint = disease_layer_score_hint,
    target_layer_score_hint = target_layer_score_hint,
    pathway_layer_score_hint = pathway_layer_score_hint,
    EV_layer_score_hint = ev_layer_score_hint,
    validation_layer_score_hint = validation_layer_score_hint,
    metformin_layer_score_hint = metformin_layer_score_hint,
    comparative_layer_score_hint = comparative_layer_score_hint,

    scoring_note = "Score hints are descriptive inputs for Step 6B; final weighted score is not computed here.",

    stringsAsFactors = FALSE
  )
})

feature_matrix <- do.call(rbind, feature_rows)

layer_status <- data.frame(
  layer = c(
    "disease_meta",
    "target_network",
    "pathway_axis",
    "EV",
    "validation",
    "metformin",
    "comparative_experimental"
  ),
  status = c(
    ifelse(all(feature_matrix$disease_meta_strict), "go_strict_clean_meta_all_candidates", "partial_or_missing_clean_meta"),
    ifelse(all(feature_matrix$target_network_status %in% c("strong", "moderate", "weak")), "go_target_network_available", "partial_or_missing_target_network"),
    ifelse(any(feature_matrix$pathway_n_supported_axes_q_le_0_10 > 0), "go_or_conditional_pathway_axis_available", "no_pathway_axis_support"),
    EV_layer_status,
    validation_status,
    metformin_status,
    cross_layer_status
  ),
  scoring_implication = c(
    "eligible_for_positive_weight",
    "eligible_for_positive_weight_with_target_count_scaling",
    "eligible_for_positive_weight_but_low_input_candidates_should_not_be_overclaimed",
    "positive_but_limited_no_direct_MSC_EV_validation",
    "contextual_low_weight_unless_resolved_DE_overlay_exists",
    "candidate_specific_weight; experimental_transfer_penalty_for_nontransferable_candidates"
  ),
  stringsAsFactors = FALSE
)

n_candidates <- nrow(feature_matrix)
n_all_expected <- sum(expected_panel %in% feature_matrix$mirna_mature_id)
n_disease_strict <- sum(feature_matrix$disease_meta_strict, na.rm = TRUE)
n_target_any <- sum(!is.na(feature_matrix$target_anticorrelated) & feature_matrix$target_anticorrelated > 0, na.rm = TRUE)
n_pathway_any <- sum(feature_matrix$pathway_n_supported_axes_q_le_0_10 > 0, na.rm = TRUE)
n_ev_exocarta <- sum(feature_matrix$EV_ExoCarta_support, na.rm = TRUE)
n_cross_go <- sum(feature_matrix$recommended_for_assay, na.rm = TRUE)

critical_inputs_ok <- !any(critical_missing)

if (!critical_inputs_ok) {
} else if (n_disease_strict < n_candidates || n_target_any < n_candidates) {
} else if (
  n_cross_go < n_candidates
) {
}

qc <- data.frame(
  audit_version = "v1",
  timestamp = as.character(Sys.time()),
  project_root = project_root,
  n_input_files_checked = nrow(input_inventory),
  n_required_inputs = sum(input_inventory$required),
  n_required_missing_or_unreadable = sum(critical_missing),
  n_candidates = n_candidates,
  n_expected_panel_detected = n_all_expected,
  n_disease_strict_candidates = n_disease_strict,
  n_candidates_with_anticorrelated_targets = n_target_any,
  n_candidates_with_pathway_axis_support = n_pathway_any,
  n_candidates_with_ExoCarta_support = n_ev_exocarta,
  validation_layer_status = validation_status,
  metformin_layer_status = metformin_status,
  comparative_panel_status = cross_layer_status,
  n_candidates_recommended_for_assay = n_cross_go,
  status = status,
  status_reason = ifelse(
    "all_major_required_layers_available",
    ifelse(
      ifelse(
        "some_candidate_level_required_support_is_weak_or_missing",
        "critical_inputs_missing_or_unreadable"
      )
    )
  ),
  interpretation_boundary = "Candidate interpretation must preserve contextual and unavailable evidence flags; missing validation and contextual metformin evidence must not be converted into confirmatory evidence.",
    stringsAsFactors = FALSE
)

inventory_out <- file.path(out_dir, "T2D_miRNA_multilayer_input_inventory_v1.csv")
feature_out <- file.path(out_dir, "T2D_miRNA_multilayer_feature_matrix_v1.csv")
layer_out <- file.path(out_dir, "T2D_miRNA_multilayer_layer_status_v1.csv")
qc_out <- file.path(out_dir, "T2D_miRNA_multilayer_feature_matrix_QC_v1.csv")

utils::write.csv(input_inventory, inventory_out, row.names = FALSE)
utils::write.csv(feature_matrix, feature_out, row.names = FALSE)
utils::write.csv(layer_status, layer_out, row.names = FALSE)
utils::write.csv(qc, qc_out, row.names = FALSE)
