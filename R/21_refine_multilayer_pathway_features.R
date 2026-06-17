options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  if (!requireNamespace("here", quietly = TRUE)) stop("Missing package: here")
})

project_root <- here::here()

integration_dir <- file.path(project_root, "results", "tables", "integration")
pathway_dir <- file.path(project_root, "results", "tables", "pathway")
log_dir <- file.path(project_root, "logs")
backup_dir <- file.path(project_root, "metadata", "backups")

dir.create(integration_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(backup_dir, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(log_dir, "repair_multilayer_pathway_features_v1.txt")
sink(log_file, split = TRUE)
on.exit(sink(), add = TRUE)

expected_panel <- c(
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

target_set_id <- function(x) {
  x <- normalize_mirna(x)
  gsub("-", "_", x, fixed = TRUE)
}

find_col <- function(dat, candidates) {
  if (nrow(dat) == 0 && ncol(dat) == 0) return(NA_character_)
  hit <- candidates[candidates %in% colnames(dat)]
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

num_or_na <- function(x) {
  suppressWarnings(as.numeric(x))
}

bool_from_text <- function(x) {
  z <- tolower(clean_chr(x))
  out <- rep(FALSE, length(z))
  out[z %in% c("true", "t", "yes", "y", "1")] <- TRUE
  out
}

feature_path <- file.path(integration_dir, "T2D_miRNA_multilayer_feature_matrix_v1.csv")
layer_status_path <- file.path(integration_dir, "T2D_miRNA_multilayer_layer_status_v1.csv")
feature_qc_path <- file.path(integration_dir, "T2D_miRNA_multilayer_feature_matrix_QC_v1.csv")

axis_summary_path <- file.path(pathway_dir, "clean_T2D_core_axes_summary_v1.csv")
axis_tagging_qc_path <- file.path(pathway_dir, "clean_T2D_pathway_axis_tagging_QC_v1.csv")

feature <- read_csv_required(feature_path)
layer_status <- read_csv_required(layer_status_path)
feature_qc <- read_csv_required(feature_qc_path)

axis_summary <- read_csv_required(axis_summary_path)
axis_tagging_qc <- read_csv_optional(axis_tagging_qc_path)

required_feature_cols <- c(
  "mirna_mature_id",
  "target_anticorrelated",
  "target_anticorrelated_strict_mRNA",
  "pathway_axis_status",
  "pathway_n_supported_axes_q_le_0_10",
  "pathway_supported_axes",
  "pathway_layer_score_hint"
)

missing_feature_cols <- setdiff(required_feature_cols, colnames(feature))
if (length(missing_feature_cols) > 0) {
  stop("Feature matrix missing required columns: ", paste(missing_feature_cols, collapse = "; "))
}

target_col <- find_col(axis_summary, c("target_set", "miRNA_target_set", "mirna_target_set"))
axis_id_col <- find_col(axis_summary, c("axis_id", "axis_label"))
axis_label_col <- find_col(axis_summary, c("axis_label", "axis_id"))
p_col <- find_col(axis_summary, c("best_p_adjust_axis", "best_p.adjust_axis", "p.adjust", "p_adjust", "q_value"))
n_terms_col <- find_col(axis_summary, c("n_terms_q_le_0.10_axis", "n_terms_q_le_0_10_axis", "n_terms", "n_axis_terms"))

if (is.na(target_col)) stop("Axis summary missing target_set-like column.")
if (is.na(axis_id_col)) stop("Axis summary missing axis_id/axis_label-like column.")

feature$mirna_mature_id <- normalize_mirna(feature$mirna_mature_id)

missing_panel <- setdiff(expected_panel, feature$mirna_mature_id)
if (length(missing_panel) > 0) {
  stop("Feature matrix missing expected candidates: ", paste(missing_panel, collapse = "; "))
}

axis_summary$.__target_set <- clean_chr(axis_summary[[target_col]])

stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")

feature_backup <- file.path(
  backup_dir,
  paste0("T2D_miRNA_multilayer_feature_matrix_v1_BACKUP_before_pathway_repair_", stamp, ".csv")
)

layer_backup <- file.path(
  backup_dir,
  paste0("T2D_miRNA_multilayer_layer_status_v1_BACKUP_before_pathway_repair_", stamp, ".csv")
)

feature_qc_backup <- file.path(
  backup_dir,
  paste0("T2D_miRNA_multilayer_feature_matrix_QC_v1_BACKUP_before_pathway_repair_", stamp, ".csv")
)

utils::write.csv(feature, feature_backup, row.names = FALSE)
utils::write.csv(layer_status, layer_backup, row.names = FALSE)
utils::write.csv(feature_qc, feature_qc_backup, row.names = FALSE)

repair_rows <- list()

for (miR in expected_panel) {
  old <- feature[feature$mirna_mature_id == miR, , drop = FALSE]
  if (nrow(old) != 1) stop("Expected exactly one feature row for ", miR)

  ts <- target_set_id(miR)

  direct_axis <- axis_summary[
    axis_summary$.__target_set == ts,
    ,
    drop = FALSE
  ]

  target_total <- suppressWarnings(as.integer(old$target_anticorrelated[1]))
  strict_target_total <- suppressWarnings(as.integer(old$target_anticorrelated_strict_mRNA[1]))

  low_input_candidate <- !is.na(target_total) && target_total < 10

  n_axes <- 0L
  axis_ids <- NA_character_
  axis_labels <- NA_character_
  best_p <- NA_real_
  n_terms_total <- NA_integer_

  if (nrow(direct_axis) > 0 && !low_input_candidate) {
    axis_values <- unique(clean_chr(direct_axis[[axis_id_col]]))
    axis_values <- axis_values[!is.na(axis_values)]

    n_axes <- length(axis_values)
    axis_ids <- collapse_unique(axis_values, 30)

    if (!is.na(axis_label_col)) {
      axis_labels <- collapse_unique(direct_axis[[axis_label_col]], 30)
    }

    if (!is.na(p_col)) {
      pvals <- suppressWarnings(as.numeric(direct_axis[[p_col]]))
      pvals <- pvals[!is.na(pvals)]
      if (length(pvals) > 0) best_p <- min(pvals)
    }

    if (!is.na(n_terms_col)) {
      nt <- suppressWarnings(as.integer(direct_axis[[n_terms_col]]))
      nt <- nt[!is.na(nt)]
      if (length(nt) > 0) n_terms_total <- sum(nt)
    }
  }

  if (nrow(direct_axis) > 0 && low_input_candidate) {
    status <- "low_input_candidate_axis_not_claimed"
    score_hint <- 0
    note <- "Direct axis rows exist but target count is below minimum; no independent pathway claim allowed."
  } else if (nrow(direct_axis) == 0 && low_input_candidate) {
    status <- "low_input_no_independent_axis_claim"
    score_hint <- 0
    note <- "No candidate-level q<=0.10 axis support; low target count prevents independent enrichment claim."
  } else if (n_axes >= 3) {
    status <- "candidate_level_axis_support"
    score_hint <- 1
    note <- "Candidate-level axis support from clean axis summary."
  } else if (n_axes >= 1) {
    status <- "limited_candidate_level_axis_support"
    score_hint <- 0.6
    note <- "Limited candidate-level axis support from clean axis summary."
  } else {
    status <- "no_candidate_level_axis_support"
    score_hint <- 0
    note <- "No candidate-level q<=0.10 axis support in clean axis summary."
  }

  repair_rows[[miR]] <- data.frame(
    mirna_mature_id = miR,
    old_pathway_axis_status = old$pathway_axis_status[1],
    old_pathway_n_supported_axes_q_le_0_10 = old$pathway_n_supported_axes_q_le_0_10[1],
    old_pathway_supported_axes = old$pathway_supported_axes[1],
    old_pathway_layer_score_hint = old$pathway_layer_score_hint[1],

    direct_target_set_id = ts,
    direct_axis_rows_in_authoritative_summary = nrow(direct_axis),
    target_anticorrelated = target_total,
    target_anticorrelated_strict_mRNA = strict_target_total,
    low_input_candidate = low_input_candidate,

    repaired_pathway_axis_status = status,
    repaired_pathway_n_supported_axes_q_le_0_10 = n_axes,
    repaired_pathway_supported_axes = axis_ids,
    repaired_pathway_axis_labels = axis_labels,
    repaired_pathway_best_axis_p_adjust = best_p,
    repaired_pathway_n_terms_total = n_terms_total,
    repaired_pathway_layer_score_hint = score_hint,
    repair_note = note,

    stringsAsFactors = FALSE
  )

  idx <- which(feature$mirna_mature_id == miR)

  feature$pathway_axis_status[idx] <- status
  feature$pathway_n_supported_axes_q_le_0_10[idx] <- n_axes
  feature$pathway_supported_axes[idx] <- axis_ids
  feature$pathway_layer_score_hint[idx] <- score_hint
}

repair_audit <- do.call(rbind, repair_rows)

n_axis_any <- sum(feature$pathway_n_supported_axes_q_le_0_10 > 0, na.rm = TRUE)
n_low_input_blocked <- sum(repair_audit$low_input_candidate & repair_audit$repaired_pathway_n_supported_axes_q_le_0_10 == 0, na.rm = TRUE)

pathway_layer_status <- if (n_axis_any >= 2 && n_low_input_blocked > 0) {
  "go_primary_candidates_pathway_axis_supported_low_input_candidate_not_claimed"
} else if (n_axis_any >= 2) {
  "go_primary_candidates_pathway_axis_supported"
} else if (n_axis_any >= 1) {
  "conditional_limited_pathway_axis_support"
} else {
  "no_candidate_level_pathway_axis_support"
}

if ("layer" %in% colnames(layer_status) && "status" %in% colnames(layer_status)) {
  layer_status$status[layer_status$layer == "pathway_axis"] <- pathway_layer_status

  if ("scoring_implication" %in% colnames(layer_status)) {
    layer_status$scoring_implication[layer_status$layer == "pathway_axis"] <-
      "candidate-level weight only; low-input candidates receive no independent pathway score"
  }
}

if ("n_candidates_with_pathway_axis_support" %in% colnames(feature_qc)) {
  feature_qc$n_candidates_with_pathway_axis_support[1] <- n_axis_any
}

feature_qc$pathway_repair_applied <- TRUE
feature_qc$pathway_repair_low_input_candidates_blocked <- n_low_input_blocked
feature_qc$pathway_repair_status <- ifelse(
  n_axis_any >= 2,
  "conditional_support_REVIEW_PATHWAY_LAYER_BEFORE_SCORING"
)

feature_qc$pathway_repair_reason <- ifelse(
  n_low_input_blocked > 0,
  "primary_candidates_retain_candidate_level_axis_support_low_input_candidate_not_scored_for_independent_pathway",
  "candidate_level_pathway_features_recomputed_from_authoritative_axis_summary"
)

if ("status" %in% colnames(feature_qc)) {
  feature_qc$status[1] <- ifelse(
    n_axis_any >= 2,
  )
}

if ("interpretation_boundary" %in% colnames(feature_qc)) {
  feature_qc$interpretation_boundary[1] <- paste(
    "Pathway features were repaired using candidate-level axis rows only.",
    "Combined-panel axes must not be copied to low-input candidates.",
    "Independent validation remains unavailable, and metformin-related evidence remains contextual only."
      )
}

repair_audit_out <- file.path(integration_dir, "T2D_miRNA_multilayer_pathway_feature_repair_audit_v1.csv")
repair_qc_out <- file.path(integration_dir, "T2D_miRNA_multilayer_pathway_feature_repair_QC_v1.csv")

repair_qc <- data.frame(
  audit_version = "v1",
  timestamp = as.character(Sys.time()),
  project_root = project_root,
  n_candidates_checked = length(expected_panel),
  n_candidates_with_candidate_level_axis_support = n_axis_any,
  n_low_input_candidates_blocked_from_independent_pathway_claim = n_low_input_blocked,
  repaired_pathway_layer_status = pathway_layer_status,
  feature_matrix_overwritten = TRUE,
  feature_matrix_backup = feature_backup,
  layer_status_backup = layer_backup,
  feature_qc_backup = feature_qc_backup,
  status = ifelse(
    n_axis_any >= 2,
    "conditional_support_REVIEW_PATHWAY_LAYER_BEFORE_SCORING"
  ),
  status_reason = ifelse(
    n_axis_any >= 2,
    "primary_candidates_have_candidate_level_axis_support_low_input_candidate_not_overclaimed",
    "insufficient_candidate_level_axis_support_after_repair"
  ),
  stringsAsFactors = FALSE
)

utils::write.csv(feature, feature_path, row.names = FALSE)
utils::write.csv(layer_status, layer_status_path, row.names = FALSE)
utils::write.csv(feature_qc, feature_qc_path, row.names = FALSE)
utils::write.csv(repair_audit, repair_audit_out, row.names = FALSE)
utils::write.csv(repair_qc, repair_qc_out, row.names = FALSE)
