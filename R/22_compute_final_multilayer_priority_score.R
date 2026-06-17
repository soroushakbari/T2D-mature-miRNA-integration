options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  if (!requireNamespace("here", quietly = TRUE)) stop("Missing package: here")
})

project_root <- here::here()

in_dir <- file.path(project_root, "results", "tables", "integration")
out_dir <- in_dir
log_dir <- file.path(project_root, "logs")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(log_dir, "compute_final_multilayer_priority_score_v1.txt")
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

clean_chr <- function(x) {
  x <- as.character(x)
  x <- iconv(x, from = "", to = "UTF-8", sub = "byte")
  x <- trimws(x)
  x[x %in% c("", "NA", "NaN", "NULL", "null", "None")] <- NA_character_
  x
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

collapse_unique <- function(x, max_n = 20) {
  x <- unique(clean_chr(x))
  x <- x[!is.na(x)]

  if (length(x) == 0) return(NA_character_)
  if (length(x) > max_n) return(paste0(paste(head(x, max_n), collapse = "; "), "; ..."))

  paste(x, collapse = "; ")
}

as_bool <- function(x) {
  if (is.logical(x)) return(x)

  z <- tolower(clean_chr(x))
  out <- rep(FALSE, length(z))
  out[z %in% c("true", "t", "yes", "y", "1")] <- TRUE
  out
}

as_num <- function(x, default = NA_real_) {
  z <- suppressWarnings(as.numeric(x))
  z <- z[!is.na(z)]
  if (length(z) == 0) return(default)
  z[1]
}

clip01 <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x[is.na(x)] <- 0
  pmin(pmax(x, 0), 1)
}

required_cols_present <- function(dat, cols) {
  missing <- setdiff(cols, colnames(dat))
  if (length(missing) > 0) {
    stop("Missing required columns: ", paste(missing, collapse = "; "))
  }
  TRUE
}

score_target_network <- function(status, strict_n, anti_n) {
  status <- tolower(clean_chr(status))

  if (!is.na(status) && grepl("strong", status)) return(1.00)
  if (!is.na(status) && grepl("moderate", status)) return(0.70)
  if (!is.na(status) && grepl("weak", status)) return(0.25)

  strict_n <- suppressWarnings(as.numeric(strict_n))
  anti_n <- suppressWarnings(as.numeric(anti_n))

  if (!is.na(strict_n) && strict_n >= 20) return(1.00)
  if (!is.na(anti_n) && anti_n >= 20) return(0.70)
  if (!is.na(anti_n) && anti_n > 0) return(0.25)

  0
}

score_validation <- function(status) {
  status <- tolower(clean_chr(status))

  if (is.na(status)) return(0)
  if (grepl("conditional", status, perl = TRUE)) return(0.50)
  if (grepl("^go|validated|positive", status, perl = TRUE)) return(1.00)

  0
}

score_metformin <- function(status, audit_status, resolution_status) {
  text <- tolower(paste(clean_chr(c(status, audit_status, resolution_status)), collapse = " | "))

  if (grepl("direct.*mirna.*metformin|mirna.*metformin.*overlay.*possible", text, perl = TRUE)) return(1.00)
  if (grepl("contextual_only|label_review|required|not_ready|no_resolved", text, perl = TRUE)) return(0.20)

  0.20
}

score_ev <- function(exocarta, local_ev, multi_db, direct_msc_context) {
  exocarta <- isTRUE(as_bool(exocarta)[1])
  local_ev <- isTRUE(as_bool(local_ev)[1])
  multi_db <- isTRUE(as_bool(multi_db)[1])
  direct_msc_context <- isTRUE(as_bool(direct_msc_context)[1])

  if (direct_msc_context && multi_db) return(1.00)
  if (multi_db) return(0.90)
  if (exocarta && local_ev) return(0.80)
  if (exocarta || local_ev) return(0.40)

  0
}

score_comparative <- function(recommended) {
  if (isTRUE(as_bool(recommended)[1])) return(1)
  0
}

score_pathway <- function(status, hint, n_axes) {
  status <- tolower(clean_chr(status))
  hint <- suppressWarnings(as.numeric(hint))
  n_axes <- suppressWarnings(as.numeric(n_axes))

  if (!is.na(status) && grepl("low_input|not_claimed|no_independent", status, perl = TRUE)) return(0)

  if (!is.na(hint)) return(clip01(hint))

  if (!is.na(n_axes) && n_axes >= 3) return(1)
  if (!is.na(n_axes) && n_axes >= 1) return(0.60)

  0
}

feature_path <- file.path(in_dir, "T2D_miRNA_multilayer_feature_matrix_v1.csv")
layer_status_path <- file.path(in_dir, "T2D_miRNA_multilayer_layer_status_v1.csv")
repair_qc_path <- file.path(in_dir, "T2D_miRNA_multilayer_pathway_feature_repair_QC_v1.csv")

feature <- read_csv_required(feature_path)
layer_status <- read_csv_required(layer_status_path)
repair_qc <- read_csv_required(repair_qc_path)

required_cols_present(
  feature,
  c(
    "mirna_mature_id",
    "disease_meta_strict",
    "target_network_status",
    "target_anticorrelated",
    "target_anticorrelated_strict_mRNA",
    "pathway_axis_status",
    "pathway_n_supported_axes_q_le_0_10",
    "pathway_layer_score_hint",
    "EV_ExoCarta_support",
    "EV_local_evidence",
    "EV_multi_database_support",
    "EV_direct_MSC_EV_panel_support",
    "validation_layer_status",
    "metformin_layer_status",
    "metformin_audit_status",
    "metformin_resolution_status",
    "recommended_for_assay",
    "comparative_layer_status",
    "comparative_panel_status"
  )
)

feature$mirna_mature_id <- normalize_mirna(feature$mirna_mature_id)

missing_panel <- setdiff(expected_panel, feature$mirna_mature_id)
if (length(missing_panel) > 0) {
  stop("Feature matrix missing expected candidates: ", paste(missing_panel, collapse = "; "))
}

feature <- feature[match(expected_panel, feature$mirna_mature_id), , drop = FALSE]

component_matrix <- data.frame(
  mirna_mature_id = feature$mirna_mature_id,

  disease_meta_component = ifelse(as_bool(feature$disease_meta_strict), 1.00, 0.50),

  target_network_component = mapply(
    score_target_network,
    feature$target_network_status,
    feature$target_anticorrelated_strict_mRNA,
    feature$target_anticorrelated
  ),

  pathway_axis_component = mapply(
    score_pathway,
    feature$pathway_axis_status,
    feature$pathway_layer_score_hint,
    feature$pathway_n_supported_axes_q_le_0_10
  ),

  EV_component = mapply(
    score_ev,
    feature$EV_ExoCarta_support,
    feature$EV_local_evidence,
    feature$EV_multi_database_support,
    feature$EV_direct_MSC_EV_panel_support
  ),

  validation_component = vapply(
    feature$validation_layer_status,
    score_validation,
    numeric(1)
  ),

  metformin_component = mapply(
    score_metformin,
    feature$metformin_layer_status,
    feature$metformin_audit_status,
    feature$metformin_resolution_status
  ),

  comparative_experimental_component = vapply(
    feature$recommended_for_assay,
    score_comparative,
    numeric(1)
  ),

  stringsAsFactors = FALSE
)

component_cols <- setdiff(colnames(component_matrix), "mirna_mature_id")
for (cc in component_cols) {
  component_matrix[[cc]] <- clip01(component_matrix[[cc]])
}

weights <- data.frame(
  score_profile = c(
    rep("manuscript_evidence", 7),
    rep("experimental_translation_adjusted", 7)
  ),
  layer = rep(
    c(
      "disease_meta",
      "target_network",
      "pathway_axis",
      "EV",
      "validation",
      "metformin",
      "comparative_experimental"
    ),
    2
  ),
  weight_points = c(

    30, 25, 18, 15, 7, 5, 0,

    20, 20, 15, 10, 5, 5, 25
  ),
  weight_reason = c(
    "Strict clean T2D miRNA meta-analysis is the discovery backbone.",
    "Anti-correlated target-supported network is a core mechanistic layer.",
    "Candidate-level pathway/axis support adds biological interpretability.",
    "EV support contributes translational compatibility but is not MSC-EV validation.",
    "Validation is absent in current outputs and should contribute zero unless available.",
    "Metformin is contextual-only unless a resolved overlay exists.",
    "Rat comparative transfer is not part of primary human manuscript score.",

    "Disease association remains important for rat translation but is not sufficient.",
    "Target support remains important for translation.",
    "Pathway support remains useful but must not recovery weak candidates alone.",
    "EV compatibility is useful but not direct MSC-EV validation.",
    "Validation is absent in current outputs and should contribute zero unless available.",
    "Metformin is contextual-only unless a resolved overlay exists.",
    "Rat experimental_assay feasibility strongly affects downstream translation score."
  ),
  stringsAsFactors = FALSE
)

weight_sums <- aggregate(weight_points ~ score_profile, data = weights, sum)

if (any(weight_sums$weight_points != 100)) {
  stop("Each score profile must sum to 100 points.")
}

component_lookup <- c(
  disease_meta = "disease_meta_component",
  target_network = "target_network_component",
  pathway_axis = "pathway_axis_component",
  EV = "EV_component",
  validation = "validation_component",
  metformin = "metformin_component",
  comparative_experimental = "comparative_experimental_component"
)

contrib_rows <- list()

for (i in seq_len(nrow(weights))) {
  profile <- weights$score_profile[i]
  layer <- weights$layer[i]
  weight <- weights$weight_points[i]
  component_col <- component_lookup[[layer]]

  for (j in seq_len(nrow(component_matrix))) {
    miR <- component_matrix$mirna_mature_id[j]
    norm_score <- component_matrix[[component_col]][j]
    points <- norm_score * weight

    contrib_rows[[length(contrib_rows) + 1L]] <- data.frame(
      mirna_mature_id = miR,
      score_profile = profile,
      layer = layer,
      normalized_layer_score = norm_score,
      weight_points = weight,
      contribution_points = points,
      stringsAsFactors = FALSE
    )
  }
}

contrib_long <- do.call(rbind, contrib_rows)

score_profiles <- unique(weights$score_profile)

score_wide <- data.frame(
  mirna_mature_id = component_matrix$mirna_mature_id,
  stringsAsFactors = FALSE
)

for (profile in score_profiles) {
  sub <- contrib_long[contrib_long$score_profile == profile, , drop = FALSE]
  totals <- aggregate(contribution_points ~ mirna_mature_id, data = sub, sum)
  colname <- paste0(profile, "_score_100")

  score_wide[[colname]] <- totals$contribution_points[match(score_wide$mirna_mature_id, totals$mirna_mature_id)]

  rank_col <- paste0(profile, "_rank")
  score_wide[[rank_col]] <- rank(-score_wide[[colname]], ties.method = "min")
}

final_index <- merge(feature, component_matrix, by = "mirna_mature_id", all.x = TRUE, sort = FALSE)
final_index <- merge(final_index, score_wide, by = "mirna_mature_id", all.x = TRUE, sort = FALSE)

final_index$primary_score_profile <- "manuscript_evidence"
final_index$primary_priority_score_100 <- final_index$manuscript_evidence_score_100
final_index$primary_priority_rank <- final_index$manuscript_evidence_rank

final_index$translation_adjusted_score_100 <- final_index$experimental_translation_adjusted_score_100
final_index$translation_adjusted_rank <- final_index$experimental_translation_adjusted_rank

final_index$score_interpretation <- "Priority score is evidence-weighted ranking, not diagnostic accuracy, validation probability, or proof of mechanism."

final_index$major_limitations_flag <- paste(
  ifelse(final_index$validation_component == 0, "validation_absent", NA),
  ifelse(final_index$metformin_component <= 0.2, "metformin_contextual_only", NA),
  ifelse(final_index$pathway_axis_component == 0, "no_independent_pathway_score", NA),
  sep = "; "
)

final_index$major_limitations_flag <- gsub("NA; |; NA|NA", "", final_index$major_limitations_flag)
final_index$major_limitations_flag[final_index$major_limitations_flag == ""] <- NA_character_

final_index$priority_interpretation <- ifelse(
  final_index$primary_priority_rank == 1,
  "top_human_manuscript_priority",
  ifelse(
    final_index$primary_priority_rank == 2,
    "high_human_manuscript_priority",
    "conditional_or_exploratory_priority"
  )
)

final_index$experimental_translation_interpretation <- ifelse(
  final_index$recommended_for_assay == TRUE,
  "direct_assay_counterpart_supported",
  "not_recommended_for_direct_assay_transfer"
)

final_index <- final_index[order(final_index$primary_priority_rank, -final_index$primary_priority_score_100), , drop = FALSE]

num_cols <- colnames(final_index)[vapply(final_index, is.numeric, logical(1))]
for (cc in num_cols) {
  final_index[[cc]] <- round(final_index[[cc]], 4)
}

contrib_long$contribution_points <- round(contrib_long$contribution_points, 4)
contrib_long$normalized_layer_score <- round(contrib_long$normalized_layer_score, 4)

n_candidates <- nrow(final_index)
n_validation_zero <- sum(final_index$validation_component == 0, na.rm = TRUE)
n_metformin_contextual <- sum(final_index$metformin_component <= 0.2, na.rm = TRUE)
n_experimental_transferable <- sum(final_index$comparative_experimental_component == 1, na.rm = TRUE)
n_no_pathway <- sum(final_index$pathway_axis_component == 0, na.rm = TRUE)

top_primary <- final_index$mirna_mature_id[which.min(final_index$primary_priority_rank)]
top_translation <- final_index$mirna_mature_id[which.min(final_index$translation_adjusted_rank)]

score_qc <- data.frame(
  audit_version = "v1",
  timestamp = as.character(Sys.time()),
  project_root = project_root,
  n_candidates_scored = n_candidates,
  n_score_profiles = length(score_profiles),
  score_profiles = paste(score_profiles, collapse = "; "),
  primary_score_profile = "manuscript_evidence",
  top_primary_candidate = top_primary,
  top_translation_adjusted_candidate = top_translation,
  n_candidates_with_validation_zero = n_validation_zero,
  n_candidates_with_metformin_contextual_low_score = n_metformin_contextual,
  n_candidates_recommended_for_assay = n_experimental_transferable,
  n_candidates_without_independent_pathway_score = n_no_pathway,
  pathway_repair_confirmed = ifelse(
    nrow(repair_qc) > 0 &&
      "status" %in% colnames(repair_qc) &&
    TRUE,
    FALSE
  ),
  interpretation_boundary = paste(
    "Scores preserve current limitations:",
    "validation absent;",
    "metformin contextual-only;",
    "EV support limited without direct MSC-EV validation;",
    "candidate interpretation limited to the human T2D evidence structure."
  ),
  stringsAsFactors = FALSE
)

final_out <- file.path(out_dir, "T2D_miRNA_priority_index_final_multilayer_v1.csv")
weights_out <- file.path(out_dir, "T2D_miRNA_priority_score_weights_v1.csv")
contrib_out <- file.path(out_dir, "T2D_miRNA_priority_score_layer_contributions_long_v1.csv")
qc_out <- file.path(out_dir, "T2D_miRNA_priority_index_final_multilayer_QC_v1.csv")

utils::write.csv(final_index, final_out, row.names = FALSE)
utils::write.csv(weights, weights_out, row.names = FALSE)
utils::write.csv(contrib_long, contrib_out, row.names = FALSE)
utils::write.csv(score_qc, qc_out, row.names = FALSE)
