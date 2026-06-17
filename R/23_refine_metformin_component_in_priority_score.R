options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  if (!requireNamespace("here", quietly = TRUE)) stop("Missing package: here")
})

project_root <- here::here()

in_dir <- file.path(project_root, "results", "tables", "integration")
backup_dir <- file.path(project_root, "metadata", "backups")
log_dir <- file.path(project_root, "logs")

dir.create(in_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(backup_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(log_dir, "repair_metformin_component_in_priority_score_v1.txt")
sink(log_file, split = TRUE)
on.exit(sink(), add = TRUE)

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

collapse_unique <- function(x, max_n = 20) {
  x <- unique(clean_chr(x))
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_character_)
  if (length(x) > max_n) return(paste0(paste(head(x, max_n), collapse = "; "), "; ..."))
  paste(x, collapse = "; ")
}

required_cols_present <- function(dat, cols) {
  missing <- setdiff(cols, colnames(dat))
  if (length(missing) > 0) stop("Missing required columns: ", paste(missing, collapse = "; "))
  TRUE
}

rank_desc <- function(x) {
  rank(-as.numeric(x), ties.method = "min")
}

repair_metformin_score <- function(layer_status, audit_status, resolution_status) {
  txt <- tolower(paste(clean_chr(c(layer_status, audit_status, resolution_status)), collapse = " | "))

    return(0.20)
  }

  if (grepl("direct.*mirna.*metformin|mirna.*metformin.*overlay.*possible", txt, perl = TRUE)) {
    return(1.00)
  }

    return(0.60)
  }

  0.20
}

final_path <- file.path(in_dir, "T2D_miRNA_priority_index_final_multilayer_v1.csv")
weights_path <- file.path(in_dir, "T2D_miRNA_priority_score_weights_v1.csv")
contrib_path <- file.path(in_dir, "T2D_miRNA_priority_score_layer_contributions_long_v1.csv")
qc_path <- file.path(in_dir, "T2D_miRNA_priority_index_final_multilayer_QC_v1.csv")

final_index <- read_csv_required(final_path)
weights <- read_csv_required(weights_path)
contrib <- read_csv_required(contrib_path)
qc <- read_csv_required(qc_path)

required_cols_present(
  final_index,
  c(
    "mirna_mature_id",
    "metformin_layer_status",
    "metformin_audit_status",
    "metformin_resolution_status",
    "metformin_component",
    "manuscript_evidence_score_100",
    "experimental_translation_adjusted_score_100",
    "major_limitations_flag"
  )
)

required_cols_present(
  weights,
  c("score_profile", "layer", "weight_points")
)

required_cols_present(
  contrib,
  c("mirna_mature_id", "score_profile", "layer", "normalized_layer_score", "weight_points", "contribution_points")
)

stamp <- format(Sys.time(), "%Y%m%d_%H%M%S")

final_backup <- file.path(
  backup_dir,
  paste0("T2D_miRNA_priority_index_final_multilayer_v1_BACKUP_before_metformin_repair_", stamp, ".csv")
)

contrib_backup <- file.path(
  backup_dir,
  paste0("T2D_miRNA_priority_score_layer_contributions_long_v1_BACKUP_before_metformin_repair_", stamp, ".csv")
)

qc_backup <- file.path(
  backup_dir,
  paste0("T2D_miRNA_priority_index_final_multilayer_QC_v1_BACKUP_before_metformin_repair_", stamp, ".csv")
)

utils::write.csv(final_index, final_backup, row.names = FALSE)
utils::write.csv(contrib, contrib_backup, row.names = FALSE)
utils::write.csv(qc, qc_backup, row.names = FALSE)

old_metformin <- final_index$metformin_component

new_metformin <- mapply(
  repair_metformin_score,
  final_index$metformin_layer_status,
  final_index$metformin_audit_status,
  final_index$metformin_resolution_status
)

final_index$metformin_component <- new_metformin

repair_audit <- data.frame(
  mirna_mature_id = final_index$mirna_mature_id,
  metformin_layer_status = final_index$metformin_layer_status,
  metformin_audit_status = final_index$metformin_audit_status,
  metformin_resolution_status = final_index$metformin_resolution_status,
  old_metformin_component = old_metformin,
  repaired_metformin_component = new_metformin,
  repair_action = ifelse(
    old_metformin != new_metformin,
    "changed_to_contextual_low_score",
    "unchanged"
  ),
  repair_reason = "Final metformin resolution/unsupported/contextual status overrides broad audit-level conditional target-reversal signal.",
  stringsAsFactors = FALSE
)

for (i in seq_len(nrow(final_index))) {
  miR <- final_index$mirna_mature_id[i]
  repaired_score <- final_index$metformin_component[i]

  idx <- contrib$mirna_mature_id == miR & contrib$layer == "metformin"

  if (any(idx)) {
    contrib$normalized_layer_score[idx] <- repaired_score
    contrib$contribution_points[idx] <- contrib$weight_points[idx] * repaired_score
  }
}

profiles <- unique(weights$score_profile)

for (profile in profiles) {
  sub <- contrib[contrib$score_profile == profile, , drop = FALSE]
  totals <- aggregate(contribution_points ~ mirna_mature_id, data = sub, sum)

  score_col <- paste0(profile, "_score_100")
  rank_col <- paste0(profile, "_rank")

  final_index[[score_col]] <- totals$contribution_points[match(final_index$mirna_mature_id, totals$mirna_mature_id)]
  final_index[[rank_col]] <- rank_desc(final_index[[score_col]])
}

final_index$primary_priority_score_100 <- final_index$manuscript_evidence_score_100
final_index$primary_priority_rank <- final_index$manuscript_evidence_rank
final_index$translation_adjusted_score_100 <- final_index$experimental_translation_adjusted_score_100
final_index$translation_adjusted_rank <- final_index$experimental_translation_adjusted_rank

final_index$priority_interpretation <- ifelse(
  final_index$primary_priority_rank == 1,
  "top_human_manuscript_priority",
  ifelse(
    final_index$primary_priority_rank == 2,
    "high_human_manuscript_priority",
    "conditional_or_exploratory_priority"
  )
)

lim_flags <- lapply(seq_len(nrow(final_index)), function(i) {
  flags <- character(0)

  if ("validation_component" %in% colnames(final_index) &&
      !is.na(final_index$validation_component[i]) &&
      final_index$validation_component[i] == 0) {
    flags <- c(flags, "validation_absent")
  }

  if (!is.na(final_index$metformin_component[i]) &&
      final_index$metformin_component[i] <= 0.20) {
    flags <- c(flags, "metformin_contextual_only")
  }

  if ("comparative_experimental_component" %in% colnames(final_index) &&
      !is.na(final_index$comparative_experimental_component[i]) &&
      final_index$comparative_experimental_component[i] == 0) {
  }

  if ("pathway_axis_component" %in% colnames(final_index) &&
      !is.na(final_index$pathway_axis_component[i]) &&
      final_index$pathway_axis_component[i] == 0) {
    flags <- c(flags, "no_independent_pathway_score")
  }

  collapse_unique(flags, 20)
})

final_index$major_limitations_flag <- unlist(lim_flags)

final_index <- final_index[order(final_index$primary_priority_rank, -final_index$primary_priority_score_100), , drop = FALSE]

num_cols <- colnames(final_index)[vapply(final_index, is.numeric, logical(1))]
for (cc in num_cols) {
  final_index[[cc]] <- round(final_index[[cc]], 4)
}

contrib$normalized_layer_score <- round(as.numeric(contrib$normalized_layer_score), 4)
contrib$contribution_points <- round(as.numeric(contrib$contribution_points), 4)

n_changed <- sum(repair_audit$old_metformin_component != repair_audit$repaired_metformin_component, na.rm = TRUE)
n_contextual <- sum(final_index$metformin_component <= 0.20, na.rm = TRUE)

top_primary <- final_index$mirna_mature_id[which.min(final_index$primary_priority_rank)]
top_translation <- final_index$mirna_mature_id[which.min(final_index$translation_adjusted_rank)]

qc$top_primary_candidate[1] <- top_primary
qc$top_translation_adjusted_candidate[1] <- top_translation

if ("n_candidates_with_metformin_contextual_low_score" %in% colnames(qc)) {
  qc$n_candidates_with_metformin_contextual_low_score[1] <- n_contextual
} else {
  qc$n_candidates_with_metformin_contextual_low_score <- n_contextual
}

qc$metformin_score_repair_applied <- TRUE
qc$n_candidates_metformin_score_changed <- n_changed
qc$status_reason[1] <- "metformin_component_repaired_to_contextual_low_score_after_unresolved_target_reversal"
qc$interpretation_boundary[1] <- paste(
  "Scores preserve current limitations:",
  "validation absent;",
  "metformin contextual-only;",
  "EV support limited without direct MSC-EV validation;",
  "candidate interpretation limited to the human T2D evidence structure."
)

repair_qc <- data.frame(
  audit_version = "v1",
  timestamp = as.character(Sys.time()),
  project_root = project_root,
  n_candidates_checked = nrow(final_index),
  n_candidates_metformin_score_changed = n_changed,
  n_candidates_with_contextual_low_metformin_score = n_contextual,
  final_index_backup = final_backup,
  contribution_backup = contrib_backup,
  qc_backup = qc_backup,
  status_reason = "metformin_contextual_only_status_now_correctly_reflected_in_scores",
  stringsAsFactors = FALSE
)

repair_audit_out <- file.path(in_dir, "T2D_miRNA_priority_score_metformin_repair_audit_v1.csv")
repair_qc_out <- file.path(in_dir, "T2D_miRNA_priority_score_metformin_repair_QC_v1.csv")

utils::write.csv(final_index, final_path, row.names = FALSE)
utils::write.csv(contrib, contrib_path, row.names = FALSE)
utils::write.csv(qc, qc_path, row.names = FALSE)
utils::write.csv(repair_audit, repair_audit_out, row.names = FALSE)
utils::write.csv(repair_qc, repair_qc_out, row.names = FALSE)
