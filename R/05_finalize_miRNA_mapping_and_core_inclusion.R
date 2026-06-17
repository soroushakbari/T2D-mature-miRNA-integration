options(stringsAsFactors = FALSE)
options(width = 180)

required_packages <- c(
  "here", "readr", "dplyr", "stringr", "tibble"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0) {
  stop(
    "Missing required R packages: ",
    paste(missing_packages, collapse = ", "),
    "\nInstall them first, then rerun this script."
  )
}

suppressPackageStartupMessages({
  library(here)
  library(readr)
  library(dplyr)
  library(stringr)
  library(tibble)
})

root_dir <- here::here()

dir.create(here::here("metadata", "annotation"), recursive = TRUE, showWarnings = FALSE)
dir.create(here::here("results", "tables", "audit"), recursive = TRUE, showWarnings = FALSE)
dir.create(here::here("logs"), recursive = TRUE, showWarnings = FALSE)

mapping_path <- here::here("metadata", "annotation", "miRNA_feature_to_mature_by_series.csv")
mapping_qc_path <- here::here("metadata", "annotation", "miRNA_mapping_QC_by_series.csv")

recovery_map_path <- here::here("metadata", "annotation", "miRNA_GEO_GPL_recovery_candidate_mapping_by_series.csv")
recovery_qc_path <- here::here("metadata", "annotation", "miRNA_GEO_GPL_recovery_candidate_QC_by_series.csv")

de_index_path <- here::here("metadata", "GEO_DE_per_cohort_index.csv")

out_final_mapping <- here::here("metadata", "annotation", "miRNA_feature_to_mature_FINAL_by_series.csv")
out_final_qc <- here::here("metadata", "annotation", "miRNA_mapping_FINAL_QC_by_series.csv")
out_inclusion <- here::here("metadata", "annotation", "miRNA_cohort_core_inclusion_status.csv")
out_summary <- here::here("results", "tables", "audit", "miRNA_mapping_finalization_summary.csv")
out_log <- here::here("logs", "finalize_miRNA_mapping_and_core_inclusion.txt")

log_con <- file(out_log, open = "wt")
sink(log_con, split = TRUE)

on.exit({
  try(sink(), silent = TRUE)
  try(close(log_con), silent = TRUE)
}, add = TRUE)

safe_read_csv <- function(path, required = TRUE) {
  if (!file.exists(path)) {
    if (required) stop("Required file not found: ", path)
    return(NULL)
  }

  tryCatch(
    readr::read_csv(path, show_col_types = FALSE, guess_max = 100000),
    error = function(e) {
      stop("Failed to read CSV file: ", path, "\nReason: ", conditionMessage(e))
    }
  )
}

is_mature_like_id <- function(x) {
  x <- as.character(x)
  stringr::str_detect(x, "^hsa-(miR|let)-[A-Za-z0-9]+(-[A-Za-z0-9]+)*-(3p|5p)$")
}

append_source <- function(old, new) {
  old <- as.character(old)
  new <- as.character(new)

  dplyr::case_when(
    is.na(old) | old == "" ~ new,
    is.na(new) | new == "" ~ old,
    stringr::str_detect(old, fixed(new)) ~ old,
    TRUE ~ paste(old, new, sep = ";")
  )
}

make_metric <- function(section, metric, value, details = NA_character_) {
  tibble(
    section = as.character(section),
    metric = as.character(metric),
    value = as.character(value),
    details = as.character(details)
  )
}

mapping <- safe_read_csv(mapping_path, required = TRUE)
mapping_qc <- safe_read_csv(mapping_qc_path, required = TRUE)
de_index <- safe_read_csv(de_index_path, required = TRUE)

required_mapping_cols <- c(
  "series_id", "platform", "feature_id", "mirna_mature_id",
  "mapping_source", "mapping_status", "is_mature_like", "is_probe_like"
)

missing_mapping_cols <- setdiff(required_mapping_cols, names(mapping))

if (length(missing_mapping_cols) > 0) {
  stop(
    "Mapping table is missing required columns: ",
    paste(missing_mapping_cols, collapse = ", ")
  )
}

required_qc_cols <- c(
  "series_id", "platform", "n_features_total", "n_features_mature_mapped",
  "pct_mature_mapped", "n_unique_mature_miRNA", "mapping_quality_flag"
)

missing_qc_cols <- setdiff(required_qc_cols, names(mapping_qc))

if (length(missing_qc_cols) > 0) {
  stop(
    "Mapping QC table is missing required columns: ",
    paste(missing_qc_cols, collapse = ", ")
  )
}

recovery_map <- safe_read_csv(recovery_map_path, required = FALSE)
recovery_qc <- safe_read_csv(recovery_qc_path, required = FALSE)

mapping_final <- mapping %>%
  mutate(
    mirna_mature_id = as.character(mirna_mature_id),
    mapping_status = as.character(mapping_status),
    mapping_source = as.character(mapping_source),
    original_mapping_status = mapping_status,
    original_mirna_mature_id = mirna_mature_id,
    GPL_recovery_applied = FALSE
  )

if (!is.null(recovery_map) && nrow(recovery_map) > 0) {
  required_recovery_cols <- c(
    "series_id", "feature_id", "recovery_status", "recovery_mirna_mature_id"
  )

  missing_recovery_cols <- setdiff(required_recovery_cols, names(recovery_map))

  if (length(missing_recovery_cols) > 0) {
    stop(
      "GPL recovery mapping table exists but is missing columns: ",
      paste(missing_recovery_cols, collapse = ", ")
    )
  }

  recovery_single <- recovery_map %>%
    mutate(
      recovery_mirna_mature_id = as.character(recovery_mirna_mature_id),
      recovery_status = as.character(recovery_status)
    ) %>%
    filter(
      recovery_status == "recovery_mapped_mature_single",
      !is.na(recovery_mirna_mature_id),
      recovery_mirna_mature_id != "",
      is_mature_like_id(recovery_mirna_mature_id)
    ) %>%
    select(series_id, feature_id, recovery_mirna_mature_id, recovery_status) %>%
    distinct()

  mapping_final <- mapping_final %>%
    left_join(recovery_single, by = c("series_id", "feature_id")) %>%
    mutate(
      should_apply_recovery = mapping_status != "mapped_mature_single" &
        !is.na(recovery_mirna_mature_id) &
        recovery_mirna_mature_id != "",
      mirna_mature_id = ifelse(should_apply_recovery, recovery_mirna_mature_id, mirna_mature_id),
      mapping_status = ifelse(should_apply_recovery, "mapped_mature_single_GPL_recovery", mapping_status),
      is_mature_like = ifelse(should_apply_recovery, TRUE, is_mature_like),
      mapping_source = ifelse(
        should_apply_recovery,
        append_source(mapping_source, "GEO_GPL_platform_table_recovery"),
        mapping_source
      ),
      GPL_recovery_applied = should_apply_recovery
    ) %>%
    select(-recovery_mirna_mature_id, -recovery_status, -should_apply_recovery)

} else {
}

mapping_final <- mapping_final %>%
  mutate(
    is_final_mapped_mature = mapping_status %in% c(
      "mapped_mature_single",
      "mapped_mature_single_GPL_recovery"
    ) &
      !is.na(mirna_mature_id) &
      mirna_mature_id != "" &
      is_mature_like_id(mirna_mature_id)
  )

final_qc <- mapping_final %>%
  group_by(series_id, platform) %>%
  summarise(
    n_features_total = n(),
    n_features_mature_mapped = sum(is_final_mapped_mature, na.rm = TRUE),
    pct_mature_mapped = round(100 * n_features_mature_mapped / n_features_total, 3),
    n_unique_mature_miRNA = n_distinct(mirna_mature_id[is_final_mapped_mature]),
    n_probe_like = sum(is_probe_like, na.rm = TRUE),
    n_unmapped = sum(mapping_status == "unmapped_no_mature_candidate", na.rm = TRUE),
    n_ambiguous_multiple_mature = sum(mapping_status == "ambiguous_multiple_mature_ids", na.rm = TRUE),
    n_hsa_no_arm_only = sum(mapping_status == "hsa_like_no_arm_or_noncanonical_only", na.rm = TRUE),
    n_GPL_recovery_applied = sum(GPL_recovery_applied, na.rm = TRUE),
    final_mapping_quality_flag = case_when(
      pct_mature_mapped >= 50 & n_unique_mature_miRNA >= 50 ~ "good",
      pct_mature_mapped >= 20 & n_unique_mature_miRNA >= 20 ~ "partial_usable_needs_review",
      pct_mature_mapped > 0 & n_unique_mature_miRNA >= 50 ~ "limited_sensitivity_only",
      pct_mature_mapped > 0 ~ "poor_recovery_needed",
      TRUE ~ "failed_no_mature_mapping"
    ),
    .groups = "drop"
  ) %>%
  left_join(
    mapping_qc %>%
      select(series_id, original_mapping_quality_flag = mapping_quality_flag),
    by = "series_id"
  ) %>%
  arrange(final_mapping_quality_flag, series_id)

de_mirna_index <- de_index %>%
  filter(data_layer == "miRNA") %>%
  select(series_id, data_layer, comparison_type, status, de_results_file, error_msg)

inclusion <- final_qc %>%
  left_join(de_mirna_index, by = "series_id") %>%
  mutate(
    include_in_clean_miRNA_meta_core = case_when(
      status != "ok" ~ FALSE,
      final_mapping_quality_flag == "good" ~ TRUE,
      final_mapping_quality_flag == "partial_usable_needs_review" &
        n_unique_mature_miRNA >= 100 ~ TRUE,
      TRUE ~ FALSE
    ),
    include_in_clean_miRNA_meta_sensitivity = case_when(
      status != "ok" ~ FALSE,
      include_in_clean_miRNA_meta_core ~ TRUE,
      final_mapping_quality_flag == "limited_sensitivity_only" &
        n_unique_mature_miRNA >= 50 ~ TRUE,
      final_mapping_quality_flag == "poor_recovery_needed" &
        n_unique_mature_miRNA >= 50 ~ TRUE,
      TRUE ~ FALSE
    ),
    exclusion_reason = case_when(
      status != "ok" ~ paste0("DE status is not ok: ", status),
      include_in_clean_miRNA_meta_core ~ "Included in core clean mature-miRNA meta-analysis.",
      include_in_clean_miRNA_meta_sensitivity ~ "Not core; usable only for sensitivity because mature mapping coverage is limited.",
      final_mapping_quality_flag == "failed_no_mature_mapping" ~ "Excluded from core and sensitivity: no mature miRNA mapping.",
      n_unique_mature_miRNA < 50 ~ "Excluded: too few unique mature miRNAs mapped.",
      TRUE ~ "Excluded or needs manual review."
    ),
    recommended_role = case_when(
      include_in_clean_miRNA_meta_core ~ "core",
      include_in_clean_miRNA_meta_sensitivity & !include_in_clean_miRNA_meta_core ~ "sensitivity_only",
      TRUE ~ "exclude_from_clean_mature_meta"
    )
  ) %>%
  select(
    series_id, platform, data_layer, comparison_type, status,
    recommended_role,
    include_in_clean_miRNA_meta_core,
    include_in_clean_miRNA_meta_sensitivity,
    final_mapping_quality_flag,
    original_mapping_quality_flag,
    n_features_total,
    n_features_mature_mapped,
    pct_mature_mapped,
    n_unique_mature_miRNA,
    n_GPL_recovery_applied,
    de_results_file,
    exclusion_reason
  ) %>%
  arrange(
    factor(recommended_role, levels = c("core", "sensitivity_only", "exclude_from_clean_mature_meta")),
    series_id
  )

n_core <- sum(inclusion$include_in_clean_miRNA_meta_core, na.rm = TRUE)
n_sens_only <- sum(inclusion$recommended_role == "sensitivity_only", na.rm = TRUE)
n_excluded <- sum(inclusion$recommended_role == "exclude_from_clean_mature_meta", na.rm = TRUE)

if (n_core < 2) {
  stop(
    "Only ", n_core,
    " miRNA cohorts pass core inclusion. That is too weak for clean core meta. ",
    "Do not proceed; inspect mapping/recovery manually."
  )
}

readr::write_csv(mapping_final, out_final_mapping)
readr::write_csv(final_qc, out_final_qc)
readr::write_csv(inclusion, out_inclusion)

summary_tbl <- bind_rows(
  make_metric("final_mapping", "n_total_feature_series_pairs", nrow(mapping_final), NA),
  make_metric("final_mapping", "n_final_mature_mapped_pairs", sum(mapping_final$is_final_mapped_mature, na.rm = TRUE), NA),
  make_metric("final_mapping", "n_unique_final_mature_miRNA", n_distinct(mapping_final$mirna_mature_id[mapping_final$is_final_mapped_mature]), NA),
  make_metric("inclusion", "n_core_miRNA_cohorts", n_core, "Used for primary clean mature-miRNA meta-analysis."),
  make_metric("inclusion", "n_sensitivity_only_miRNA_cohorts", n_sens_only, "Used only for sensitivity analysis."),
  make_metric("inclusion", "n_excluded_miRNA_cohorts", n_excluded, "Excluded from clean mature-miRNA meta-analysis."),
  inclusion %>%
    count(recommended_role, name = "n") %>%
    transmute(
      section = "inclusion_by_role",
      metric = recommended_role,
      value = as.character(n),
      details = "Cohort role after final mapping status."
    )
)

readr::write_csv(summary_tbl, out_summary)

if (n_core >= 2) {
} else {
}
