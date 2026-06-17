options(stringsAsFactors = FALSE)
options(width = 180)

required_packages <- c(
  "here", "readr", "dplyr", "tidyr", "stringr",
  "purrr", "tibble"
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
  library(tidyr)
  library(stringr)
  library(purrr)
  library(tibble)
})

root_dir <- here::here()

dir.create(here::here("results", "tables", "meta"), recursive = TRUE, showWarnings = FALSE)
dir.create(here::here("results", "tables", "audit"), recursive = TRUE, showWarnings = FALSE)
dir.create(here::here("logs"), recursive = TRUE, showWarnings = FALSE)

de_index_path <- here::here("metadata", "GEO_DE_per_cohort_index.csv")
mapping_final_path <- here::here("metadata", "annotation", "miRNA_feature_to_mature_FINAL_by_series.csv")
inclusion_path <- here::here("metadata", "annotation", "miRNA_cohort_core_inclusion_status.csv")

out_long <- here::here("results", "tables", "meta", "clean_T2D_miRNA_DE_long_mature.csv")
out_collapsed <- here::here("results", "tables", "meta", "clean_T2D_miRNA_DE_collapsed_by_series_mature.csv")
out_meta_core <- here::here("results", "tables", "meta", "clean_T2D_miRNA_meta_by_miRNA_CORE.csv")
out_meta_sens <- here::here("results", "tables", "meta", "clean_T2D_miRNA_meta_by_miRNA_CORE_plus_sensitivity.csv")
out_strict <- here::here("results", "tables", "meta", "clean_T2D_miRNA_meta_sets_strict.csv")
out_loose <- here::here("results", "tables", "meta", "clean_T2D_miRNA_meta_sets_loose.csv")
out_qc <- here::here("results", "tables", "meta", "clean_T2D_miRNA_meta_QC_summary.csv")
out_evcore_check <- here::here("results", "tables", "audit", "clean_T2D_miRNA_meta_current_EVcore_candidate_check.csv")
out_log <- here::here("logs", "rebuild_clean_T2D_miRNA_meta.txt")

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

first_existing_col <- function(df, candidates) {
  if (is.null(df) || !is.data.frame(df)) return(NA_character_)
  hit <- candidates[candidates %in% names(df)]
  if (length(hit) == 0) NA_character_ else hit[[1]]
}

is_mature_like_id <- function(x) {
  x <- as.character(x)
  stringr::str_detect(x, "^hsa-(miR|let)-[A-Za-z0-9]+(-[A-Za-z0-9]+)*-(3p|5p)$")
}

safe_numeric <- function(x) {
  suppressWarnings(as.numeric(x))
}

detect_feature_col <- function(df) {
  first_existing_col(
    df,
    c("feature_id", "mirna_id", "miRNA_id", "probe_id", "ID", "id", "Name", "TargetID", "gene_symbol")
  )
}

detect_logfc_col <- function(df) {
  first_existing_col(df, c("logFC", "log2FC", "avg_log2FC", "estimate", "effect", "beta", "coefficient"))
}

detect_p_col <- function(df) {
  first_existing_col(df, c("P.Value", "p_value", "pvalue", "p.val", "PValue", "p"))
}

detect_adj_col <- function(df) {
  first_existing_col(df, c("adj.P.Val", "FDR", "padj", "q_value", "qvalue", "adj_p", "adj_p_value"))
}

detect_t_col <- function(df) {
  first_existing_col(df, c("t", "t_stat", "statistic", "T", "moderated_t"))
}

estimate_se <- function(effect, p_value, t_stat = NA_real_) {
  effect <- safe_numeric(effect)
  p_value <- safe_numeric(p_value)
  t_stat <- safe_numeric(t_stat)

  se_from_t <- ifelse(!is.na(t_stat) & is.finite(t_stat) & t_stat != 0,
                      abs(effect / t_stat), NA_real_)

  p_safe <- pmin(pmax(p_value, .Machine$double.xmin), 1)
  z <- stats::qnorm(p_safe / 2, lower.tail = FALSE)
  se_from_p <- ifelse(!is.na(z) & is.finite(z) & z > 0,
                      abs(effect / z), NA_real_)

  se <- ifelse(!is.na(se_from_t) & is.finite(se_from_t) & se_from_t > 0,
               se_from_t,
               se_from_p)

  se <- ifelse(!is.na(se) & is.finite(se) & se > 0, se, NA_real_)
  se
}

dl_random_effects <- function(yi, sei, p_single = NA_real_) {
  yi <- safe_numeric(yi)
  sei <- safe_numeric(sei)

  keep <- !is.na(yi) & !is.na(sei) & is.finite(yi) & is.finite(sei) & sei > 0

  yi <- yi[keep]
  sei <- sei[keep]

  k <- length(yi)

  if (k == 0) {
    return(tibble(
      beta_RE = NA_real_,
      se_RE = NA_real_,
      z_RE = NA_real_,
      p_RE = NA_real_,
      ci_low_RE = NA_real_,
      ci_high_RE = NA_real_,
      tau2_DL = NA_real_,
      Q = NA_real_,
      I2 = NA_real_,
      meta_method = "not_estimable_no_valid_SE"
    ))
  }

  if (k == 1) {
    se1 <- sei[[1]]
    beta1 <- yi[[1]]
    z1 <- beta1 / se1
    p1 <- ifelse(!is.na(p_single), p_single, 2 * stats::pnorm(-abs(z1)))

    return(tibble(
      beta_RE = beta1,
      se_RE = se1,
      z_RE = z1,
      p_RE = p1,
      ci_low_RE = beta1 - 1.96 * se1,
      ci_high_RE = beta1 + 1.96 * se1,
      tau2_DL = 0,
      Q = NA_real_,
      I2 = NA_real_,
      meta_method = "single_study_not_meta"
    ))
  }

  wi <- 1 / (sei^2)
  beta_FE <- sum(wi * yi) / sum(wi)
  Q <- sum(wi * (yi - beta_FE)^2)
  df <- k - 1
  C <- sum(wi) - (sum(wi^2) / sum(wi))
  tau2 <- max(0, (Q - df) / C)

  wi_RE <- 1 / (sei^2 + tau2)
  beta_RE <- sum(wi_RE * yi) / sum(wi_RE)
  se_RE <- sqrt(1 / sum(wi_RE))
  z_RE <- beta_RE / se_RE
  p_RE <- 2 * stats::pnorm(-abs(z_RE))

  I2 <- ifelse(Q > df & Q > 0, 100 * (Q - df) / Q, 0)

  tibble(
    beta_RE = beta_RE,
    se_RE = se_RE,
    z_RE = z_RE,
    p_RE = p_RE,
    ci_low_RE = beta_RE - 1.96 * se_RE,
    ci_high_RE = beta_RE + 1.96 * se_RE,
    tau2_DL = tau2,
    Q = Q,
    I2 = I2,
    meta_method = "DerSimonian_Laird_random_effects"
  )
}

run_meta_one_set <- function(df, analysis_set_name) {
  if (nrow(df) == 0) {
    return(tibble())
  }

  meta_raw <- df %>%
    group_by(mirna_mature_id) %>%
    summarise(
      analysis_set = analysis_set_name,
      k_studies = n_distinct(series_id),
      series_ids = paste(sort(unique(series_id)), collapse = ";"),
      n_total_features_before_collapse = sum(n_features_collapsed, na.rm = TRUE),
      beta_values_by_series = paste(series_id, round(logFC, 5), sep = "=", collapse = ";"),
      p_values_by_series = paste(series_id, signif(P.Value, 4), sep = "=", collapse = ";"),
      n_up = sum(logFC > 0, na.rm = TRUE),
      n_down = sum(logFC < 0, na.rm = TRUE),
      direction_consistent = (n_up == k_studies | n_down == k_studies),
      dominant_direction = case_when(
        n_up > n_down ~ "up_in_T2D",
        n_down > n_up ~ "down_in_T2D",
        TRUE ~ "mixed"
      ),
      mean_logFC = mean(logFC, na.rm = TRUE),
      median_logFC = stats::median(logFC, na.rm = TRUE),
      min_p = min(P.Value, na.rm = TRUE),
      .groups = "drop"
    )

  meta_est <- df %>%
    group_by(mirna_mature_id) %>%
    group_modify(~{
      p_single <- if (nrow(.x) == 1) .x$P.Value[[1]] else NA_real_
      dl_random_effects(.x$logFC, .x$SE, p_single = p_single)
    }) %>%
    ungroup()

  meta <- meta_raw %>%
    left_join(meta_est, by = "mirna_mature_id") %>%
    mutate(
      abs_beta_RE = abs(beta_RE),
      FDR_RE = stats::p.adjust(p_RE, method = "BH"),
      meta_interpretation_flag = case_when(
        k_studies >= 2 & direction_consistent & FDR_RE <= 0.10 ~ "strict_candidate",
        k_studies >= 2 & direction_consistent & FDR_RE <= 0.25 ~ "loose_candidate",
        k_studies >= 2 & direction_consistent ~ "direction_consistent_not_FDR_significant",
        k_studies >= 2 & !direction_consistent ~ "direction_inconsistent",
        k_studies == 1 ~ "single_study_trace_only",
        TRUE ~ "not_interpretable"
      )
    ) %>%
    arrange(FDR_RE, p_RE, desc(abs_beta_RE), mirna_mature_id)

  meta
}

de_index <- safe_read_csv(de_index_path, required = TRUE)
mapping_final <- safe_read_csv(mapping_final_path, required = TRUE)
inclusion <- safe_read_csv(inclusion_path, required = TRUE)

required_inclusion_cols <- c(
  "series_id", "recommended_role",
  "include_in_clean_miRNA_meta_core",
  "include_in_clean_miRNA_meta_sensitivity"
)

missing_inclusion_cols <- setdiff(required_inclusion_cols, names(inclusion))

if (length(missing_inclusion_cols) > 0) {
  stop("Inclusion table is missing columns: ", paste(missing_inclusion_cols, collapse = ", "))
}

required_mapping_cols <- c("series_id", "feature_id", "mirna_mature_id", "mapping_status")

missing_mapping_cols <- setdiff(required_mapping_cols, names(mapping_final))

if (length(missing_mapping_cols) > 0) {
  stop("Final mapping table is missing columns: ", paste(missing_mapping_cols, collapse = ", "))
}

usable_series <- inclusion %>%
  filter(include_in_clean_miRNA_meta_sensitivity == TRUE) %>%
  mutate(
    include_in_clean_miRNA_meta_core = as.logical(include_in_clean_miRNA_meta_core),
    include_in_clean_miRNA_meta_sensitivity = as.logical(include_in_clean_miRNA_meta_sensitivity)
  ) %>%
  select(
    series_id, recommended_role,
    include_in_clean_miRNA_meta_core,
    include_in_clean_miRNA_meta_sensitivity
  )

if (nrow(usable_series) == 0) {
  stop("No miRNA cohorts are usable even for sensitivity. Stop.")
}

mapping_clean <- mapping_final %>%
  mutate(
    is_final_mapped_mature = case_when(
      "is_final_mapped_mature" %in% names(mapping_final) ~ as.logical(is_final_mapped_mature),
      TRUE ~ mapping_status %in% c("mapped_mature_single", "mapped_mature_single_GPL_recovery") &
        !is.na(mirna_mature_id) &
        is_mature_like_id(mirna_mature_id)
    )
  ) %>%
  filter(
    series_id %in% usable_series$series_id,
    is_final_mapped_mature,
    !is.na(mirna_mature_id),
    mirna_mature_id != "",
    is_mature_like_id(mirna_mature_id)
  ) %>%
  select(series_id, feature_id, mirna_mature_id, mapping_status)

read_one_de <- function(series_id_i) {
  idx <- de_index %>%
    filter(series_id == series_id_i, data_layer == "miRNA", status == "ok") %>%
    slice(1)

  if (nrow(idx) == 0) {
    stop("No ok miRNA DE index row found for ", series_id_i)
  }

  de_path <- here::here(idx$de_results_file[[1]])

  if (!file.exists(de_path)) {
    stop("DE result file not found for ", series_id_i, ": ", de_path)
  }

  de_tbl <- safe_read_csv(de_path, required = TRUE)

  feature_col <- first_existing_col(
    de_tbl,
    c(idx$mirna_col[[1]], idx$feature_col[[1]], "feature_id", "mirna_id", "miRNA_id", "ID", "id", "Name", "TargetID")
  )
  logfc_col <- first_existing_col(de_tbl, c(idx$logFC_col[[1]], "logFC", "log2FC", "estimate", "effect", "beta"))
  p_col <- first_existing_col(de_tbl, c(idx$p_col[[1]], "P.Value", "p_value", "pvalue", "p"))
  adj_col <- first_existing_col(de_tbl, c(idx$adj_col[[1]], "adj.P.Val", "FDR", "padj", "q_value", "qvalue"))
  t_col <- detect_t_col(de_tbl)

  if (is.na(feature_col)) stop("No feature column detected in DE file for ", series_id_i)
  if (is.na(logfc_col)) stop("No logFC/effect column detected in DE file for ", series_id_i)
  if (is.na(p_col)) stop("No P.Value column detected in DE file for ", series_id_i)

  out <- de_tbl %>%
    transmute(
      series_id = series_id_i,
      feature_id = as.character(.data[[feature_col]]),
      logFC = safe_numeric(.data[[logfc_col]]),
      P.Value = safe_numeric(.data[[p_col]]),
      adj.P.Val = if (!is.na(adj_col)) safe_numeric(.data[[adj_col]]) else NA_real_,
      t_stat = if (!is.na(t_col)) safe_numeric(.data[[t_col]]) else NA_real_
    ) %>%
    filter(!is.na(feature_id), feature_id != "") %>%
    mutate(
      SE = estimate_se(logFC, P.Value, t_stat),
      source_feature_col = feature_col,
      source_logFC_col = logfc_col,
      source_p_col = p_col,
      source_adj_col = adj_col,
      source_t_col = t_col
    )

  out
}

de_long_raw <- purrr::map_dfr(usable_series$series_id, read_one_de)

de_long <- de_long_raw %>%
  inner_join(mapping_clean, by = c("series_id", "feature_id")) %>%
  left_join(usable_series, by = "series_id") %>%
  mutate(
    analysis_role = recommended_role,
    analysis_set_core = include_in_clean_miRNA_meta_core,
    analysis_set_core_plus_sensitivity = include_in_clean_miRNA_meta_sensitivity
  ) %>%
  filter(!is.na(logFC), !is.na(P.Value), !is.na(mirna_mature_id)) %>%
  arrange(series_id, mirna_mature_id, P.Value)

if (nrow(de_long) == 0) {
  stop("Clean mature miRNA DE long table is empty after mapping join. Stop.")
}

de_collapsed <- de_long %>%
  group_by(series_id, mirna_mature_id) %>%
  arrange(P.Value, desc(abs(logFC)), .by_group = TRUE) %>%
  mutate(
    n_features_collapsed = n(),
    collapsed_feature_ids = paste(feature_id, collapse = ";"),
    collapse_rule = "selected_feature_with_minimum_P.Value_within_series_miRNA"
  ) %>%
  slice(1) %>%
  ungroup() %>%
  arrange(series_id, mirna_mature_id)

core_df <- de_collapsed %>%
  filter(analysis_set_core == TRUE)

sens_df <- de_collapsed %>%
  filter(analysis_set_core_plus_sensitivity == TRUE)

if (n_distinct(core_df$series_id) < 2) {
  stop("Fewer than 2 core miRNA cohorts available. Stop.")
}

meta_core <- run_meta_one_set(core_df, "CORE")
meta_sens <- run_meta_one_set(sens_df, "CORE_plus_sensitivity")

strict_set <- meta_core %>%
  filter(
    k_studies >= 2,
    direction_consistent,
    !is.na(FDR_RE),
    FDR_RE <= 0.10
  ) %>%
  mutate(set_type = "strict_core_FDR_le_0.10_direction_consistent") %>%
  arrange(FDR_RE, desc(abs_beta_RE), mirna_mature_id)

loose_set <- meta_core %>%
  filter(
    k_studies >= 2,
    direction_consistent,
    !is.na(p_RE),
    (FDR_RE <= 0.25 | p_RE <= 0.05)
  ) %>%
  mutate(set_type = "loose_core_FDR_le_0.25_or_p_le_0.05_direction_consistent") %>%
  arrange(FDR_RE, p_RE, desc(abs_beta_RE), mirna_mature_id)

sens_support <- meta_sens %>%
  select(
    mirna_mature_id,
    sens_k_studies = k_studies,
    sens_series_ids = series_ids,
    sens_beta_RE = beta_RE,
    sens_p_RE = p_RE,
    sens_FDR_RE = FDR_RE,
    sens_direction_consistent = direction_consistent,
    sens_dominant_direction = dominant_direction
  )

meta_core <- meta_core %>%
  left_join(sens_support, by = "mirna_mature_id") %>%
  mutate(
    sensitivity_direction_agrees = case_when(
      is.na(sens_dominant_direction) ~ NA,
      dominant_direction == sens_dominant_direction ~ TRUE,
      TRUE ~ FALSE
    )
  ) %>%
  arrange(FDR_RE, p_RE, desc(abs_beta_RE), mirna_mature_id)

strict_set <- strict_set %>%
  left_join(
    meta_core %>%
      select(mirna_mature_id, sens_k_studies, sens_beta_RE, sens_FDR_RE, sensitivity_direction_agrees),
    by = "mirna_mature_id"
  )

loose_set <- loose_set %>%
  left_join(
    meta_core %>%
      select(mirna_mature_id, sens_k_studies, sens_beta_RE, sens_FDR_RE, sensitivity_direction_agrees),
    by = "mirna_mature_id"
  )

current_evcore_path <- here::here("results", "tables", "manuscript", "T2D_EV_core_panel_for_downstream.csv")

evcore_check <- tibble()

if (file.exists(current_evcore_path)) {
  evcore_tbl <- safe_read_csv(current_evcore_path, required = FALSE)

  candidate_col <- first_existing_col(evcore_tbl, c("mirna_id", "miRNA_id", "mirna_mature_id", "miRNA", "mirna"))

  if (!is.null(evcore_tbl) && !is.na(candidate_col)) {
    evcore_check <- evcore_tbl %>%
      transmute(mirna_mature_id = as.character(.data[[candidate_col]])) %>%
      distinct() %>%
      left_join(
        meta_core %>%
          select(
            mirna_mature_id, k_studies, beta_RE, p_RE, FDR_RE,
            dominant_direction, direction_consistent,
            meta_interpretation_flag, sensitivity_direction_agrees
          ),
        by = "mirna_mature_id"
      ) %>%
      mutate(
        present_in_clean_core_meta = !is.na(k_studies),
        current_panel_status_after_clean_miRNA_meta = case_when(
          present_in_clean_core_meta & meta_interpretation_flag == "strict_candidate" ~ "retained_strict_core",
          present_in_clean_core_meta & meta_interpretation_flag == "loose_candidate" ~ "retained_loose_core",
          present_in_clean_core_meta ~ "present_but_not_significant_or_not_consistent",
          TRUE ~ "not_present_in_clean_core_meta"
        )
      )

    readr::write_csv(evcore_check, out_evcore_check)
  }
}

qc_summary <- bind_rows(
  tibble(section = "input", metric = "n_usable_series", value = as.character(nrow(usable_series)), details = paste(usable_series$series_id, collapse = ";")),
  tibble(section = "input", metric = "n_core_series", value = as.character(n_distinct(core_df$series_id)), details = paste(sort(unique(core_df$series_id)), collapse = ";")),
  tibble(section = "input", metric = "n_core_plus_sensitivity_series", value = as.character(n_distinct(sens_df$series_id)), details = paste(sort(unique(sens_df$series_id)), collapse = ";")),
  tibble(section = "DE_long", metric = "n_clean_mature_DE_long_rows", value = as.character(nrow(de_long)), details = NA_character_),
  tibble(section = "DE_long", metric = "n_unique_mature_miRNA_long", value = as.character(n_distinct(de_long$mirna_mature_id)), details = NA_character_),
  tibble(section = "DE_collapsed", metric = "n_collapsed_series_miRNA_rows", value = as.character(nrow(de_collapsed)), details = NA_character_),
  tibble(section = "DE_collapsed", metric = "n_unique_mature_miRNA_collapsed", value = as.character(n_distinct(de_collapsed$mirna_mature_id)), details = NA_character_),
  tibble(section = "meta_core", metric = "n_core_meta_rows", value = as.character(nrow(meta_core)), details = NA_character_),
  tibble(section = "meta_core", metric = "n_core_k_ge_2", value = as.character(sum(meta_core$k_studies >= 2, na.rm = TRUE)), details = NA_character_),
  tibble(section = "meta_core", metric = "n_strict_core", value = as.character(nrow(strict_set)), details = "k>=2, direction consistent, FDR<=0.10"),
  tibble(section = "meta_core", metric = "n_loose_core", value = as.character(nrow(loose_set)), details = "k>=2, direction consistent, FDR<=0.25 or p<=0.05"),
  tibble(section = "meta_sensitivity", metric = "n_sensitivity_meta_rows", value = as.character(nrow(meta_sens)), details = NA_character_),
  tibble(section = "meta_sensitivity", metric = "n_sensitivity_k_ge_2", value = as.character(sum(meta_sens$k_studies >= 2, na.rm = TRUE)), details = NA_character_)
)

readr::write_csv(de_long, out_long)
readr::write_csv(de_collapsed, out_collapsed)
readr::write_csv(meta_core, out_meta_core)
readr::write_csv(meta_sens, out_meta_sens)
readr::write_csv(strict_set, out_strict)
readr::write_csv(loose_set, out_loose)
readr::write_csv(qc_summary, out_qc)

if (nrow(strict_set) > 0) {
} else {
}

if (nrow(loose_set) > 0) {
} else {
}

if (nrow(evcore_check) > 0) {
}
