options(stringsAsFactors = FALSE)
options(width = 180)

required_packages <- c(
  "here", "readr", "dplyr", "tidyr", "stringr", "purrr", "tibble"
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
mapping_final_path <- here::here("metadata", "annotation", "mRNA_feature_to_HGNC_FINAL_by_series.csv")
inclusion_path <- here::here("metadata", "annotation", "mRNA_cohort_core_inclusion_status.csv")

out_long <- here::here("results", "tables", "meta", "clean_T2D_mRNA_DE_long_gene.csv")
out_collapsed <- here::here("results", "tables", "meta", "clean_T2D_mRNA_DE_collapsed_by_series_gene.csv")
out_meta_core <- here::here("results", "tables", "meta", "clean_T2D_mRNA_meta_by_gene_CORE.csv")
out_meta_sens <- here::here("results", "tables", "meta", "clean_T2D_mRNA_meta_by_gene_CORE_plus_sensitivity.csv")
out_strict <- here::here("results", "tables", "meta", "clean_T2D_mRNA_meta_sets_strict.csv")
out_loose <- here::here("results", "tables", "meta", "clean_T2D_mRNA_meta_sets_loose.csv")
out_qc <- here::here("results", "tables", "meta", "clean_T2D_mRNA_meta_QC_summary.csv")
out_top_for_integration <- here::here("results", "tables", "meta", "clean_T2D_mRNA_meta_top_genes_for_miRNA_integration.csv")
out_log <- here::here("logs", "rebuild_clean_T2D_mRNA_meta.txt")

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

  readr::read_csv(path, show_col_types = FALSE, guess_max = 100000)
}

first_existing_col <- function(df, candidates) {
  if (is.null(df) || !is.data.frame(df)) return(NA_character_)
  candidates <- candidates[!is.na(candidates) & candidates != ""]
  hit <- candidates[candidates %in% names(df)]
  if (length(hit) == 0) NA_character_ else hit[[1]]
}

safe_numeric <- function(x) {
  suppressWarnings(as.numeric(x))
}

clean_symbol <- function(x) {
  x <- as.character(x)
  x <- stringr::str_squish(x)
  x <- stringr::str_replace_all(x, '"', "")
  x <- stringr::str_replace_all(x, "'", "")
  x <- stringr::str_replace_all(x, "\\[.*?\\]", "")
  x <- stringr::str_replace_all(x, "\\(.*?\\)", "")
  x <- stringr::str_squish(x)
  x <- stringr::str_replace_all(x, "\\s+", "")
  x
}

is_bad_probe_like <- function(x) {
  x <- as.character(x)
  x <- stringr::str_squish(x)

  stringr::str_detect(x, "^[0-9]+(_at|_s_at|_x_at|_f_at|_g_at|_i_at|_r_at)?$") |
    stringr::str_detect(x, "^AFFX") |
    stringr::str_detect(stringr::str_to_upper(x), "^ILMN") |
    stringr::str_detect(x, "^cg[0-9]+$") |
    stringr::str_detect(x, "^A_[0-9]+") |
    stringr::str_detect(x, "^ENSG[0-9]+") |
    stringr::str_detect(x, "^ENST[0-9]+") |
    stringr::str_detect(x, "^NM_[0-9]+") |
    stringr::str_detect(x, "^NR_[0-9]+")
}

is_excel_mangled_date_like <- function(x) {
  x <- as.character(x)
  stringr::str_detect(x, "^[0-9]{1,2}-(Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)(\\.[0-9]+)?$")
}

looks_like_gene_symbol <- function(x) {
  x <- clean_symbol(x)

  !is.na(x) &
    x != "" &
    !is_bad_probe_like(x) &
    !is_excel_mangled_date_like(x) &
    !stringr::str_detect(x, "///|//|\\|") &
    !stringr::str_detect(x, "^[-+]") &
    !stringr::str_detect(x, "^[0-9]+$") &
    stringr::str_detect(x, "^[A-Za-z][A-Za-z0-9\\.-]{1,20}$")
}

estimate_se <- function(effect, p_value, t_stat = NA_real_) {
  effect <- safe_numeric(effect)
  p_value <- safe_numeric(p_value)
  t_stat <- safe_numeric(t_stat)

  se_from_t <- ifelse(
    !is.na(t_stat) & is.finite(t_stat) & t_stat != 0,
    abs(effect / t_stat),
    NA_real_
  )

  p_safe <- pmin(pmax(p_value, .Machine$double.xmin), 1)
  z <- stats::qnorm(p_safe / 2, lower.tail = FALSE)

  se_from_p <- ifelse(
    !is.na(z) & is.finite(z) & z > 0,
    abs(effect / z),
    NA_real_
  )

  se <- ifelse(
    !is.na(se_from_t) & is.finite(se_from_t) & se_from_t > 0,
    se_from_t,
    se_from_p
  )

  ifelse(!is.na(se) & is.finite(se) & se > 0, se, NA_real_)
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
    beta1 <- yi[[1]]
    se1 <- sei[[1]]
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
    group_by(gene_symbol_clean) %>%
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
    group_by(gene_symbol_clean) %>%
    group_modify(~{
      p_single <- if (nrow(.x) == 1) .x$P.Value[[1]] else NA_real_
      dl_random_effects(.x$logFC, .x$SE, p_single = p_single)
    }) %>%
    ungroup()

  meta <- meta_raw %>%
    left_join(meta_est, by = "gene_symbol_clean") %>%
    mutate(
      abs_beta_RE = abs(beta_RE),
      FDR_RE = stats::p.adjust(p_RE, method = "BH"),
      meta_interpretation_flag = case_when(
        k_studies >= 2 & direction_consistent & FDR_RE <= 0.05 ~ "strict_candidate",
        k_studies >= 2 & direction_consistent & FDR_RE <= 0.25 ~ "loose_candidate",
        k_studies >= 2 & direction_consistent ~ "direction_consistent_not_FDR_significant",
        k_studies >= 2 & !direction_consistent ~ "direction_inconsistent",
        k_studies == 1 ~ "single_study_trace_only",
        TRUE ~ "not_interpretable"
      )
    ) %>%
    arrange(FDR_RE, p_RE, desc(abs_beta_RE), gene_symbol_clean)

  meta
}

de_index <- safe_read_csv(de_index_path, required = TRUE)
mapping_final <- safe_read_csv(mapping_final_path, required = TRUE)
inclusion <- safe_read_csv(inclusion_path, required = TRUE)

required_inclusion_cols <- c(
  "series_id",
  "include_in_clean_mRNA_meta_core",
  "include_in_clean_mRNA_meta_sensitivity"
)

missing_inclusion_cols <- setdiff(required_inclusion_cols, names(inclusion))

if (length(missing_inclusion_cols) > 0) {
  stop("Inclusion table missing columns: ", paste(missing_inclusion_cols, collapse = ", "))
}

required_mapping_cols <- c(
  "series_id", "feature_id", "gene_symbol_clean", "mapping_status"
)

missing_mapping_cols <- setdiff(required_mapping_cols, names(mapping_final))

if (length(missing_mapping_cols) > 0) {
  stop("Final mapping table missing columns: ", paste(missing_mapping_cols, collapse = ", "))
}

usable_series <- inclusion %>%
  mutate(
    include_in_clean_mRNA_meta_core = as.logical(include_in_clean_mRNA_meta_core),
    include_in_clean_mRNA_meta_sensitivity = as.logical(include_in_clean_mRNA_meta_sensitivity)
  ) %>%
  filter(include_in_clean_mRNA_meta_sensitivity == TRUE) %>%
  select(
    series_id,
    recommended_role,
    include_in_clean_mRNA_meta_core,
    include_in_clean_mRNA_meta_sensitivity
  )

if (nrow(usable_series) == 0) {
  stop("No usable mRNA cohorts after inclusion finalization.")
}

mapping_clean <- mapping_final %>%
  mutate(
    is_final_mapped_gene = case_when(
      "is_final_mapped_gene" %in% names(mapping_final) ~ as.logical(is_final_mapped_gene),
      TRUE ~ mapping_status %in% c(
        "mapped_HGNC_like_single",
        "mapped_HGNC_like_single_Affy_recovery"
      ) &
        !is.na(gene_symbol_clean) &
        gene_symbol_clean != "" &
        looks_like_gene_symbol(gene_symbol_clean)
    )
  ) %>%
  filter(
    series_id %in% usable_series$series_id,
    is_final_mapped_gene,
    !is.na(gene_symbol_clean),
    gene_symbol_clean != "",
    looks_like_gene_symbol(gene_symbol_clean)
  ) %>%
  select(series_id, feature_id, gene_symbol_clean, mapping_status)

read_one_de <- function(series_id_i) {
  idx <- de_index %>%
    filter(series_id == series_id_i, data_layer == "mRNA", status == "ok") %>%
    slice(1)

  if (nrow(idx) == 0) {
    stop("No ok mRNA DE index row found for ", series_id_i)
  }

  de_path <- here::here(idx$de_results_file[[1]])

  if (!file.exists(de_path)) {
    stop("DE file not found for ", series_id_i, ": ", de_path)
  }

  de_tbl <- safe_read_csv(de_path, required = TRUE)

  feature_col <- first_existing_col(
    de_tbl,
    c(idx$feature_col[[1]], "feature_id", "gene_symbol", "Gene", "gene", "ID", "id", "Name", "TargetID")
  )

  logfc_col <- first_existing_col(
    de_tbl,
    c(idx$logFC_col[[1]], "logFC", "log2FC", "estimate", "effect", "beta")
  )

  p_col <- first_existing_col(
    de_tbl,
    c(idx$p_col[[1]], "P.Value", "p_value", "pvalue", "p")
  )

  adj_col <- first_existing_col(
    de_tbl,
    c(idx$adj_col[[1]], "adj.P.Val", "FDR", "padj", "q_value", "qvalue")
  )

  t_col <- first_existing_col(
    de_tbl,
    c("t", "t_stat", "statistic", "T", "moderated_t")
  )

  if (is.na(feature_col)) stop("No feature column detected in DE file for ", series_id_i)
  if (is.na(logfc_col)) stop("No logFC/effect column detected in DE file for ", series_id_i)
  if (is.na(p_col)) stop("No P.Value column detected in DE file for ", series_id_i)

  de_tbl %>%
    transmute(
      series_id = series_id_i,
      feature_id = as.character(.data[[feature_col]]),
      logFC = safe_numeric(.data[[logfc_col]]),
      P.Value = safe_numeric(.data[[p_col]]),
      adj.P.Val = if (!is.na(adj_col)) safe_numeric(.data[[adj_col]]) else NA_real_,
      t_stat = if (!is.na(t_col)) safe_numeric(.data[[t_col]]) else NA_real_,
      source_feature_col = feature_col,
      source_logFC_col = logfc_col,
      source_p_col = p_col,
      source_adj_col = adj_col,
      source_t_col = t_col
    ) %>%
    filter(!is.na(feature_id), feature_id != "") %>%
    mutate(
      SE = estimate_se(logFC, P.Value, t_stat)
    )
}

de_long_raw <- purrr::map_dfr(usable_series$series_id, read_one_de)

de_long <- de_long_raw %>%
  inner_join(mapping_clean, by = c("series_id", "feature_id")) %>%
  left_join(usable_series, by = "series_id") %>%
  mutate(
    analysis_role = recommended_role,
    analysis_set_core = include_in_clean_mRNA_meta_core,
    analysis_set_core_plus_sensitivity = include_in_clean_mRNA_meta_sensitivity
  ) %>%
  filter(
    !is.na(logFC),
    !is.na(P.Value),
    !is.na(gene_symbol_clean),
    gene_symbol_clean != ""
  ) %>%
  arrange(series_id, gene_symbol_clean, P.Value)

if (nrow(de_long) == 0) {
  stop("Clean mRNA DE long table is empty after mapping join.")
}

de_collapsed <- de_long %>%
  group_by(series_id, gene_symbol_clean) %>%
  arrange(P.Value, desc(abs(logFC)), .by_group = TRUE) %>%
  mutate(
    n_features_collapsed = n(),
    collapsed_feature_ids = paste(feature_id, collapse = ";"),
    collapse_rule = "selected_feature_with_minimum_P.Value_within_series_gene"
  ) %>%
  slice(1) %>%
  ungroup() %>%
  arrange(series_id, gene_symbol_clean)

core_df <- de_collapsed %>%
  filter(analysis_set_core == TRUE)

sens_df <- de_collapsed %>%
  filter(analysis_set_core_plus_sensitivity == TRUE)

if (n_distinct(core_df$series_id) < 2) {
  stop("Fewer than 2 core mRNA cohorts available. Stop.")
}

meta_core <- run_meta_one_set(core_df, "CORE")
meta_sens <- run_meta_one_set(sens_df, "CORE_plus_sensitivity")

strict_set <- meta_core %>%
  filter(
    k_studies >= 2,
    direction_consistent,
    !is.na(FDR_RE),
    FDR_RE <= 0.05
  ) %>%
  mutate(set_type = "strict_core_FDR_le_0.05_direction_consistent") %>%
  arrange(FDR_RE, desc(abs_beta_RE), gene_symbol_clean)

loose_set <- meta_core %>%
  filter(
    k_studies >= 2,
    direction_consistent,
    !is.na(p_RE),
    (FDR_RE <= 0.25 | p_RE <= 0.05)
  ) %>%
  mutate(set_type = "loose_core_FDR_le_0.25_or_p_le_0.05_direction_consistent") %>%
  arrange(FDR_RE, p_RE, desc(abs_beta_RE), gene_symbol_clean)

top_for_integration <- meta_core %>%
  filter(
    k_studies >= 2,
    direction_consistent,
    !is.na(p_RE)
  ) %>%
  mutate(
    integration_priority = case_when(
      FDR_RE <= 0.05 ~ "strict_FDR_0.05",
      FDR_RE <= 0.25 ~ "loose_FDR_0.25",
      p_RE <= 0.05 ~ "nominal_direction_consistent",
      TRUE ~ "direction_consistent_trace"
    )
  ) %>%
  arrange(FDR_RE, p_RE, desc(abs_beta_RE), gene_symbol_clean)

qc_summary <- bind_rows(
  tibble(section = "input", metric = "n_usable_series", value = as.character(nrow(usable_series)), details = paste(usable_series$series_id, collapse = ";")),
  tibble(section = "input", metric = "n_core_series", value = as.character(n_distinct(core_df$series_id)), details = paste(sort(unique(core_df$series_id)), collapse = ";")),
  tibble(section = "input", metric = "n_core_plus_sensitivity_series", value = as.character(n_distinct(sens_df$series_id)), details = paste(sort(unique(sens_df$series_id)), collapse = ";")),
  tibble(section = "DE_long", metric = "n_clean_gene_DE_long_rows", value = as.character(nrow(de_long)), details = NA_character_),
  tibble(section = "DE_long", metric = "n_unique_genes_long", value = as.character(n_distinct(de_long$gene_symbol_clean)), details = NA_character_),
  tibble(section = "DE_collapsed", metric = "n_collapsed_series_gene_rows", value = as.character(nrow(de_collapsed)), details = NA_character_),
  tibble(section = "DE_collapsed", metric = "n_unique_genes_collapsed", value = as.character(n_distinct(de_collapsed$gene_symbol_clean)), details = NA_character_),
  tibble(section = "meta_core", metric = "n_core_meta_rows", value = as.character(nrow(meta_core)), details = NA_character_),
  tibble(section = "meta_core", metric = "n_core_k_ge_2", value = as.character(sum(meta_core$k_studies >= 2, na.rm = TRUE)), details = NA_character_),
  tibble(section = "meta_core", metric = "n_strict_core", value = as.character(nrow(strict_set)), details = "k>=2, direction consistent, FDR<=0.05"),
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
readr::write_csv(top_for_integration, out_top_for_integration)
readr::write_csv(qc_summary, out_qc)

if (nrow(strict_set) > 0) {
} else {
}

if (nrow(loose_set) > 0) {
} else {
}
