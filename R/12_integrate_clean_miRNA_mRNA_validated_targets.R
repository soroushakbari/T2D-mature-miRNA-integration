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

select <- dplyr::select
filter <- dplyr::filter
mutate <- dplyr::mutate
transmute <- dplyr::transmute
arrange <- dplyr::arrange
summarise <- dplyr::summarise
group_by <- dplyr::group_by
ungroup <- dplyr::ungroup
left_join <- dplyr::left_join
inner_join <- dplyr::inner_join
case_when <- dplyr::case_when
distinct <- dplyr::distinct
slice_head <- dplyr::slice_head
n_distinct <- dplyr::n_distinct
first <- dplyr::first
n <- dplyr::n

root_dir <- here::here()

dir.create(here::here("results", "tables", "integration"), recursive = TRUE, showWarnings = FALSE)
dir.create(here::here("results", "tables", "audit"), recursive = TRUE, showWarnings = FALSE)
dir.create(here::here("logs"), recursive = TRUE, showWarnings = FALSE)

mirna_core_path <- here::here("results", "tables", "meta", "clean_T2D_miRNA_meta_by_miRNA_CORE.csv")
mirna_strict_path <- here::here("results", "tables", "meta", "clean_T2D_miRNA_meta_sets_strict.csv")
mirna_loose_path <- here::here("results", "tables", "meta", "clean_T2D_miRNA_meta_sets_loose.csv")

mrna_core_path <- here::here("results", "tables", "meta", "clean_T2D_mRNA_meta_by_gene_CORE.csv")
mrna_strict_path <- here::here("results", "tables", "meta", "clean_T2D_mRNA_meta_sets_strict.csv")
mrna_loose_path <- here::here("results", "tables", "meta", "clean_T2D_mRNA_meta_sets_loose.csv")
gene_symbol_audit_path <- here::here("results", "tables", "integration", "mRNA_meta_gene_symbol_official_mapping_audit.csv")

target_resource_candidates <- c(
  here::here("results", "tables", "integration", "T2D_miRNA_mRNA_validated_pairs.csv"),
  here::here("results", "tables", "integration", "T2D_miRNA_mRNA_validated_pairs_with_direction.csv"),
  here::here("results", "tables", "integration", "T2D_Tier1_miRNA_mRNA_canonical_pairs.csv"),
  here::here("results", "tables", "integration", "T2D_miRNA_mRNA_anticor_canonical_pairs.csv"),
  here::here("results", "tables", "integration", "T2D_Tier1_target_genes_by_miRNA.csv")
)

out_resource_qc <- here::here("results", "tables", "audit", "clean_target_integration_resource_selection_QC.csv")
out_all_pairs <- here::here("results", "tables", "integration", "clean_T2D_miRNA_mRNA_validated_target_pairs_current_meta.csv")
out_anticor_pairs <- here::here("results", "tables", "integration", "clean_T2D_miRNA_mRNA_anticorrelated_target_pairs_current_meta.csv")
out_summary_by_mirna <- here::here("results", "tables", "integration", "clean_T2D_miRNA_target_integration_summary_by_miRNA.csv")
out_top_genes_by_mirna <- here::here("results", "tables", "integration", "clean_T2D_miRNA_target_top_genes_by_miRNA.csv")
out_qc <- here::here("results", "tables", "integration", "clean_T2D_miRNA_mRNA_target_integration_QC.csv")
out_log <- here::here("logs", "integrate_clean_miRNA_mRNA_validated_targets.txt")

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

collapse_unique <- function(x, max_n = 30) {
  x <- unique(as.character(x))
  x <- x[!is.na(x) & x != ""]
  if (length(x) == 0) return(NA_character_)
  if (length(x) > max_n) return(paste0(paste(head(x, max_n), collapse = ";"), ";..."))
  paste(x, collapse = ";")
}

safe_numeric <- function(x) {
  suppressWarnings(as.numeric(x))
}

normalize_mirna <- function(x) {
  x <- as.character(x)
  x <- stringr::str_squish(x)
  x <- stringr::str_replace_all(x, "_", "-")
  x <- stringr::str_replace(x, stringr::regex("^hsa-mir-", ignore_case = TRUE), "hsa-miR-")
  x <- stringr::str_replace(x, stringr::regex("^hsa-miR-", ignore_case = TRUE), "hsa-miR-")
  x <- stringr::str_replace(x, stringr::regex("^hsa-let-", ignore_case = TRUE), "hsa-let-")
  x
}

is_mature_like_mirna <- function(x) {
  x <- normalize_mirna(x)
  stringr::str_detect(x, "^hsa-(miR|let)-[A-Za-z0-9]+(-[A-Za-z0-9]+)*-(3p|5p)$")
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

detect_mirna_col <- function(df) {
  first_existing_col(
    df,
    c(
      "mirna_mature_id", "mirna_id", "miRNA_id", "miRNA", "mirna",
      "mature_miRNA", "mature_mirna", "mature_id", "miRNA_ID"
    )
  )
}

detect_gene_col <- function(df) {
  first_existing_col(
    df,
    c(
      "gene_symbol", "gene_symbol_clean", "target_symbol", "target_symbol_clean",
      "target_gene", "Gene Symbol", "Gene.Symbol", "SYMBOL", "symbol",
      "gene", "Gene", "TargetGene", "targetGene"
    )
  )
}

detect_optional_col <- function(df, candidates) {
  first_existing_col(df, candidates)
}

make_metric <- function(section, metric, value, details = NA_character_) {
  tibble(
    section = as.character(section),
    metric = as.character(metric),
    value = as.character(value),
    details = as.character(details)
  )
}

is_opposite_direction <- function(mirna_direction, gene_direction) {
  dplyr::case_when(
    mirna_direction == "up_in_T2D" & gene_direction == "down_in_T2D" ~ TRUE,
    mirna_direction == "down_in_T2D" & gene_direction == "up_in_T2D" ~ TRUE,
    TRUE ~ FALSE
  )
}

safe_max_numeric <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[!is.na(x) & is.finite(x)]
  if (length(x) == 0) return(NA_real_)
  max(x)
}

safe_median_numeric <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[!is.na(x) & is.finite(x)]
  if (length(x) == 0) return(NA_real_)
  stats::median(x)
}

mirna_core <- safe_read_csv(mirna_core_path, required = TRUE)
mirna_strict <- safe_read_csv(mirna_strict_path, required = TRUE)
mirna_loose <- safe_read_csv(mirna_loose_path, required = TRUE)

mrna_core <- safe_read_csv(mrna_core_path, required = TRUE)
mrna_strict <- safe_read_csv(mrna_strict_path, required = TRUE)
mrna_loose <- safe_read_csv(mrna_loose_path, required = TRUE)
gene_symbol_audit <- safe_read_csv(gene_symbol_audit_path, required = TRUE)

required_mirna_cols <- c("mirna_mature_id", "beta_RE", "p_RE", "FDR_RE", "k_studies", "dominant_direction", "direction_consistent")
missing_mirna_cols <- setdiff(required_mirna_cols, names(mirna_core))
if (length(missing_mirna_cols) > 0) {
  stop("miRNA core meta missing columns: ", paste(missing_mirna_cols, collapse = ", "))
}

required_mrna_cols <- c("gene_symbol_clean", "beta_RE", "p_RE", "FDR_RE", "k_studies", "dominant_direction", "direction_consistent")
missing_mrna_cols <- setdiff(required_mrna_cols, names(mrna_core))
if (length(missing_mrna_cols) > 0) {
  stop("mRNA core meta missing columns: ", paste(missing_mrna_cols, collapse = ", "))
}

strict_mirna_ids <- mirna_strict %>%
  transmute(mirna_mature_id = normalize_mirna(mirna_mature_id)) %>%
  filter(is_mature_like_mirna(mirna_mature_id)) %>%
  distinct()

loose_mirna_ids <- mirna_loose %>%
  transmute(mirna_mature_id = normalize_mirna(mirna_mature_id)) %>%
  filter(is_mature_like_mirna(mirna_mature_id)) %>%
  distinct()

strict_mrna_genes <- mrna_strict %>%
  transmute(gene_symbol_clean = clean_symbol(gene_symbol_clean)) %>%
  filter(!is.na(gene_symbol_clean), gene_symbol_clean != "") %>%
  distinct()

loose_mrna_genes <- mrna_loose %>%
  transmute(gene_symbol_clean = clean_symbol(gene_symbol_clean)) %>%
  filter(!is.na(gene_symbol_clean), gene_symbol_clean != "") %>%
  distinct()

mirna_meta_clean <- mirna_core %>%
  transmute(
    mirna_mature_id = normalize_mirna(mirna_mature_id),
    mirna_beta_RE = safe_numeric(beta_RE),
    mirna_p_RE = safe_numeric(p_RE),
    mirna_FDR_RE = safe_numeric(FDR_RE),
    mirna_k = as.integer(k_studies),
    mirna_direction = as.character(dominant_direction),
    mirna_direction_consistent = as.logical(direction_consistent),
    mirna_meta_flag = as.character(meta_interpretation_flag),
    mirna_priority_set = dplyr::case_when(
      mirna_mature_id %in% strict_mirna_ids$mirna_mature_id ~ "strict",
      mirna_mature_id %in% loose_mirna_ids$mirna_mature_id ~ "loose",
      TRUE ~ "core_trace"
    )
  ) %>%
  filter(is_mature_like_mirna(mirna_mature_id))

mrna_meta_clean <- mrna_core %>%
  transmute(
    gene_symbol_clean = clean_symbol(gene_symbol_clean),
    gene_beta_RE = safe_numeric(beta_RE),
    gene_p_RE = safe_numeric(p_RE),
    gene_FDR_RE = safe_numeric(FDR_RE),
    gene_k = as.integer(k_studies),
    gene_direction = as.character(dominant_direction),
    gene_direction_consistent = as.logical(direction_consistent),
    gene_meta_flag = as.character(meta_interpretation_flag),
    gene_priority_set = dplyr::case_when(
      gene_symbol_clean %in% strict_mrna_genes$gene_symbol_clean ~ "strict",
      gene_symbol_clean %in% loose_mrna_genes$gene_symbol_clean ~ "loose",
      TRUE ~ "core_trace"
    )
  ) %>%
  filter(!is.na(gene_symbol_clean), gene_symbol_clean != "")

gene_symbol_filter <- gene_symbol_audit %>%
  transmute(
    gene_symbol_clean = clean_symbol(gene_symbol_clean),
    orgHs_mappable = as.logical(orgHs_mappable),
    gene_symbol_class_for_integration = as.character(gene_symbol_class_for_integration),
    ENTREZID_examples = as.character(ENTREZID_examples),
    GENENAME_examples = as.character(GENENAME_examples)
  ) %>%
  distinct()

resource_qc_list <- list()
selected_resource <- NULL
selected_resource_path <- NA_character_
selected_resource_rel <- NA_character_

for (path_i in target_resource_candidates) {
  rel_i <- stringr::str_replace(path_i, fixed(root_dir), "")
  rel_i <- stringr::str_replace(rel_i, "^/|^\\\\", "")

  exists_i <- file.exists(path_i)
  size_i <- if (exists_i) file.info(path_i)$size else NA_real_

  if (!exists_i || is.na(size_i) || size_i == 0) {
    resource_qc_list[[length(resource_qc_list) + 1]] <- tibble(
      rel_path = rel_i,
      exists = exists_i,
      size_bytes = size_i,
      read_status = ifelse(exists_i, "empty_or_zero_size", "missing"),
      n_rows = NA_integer_,
      n_cols = NA_integer_,
      mirna_col = NA_character_,
      gene_col = NA_character_,
      selected = FALSE,
      reason = "not usable"
    )
    next
  }

  tbl_i <- tryCatch(
    readr::read_csv(path_i, show_col_types = FALSE, guess_max = 100000),
    error = function(e) NULL
  )

  if (is.null(tbl_i) || !is.data.frame(tbl_i) || nrow(tbl_i) == 0) {
    resource_qc_list[[length(resource_qc_list) + 1]] <- tibble(
      rel_path = rel_i,
      exists = TRUE,
      size_bytes = size_i,
      read_status = "read_failed_or_empty",
      n_rows = NA_integer_,
      n_cols = NA_integer_,
      mirna_col = NA_character_,
      gene_col = NA_character_,
      selected = FALSE,
      reason = "could not read"
    )
    next
  }

  mirna_col_i <- detect_mirna_col(tbl_i)
  gene_col_i <- detect_gene_col(tbl_i)

  usable_i <- !is.na(mirna_col_i) && !is.na(gene_col_i)

  resource_qc_list[[length(resource_qc_list) + 1]] <- tibble(
    rel_path = rel_i,
    exists = TRUE,
    size_bytes = size_i,
    read_status = "read_ok",
    n_rows = nrow(tbl_i),
    n_cols = ncol(tbl_i),
    mirna_col = mirna_col_i,
    gene_col = gene_col_i,
    selected = FALSE,
    reason = ifelse(usable_i, "usable_candidate", "missing miRNA or gene column")
  )

  if (usable_i && is.null(selected_resource)) {
    selected_resource <- tbl_i
    selected_resource_path <- path_i
    selected_resource_rel <- rel_i
  }
}

resource_qc <- bind_rows(resource_qc_list) %>%
  mutate(
    selected = rel_path == selected_resource_rel,
    reason = ifelse(selected, "selected_primary_target_resource", reason)
  )

readr::write_csv(resource_qc, out_resource_qc)

if (is.null(selected_resource)) {
  stop("No usable target-resource file found among ranked candidates.")
}

mirna_col <- detect_mirna_col(selected_resource)
gene_col <- detect_gene_col(selected_resource)

n_databases_col <- detect_optional_col(selected_resource, c("n_databases", "n_database", "n_sources", "supporting_databases"))
databases_col <- detect_optional_col(selected_resource, c("databases", "database", "sources", "source_databases"))
n_records_col <- detect_optional_col(selected_resource, c("n_records", "records", "n_evidence_records"))

target_pairs <- selected_resource %>%
  transmute(
    source_file = selected_resource_rel,
    mirna_mature_id = normalize_mirna(as.character(.data[[mirna_col]])),
    gene_symbol_clean = clean_symbol(as.character(.data[[gene_col]])),
    target_n_databases = if (!is.na(n_databases_col)) safe_numeric(.data[[n_databases_col]]) else NA_real_,
    target_databases = if (!is.na(databases_col)) as.character(.data[[databases_col]]) else NA_character_,
    target_n_records = if (!is.na(n_records_col)) safe_numeric(.data[[n_records_col]]) else NA_real_
  ) %>%
  filter(
    is_mature_like_mirna(mirna_mature_id),
    !is.na(gene_symbol_clean),
    gene_symbol_clean != ""
  ) %>%
  distinct()

target_pairs_collapsed <- target_pairs %>%
  group_by(mirna_mature_id, gene_symbol_clean) %>%
  summarise(
    source_files = collapse_unique(source_file, max_n = 10),
    target_n_databases = safe_max_numeric(target_n_databases),
    target_databases = collapse_unique(target_databases, max_n = 20),
    target_n_records = safe_max_numeric(target_n_records),
    .groups = "drop"
  ) %>%
  mutate(
    target_evidence_tier = dplyr::case_when(
      !is.na(target_n_databases) & target_n_databases >= 2 ~ "multi_database",
      !is.na(target_n_records) & target_n_records >= 2 ~ "multi_record",
      TRUE ~ "single_or_unspecified"
    )
  )

integrated_pairs <- target_pairs_collapsed %>%
  inner_join(mirna_meta_clean, by = "mirna_mature_id") %>%
  inner_join(mrna_meta_clean, by = "gene_symbol_clean") %>%
  left_join(gene_symbol_filter, by = "gene_symbol_clean") %>%
  mutate(
    orgHs_mappable = ifelse(is.na(orgHs_mappable), FALSE, orgHs_mappable),
    anti_correlated = is_opposite_direction(mirna_direction, gene_direction),
    strict_miRNA_pair = mirna_priority_set == "strict",
    loose_or_strict_miRNA_pair = mirna_priority_set %in% c("strict", "loose"),
    strict_mRNA_pair = gene_priority_set == "strict",
    loose_or_strict_mRNA_pair = gene_priority_set %in% c("strict", "loose"),
    both_direction_consistent = mirna_direction_consistent & gene_direction_consistent,
    clean_pair_scope = dplyr::case_when(
      strict_miRNA_pair & anti_correlated & orgHs_mappable & strict_mRNA_pair ~ "strict_miRNA_anticor_strict_mRNA",
      strict_miRNA_pair & anti_correlated & orgHs_mappable & loose_or_strict_mRNA_pair ~ "strict_miRNA_anticor_loose_or_strict_mRNA",
      strict_miRNA_pair & anti_correlated & orgHs_mappable ~ "strict_miRNA_anticor_mRNA_core",
      strict_miRNA_pair & orgHs_mappable ~ "strict_miRNA_target_mRNA_core_not_anticor",
      loose_or_strict_miRNA_pair & anti_correlated & orgHs_mappable ~ "loose_or_strict_miRNA_anticor_mRNA_core",
      TRUE ~ "other_trace"
    ),
    pair_priority_score =
      ifelse(strict_miRNA_pair, 4, ifelse(mirna_priority_set == "loose", 2, 0)) +
      ifelse(anti_correlated, 4, 0) +
      ifelse(strict_mRNA_pair, 3, ifelse(gene_priority_set == "loose", 2, 0)) +
      ifelse(orgHs_mappable, 2, 0) +
      ifelse(target_evidence_tier == "multi_database", 2,
             ifelse(target_evidence_tier == "multi_record", 1, 0)) +
      pmin(-log10(pmax(gene_FDR_RE, .Machine$double.xmin)), 10) / 5,
    pair_rank_basis = "strict_miRNA + anti-correlation + mRNA support + orgHs mappability + target evidence"
  ) %>%
  arrange(
    desc(strict_miRNA_pair),
    desc(anti_correlated),
    desc(orgHs_mappable),
    desc(strict_mRNA_pair),
    desc(pair_priority_score),
    gene_FDR_RE,
    gene_symbol_clean
  )

anticor_pairs <- integrated_pairs %>%
  filter(
    strict_miRNA_pair,
    anti_correlated,
    orgHs_mappable,
    both_direction_consistent
  ) %>%
  arrange(desc(pair_priority_score), gene_FDR_RE, gene_symbol_clean)

summary_by_mirna <- integrated_pairs %>%
  group_by(mirna_mature_id) %>%
  summarise(
    mirna_priority_set = dplyr::first(mirna_priority_set),
    mirna_beta_RE = dplyr::first(mirna_beta_RE),
    mirna_FDR_RE = dplyr::first(mirna_FDR_RE),
    mirna_k = dplyr::first(mirna_k),
    mirna_direction = dplyr::first(mirna_direction),
    n_validated_targets_in_clean_mRNA_meta = dplyr::n_distinct(gene_symbol_clean),
    n_orgHs_mappable_targets = dplyr::n_distinct(gene_symbol_clean[orgHs_mappable]),
    n_anti_correlated_targets = dplyr::n_distinct(gene_symbol_clean[anti_correlated & orgHs_mappable & both_direction_consistent]),
    n_anti_correlated_strict_mRNA_targets = dplyr::n_distinct(gene_symbol_clean[anti_correlated & orgHs_mappable & both_direction_consistent & gene_priority_set == "strict"]),
    n_anti_correlated_loose_or_strict_mRNA_targets = dplyr::n_distinct(gene_symbol_clean[anti_correlated & orgHs_mappable & both_direction_consistent & gene_priority_set %in% c("strict", "loose")]),
    n_multi_database_anti_correlated_targets = dplyr::n_distinct(gene_symbol_clean[anti_correlated & orgHs_mappable & both_direction_consistent & target_evidence_tier == "multi_database"]),
    top_anti_correlated_targets = collapse_unique(
      gene_symbol_clean[anti_correlated & orgHs_mappable & both_direction_consistent],
      max_n = 20
    ),
    median_gene_FDR_anti_correlated = safe_median_numeric(gene_FDR_RE[anti_correlated & orgHs_mappable & both_direction_consistent]),
    max_pair_priority_score = safe_max_numeric(pair_priority_score[anti_correlated & orgHs_mappable & both_direction_consistent]),
    .groups = "drop"
  ) %>%
  mutate(
    integration_support_flag = dplyr::case_when(
      mirna_priority_set == "strict" &
        n_anti_correlated_loose_or_strict_mRNA_targets >= 10 &
        n_anti_correlated_strict_mRNA_targets >= 2 ~ "strong_clean_target_support",
      mirna_priority_set == "strict" &
        n_anti_correlated_targets >= 10 ~ "moderate_clean_target_support",
      mirna_priority_set == "strict" &
        n_anti_correlated_targets > 0 ~ "weak_clean_target_support",
      TRUE ~ "non_strict_or_trace"
    )
  ) %>%
  arrange(
    desc(mirna_priority_set == "strict"),
    desc(integration_support_flag == "strong_clean_target_support"),
    desc(n_anti_correlated_loose_or_strict_mRNA_targets),
    mirna_FDR_RE
  )

top_genes_by_mirna <- anticor_pairs %>%
  group_by(mirna_mature_id) %>%
  arrange(desc(pair_priority_score), gene_FDR_RE, desc(abs(gene_beta_RE)), .by_group = TRUE) %>%
  slice_head(n = 30) %>%
  ungroup() %>%
  select(
    mirna_mature_id,
    gene_symbol_clean,
    target_evidence_tier,
    target_n_databases,
    target_databases,
    target_n_records,
    mirna_beta_RE,
    mirna_FDR_RE,
    mirna_direction,
    gene_beta_RE,
    gene_FDR_RE,
    gene_direction,
    gene_priority_set,
    gene_meta_flag,
    ENTREZID_examples,
    GENENAME_examples,
    pair_priority_score,
    clean_pair_scope
  )

qc <- bind_rows(
  make_metric("resource", "selected_target_resource", selected_resource_rel, "Only miRNA-gene target evidence columns were reused."),
  make_metric("resource", "n_target_pairs_collapsed", nrow(target_pairs_collapsed), NA),
  make_metric("integration", "n_integrated_pairs_all_clean_meta", nrow(integrated_pairs), NA),
  make_metric("integration", "n_integrated_pairs_strict_miRNA", sum(integrated_pairs$strict_miRNA_pair, na.rm = TRUE), NA),
  make_metric("integration", "n_strict_miRNA_anticorrelated_orgHs_pairs", nrow(anticor_pairs), NA),
  make_metric("integration", "n_strict_miRNAs_with_any_anticorrelated_target", dplyr::n_distinct(anticor_pairs$mirna_mature_id), NA),
  make_metric("integration", "n_strict_miRNAs_total", nrow(strict_mirna_ids), paste(strict_mirna_ids$mirna_mature_id, collapse = ";")),
  make_metric(
    "integration",
    "n_strict_miRNAs_without_anticorrelated_target",
    nrow(strict_mirna_ids) - dplyr::n_distinct(anticor_pairs$mirna_mature_id),
    paste(setdiff(strict_mirna_ids$mirna_mature_id, unique(anticor_pairs$mirna_mature_id)), collapse = ";")
  ),
  make_metric(
    "gene_filter",
    "n_pairs_removed_or_flagged_non_orgHs",
    sum(!integrated_pairs$orgHs_mappable, na.rm = TRUE),
    "Pairs are retained in all-pairs table but excluded from anticorrelated core target support."
  ),
  make_metric(
    "status",
    "readiness_for_panel_scoring",
    "Panel scoring still requires EV evidence and experimental_assay practicality audit."
  )
)

readr::write_csv(integrated_pairs, out_all_pairs)
readr::write_csv(anticor_pairs, out_anticor_pairs)
readr::write_csv(summary_by_mirna, out_summary_by_mirna)
readr::write_csv(top_genes_by_mirna, out_top_genes_by_mirna)
readr::write_csv(qc, out_qc)

if (nrow(top_genes_by_mirna) > 0) {
} else {
}
