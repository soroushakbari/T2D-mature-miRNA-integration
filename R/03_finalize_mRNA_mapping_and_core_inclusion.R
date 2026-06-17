options(stringsAsFactors = FALSE)
options(width = 180)

required_packages <- c(
  "here", "readr", "dplyr", "tidyr", "stringr",
  "purrr", "tibble", "AnnotationDbi"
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
case_when <- dplyr::case_when
distinct <- dplyr::distinct
count <- dplyr::count
slice <- dplyr::slice

root_dir <- here::here()

dir.create(here::here("metadata", "annotation"), recursive = TRUE, showWarnings = FALSE)
dir.create(here::here("results", "tables", "audit"), recursive = TRUE, showWarnings = FALSE)
dir.create(here::here("logs"), recursive = TRUE, showWarnings = FALSE)

mapping_path <- here::here("metadata", "annotation", "mRNA_feature_to_HGNC_by_series.csv")
mapping_qc_path <- here::here("metadata", "annotation", "mRNA_mapping_QC_by_series.csv")
structure_path <- here::here("results", "tables", "audit", "mRNA_feature_identifier_structure_audit.csv")
examples_path <- here::here("results", "tables", "audit", "mRNA_feature_identifier_examples_by_series.csv")
de_index_path <- here::here("metadata", "GEO_DE_per_cohort_index.csv")

out_final_mapping <- here::here("metadata", "annotation", "mRNA_feature_to_HGNC_FINAL_by_series.csv")
out_final_qc <- here::here("metadata", "annotation", "mRNA_mapping_FINAL_QC_by_series.csv")
out_inclusion <- here::here("metadata", "annotation", "mRNA_cohort_core_inclusion_status.csv")
out_affy_recovery_qc <- here::here("results", "tables", "audit", "mRNA_affymetrix_probe_recovery_QC.csv")
out_summary <- here::here("results", "tables", "audit", "mRNA_mapping_finalization_summary.csv")
out_log <- here::here("logs", "finalize_mRNA_mapping_and_core_inclusion.txt")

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

collapse_unique <- function(x, max_n = 20) {
  x <- unique(as.character(x))
  x <- x[!is.na(x) & x != ""]
  if (length(x) == 0) return(NA_character_)
  if (length(x) > max_n) return(paste0(paste(head(x, max_n), collapse = ";"), ";..."))
  paste(x, collapse = ";")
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

empty_affy_recovery_qc <- function() {
  tibble(
    series_id = character(),
    platform = character(),
    candidate_package = character(),
    package_loaded = logical(),
    keytype_used = character(),
    n_input_probes = integer(),
    n_selected_rows = integer(),
    n_single_symbol_probes = integer(),
    n_unique_symbols = integer(),
    recovery_status = character(),
    recovery_note = character()
  )
}

mapping <- safe_read_csv(mapping_path, required = TRUE)
mapping_qc <- safe_read_csv(mapping_qc_path, required = TRUE)
structure <- safe_read_csv(structure_path, required = TRUE)
examples <- safe_read_csv(examples_path, required = TRUE)
de_index <- safe_read_csv(de_index_path, required = TRUE)

required_mapping_cols <- c(
  "series_id", "platform", "feature_id", "gene_symbol_clean",
  "mapping_status", "mapping_source"
)

missing_mapping_cols <- setdiff(required_mapping_cols, names(mapping))

if (length(missing_mapping_cols) > 0) {
  stop("mRNA mapping table missing columns: ", paste(missing_mapping_cols, collapse = ", "))
}

affy_series <- structure %>%
  select(series_id, platform, n_unique_DE_features) %>%
  left_join(
    examples %>%
      filter(feature_class == "affymetrix_probe") %>%
      select(series_id, n_affy_features = n),
    by = "series_id"
  ) %>%
  filter(!is.na(n_affy_features), n_affy_features > 0)

if (nrow(affy_series) == 0) {
} else {
}

installed_pkgs <- rownames(installed.packages())

candidate_chip_pkgs <- installed_pkgs[
  stringr::str_detect(installed_pkgs, "\\.db$") &
    !stringr::str_detect(installed_pkgs, "^org\\.") &
    !installed_pkgs %in% c("GO.db", "reactome.db")
]

recovery_mapping_list <- list()
affy_recovery_qc_list <- list()

for (i in seq_len(nrow(affy_series))) {
  series_i <- affy_series$series_id[[i]]
  platform_i <- affy_series$platform[[i]]

  probes <- mapping %>%
    filter(series_id == series_i) %>%
    pull(feature_id) %>%
    unique() %>%
    as.character()

  best_recovery <- tibble()
  best_qc <- empty_affy_recovery_qc()

  for (pkg in candidate_chip_pkgs) {
    loaded <- tryCatch({
      suppressPackageStartupMessages(require(pkg, character.only = TRUE))
    }, error = function(e) FALSE)

    if (!loaded) {
      qc_i <- tibble(
        series_id = series_i,
        platform = platform_i,
        candidate_package = pkg,
        package_loaded = FALSE,
        keytype_used = NA_character_,
        n_input_probes = length(probes),
        n_selected_rows = NA_integer_,
        n_single_symbol_probes = NA_integer_,
        n_unique_symbols = NA_integer_,
        recovery_status = "package_load_failed",
        recovery_note = "Could not load chip annotation package."
      )
      affy_recovery_qc_list[[length(affy_recovery_qc_list) + 1]] <- qc_i
      next
    }

    db_obj <- tryCatch(get(pkg, envir = asNamespace(pkg)), error = function(e) NULL)

    if (is.null(db_obj)) {
      db_obj <- tryCatch(get(pkg), error = function(e) NULL)
    }

    if (is.null(db_obj)) {
      qc_i <- tibble(
        series_id = series_i,
        platform = platform_i,
        candidate_package = pkg,
        package_loaded = TRUE,
        keytype_used = NA_character_,
        n_input_probes = length(probes),
        n_selected_rows = NA_integer_,
        n_single_symbol_probes = NA_integer_,
        n_unique_symbols = NA_integer_,
        recovery_status = "db_object_not_found",
        recovery_note = "Package loaded but annotation database object could not be found."
      )
      affy_recovery_qc_list[[length(affy_recovery_qc_list) + 1]] <- qc_i
      next
    }

    kt <- tryCatch(AnnotationDbi::keytypes(db_obj), error = function(e) character())
    cols <- tryCatch(AnnotationDbi::columns(db_obj), error = function(e) character())

    possible_keytypes <- c("PROBEID", "PROBE", "ID")
    keytype_used <- possible_keytypes[possible_keytypes %in% kt][1]

    if (length(keytype_used) == 0 || is.na(keytype_used)) {
      qc_i <- tibble(
        series_id = series_i,
        platform = platform_i,
        candidate_package = pkg,
        package_loaded = TRUE,
        keytype_used = NA_character_,
        n_input_probes = length(probes),
        n_selected_rows = NA_integer_,
        n_single_symbol_probes = NA_integer_,
        n_unique_symbols = NA_integer_,
        recovery_status = "no_probe_keytype",
        recovery_note = paste("Available keytypes:", paste(kt, collapse = ";"))
      )
      affy_recovery_qc_list[[length(affy_recovery_qc_list) + 1]] <- qc_i
      next
    }

    if (!"SYMBOL" %in% cols) {
      qc_i <- tibble(
        series_id = series_i,
        platform = platform_i,
        candidate_package = pkg,
        package_loaded = TRUE,
        keytype_used = keytype_used,
        n_input_probes = length(probes),
        n_selected_rows = NA_integer_,
        n_single_symbol_probes = NA_integer_,
        n_unique_symbols = NA_integer_,
        recovery_status = "no_SYMBOL_column",
        recovery_note = paste("Available columns:", paste(cols, collapse = ";"))
      )
      affy_recovery_qc_list[[length(affy_recovery_qc_list) + 1]] <- qc_i
      next
    }

    selected <- tryCatch({
      AnnotationDbi::select(
        db_obj,
        keys = probes,
        columns = c("SYMBOL"),
        keytype = keytype_used
      )
    }, error = function(e) NULL)

    if (is.null(selected) || !is.data.frame(selected) || nrow(selected) == 0) {
      qc_i <- tibble(
        series_id = series_i,
        platform = platform_i,
        candidate_package = pkg,
        package_loaded = TRUE,
        keytype_used = keytype_used,
        n_input_probes = length(probes),
        n_selected_rows = 0L,
        n_single_symbol_probes = 0L,
        n_unique_symbols = 0L,
        recovery_status = "select_returned_empty",
        recovery_note = "AnnotationDbi::select returned no usable rows."
      )
      affy_recovery_qc_list[[length(affy_recovery_qc_list) + 1]] <- qc_i
      next
    }

    selected_clean <- selected %>%
      as_tibble() %>%
      transmute(
        feature_id = as.character(.data[[keytype_used]]),
        gene_symbol_clean = clean_symbol(as.character(SYMBOL))
      ) %>%
      filter(
        !is.na(feature_id),
        feature_id != "",
        !is.na(gene_symbol_clean),
        gene_symbol_clean != "",
        looks_like_gene_symbol(gene_symbol_clean)
      ) %>%
      distinct()

    single_symbol <- selected_clean %>%
      group_by(feature_id) %>%
      summarise(
        gene_symbol_clean = ifelse(dplyr::n_distinct(gene_symbol_clean) == 1, dplyr::first(gene_symbol_clean), NA_character_),
        n_symbols_for_probe = dplyr::n_distinct(gene_symbol_clean),
        .groups = "drop"
      ) %>%
      filter(!is.na(gene_symbol_clean))

    recovery_status_i <- case_when(
      nrow(single_symbol) >= 5000 ~ "recovery_promising",
      nrow(single_symbol) >= 1000 ~ "limited_recovery_possible",
      nrow(single_symbol) > 0 ~ "weak_recovery",
      TRUE ~ "no_recovery"
    )

    qc_i <- tibble(
      series_id = series_i,
      platform = platform_i,
      candidate_package = pkg,
      package_loaded = TRUE,
      keytype_used = keytype_used,
      n_input_probes = length(probes),
      n_selected_rows = nrow(selected),
      n_single_symbol_probes = nrow(single_symbol),
      n_unique_symbols = dplyr::n_distinct(single_symbol$gene_symbol_clean),
      recovery_status = recovery_status_i,
      recovery_note = "Affymetrix probe-to-symbol recovery attempted through installed chip annotation package."
    )

    affy_recovery_qc_list[[length(affy_recovery_qc_list) + 1]] <- qc_i

    previous_best_n <- ifelse(nrow(best_qc) == 0, -1, max(best_qc$n_single_symbol_probes, na.rm = TRUE))

    if (qc_i$n_single_symbol_probes[[1]] > previous_best_n) {
      best_qc <- qc_i
      best_recovery <- single_symbol %>%
        mutate(
          series_id = series_i,
          platform = platform_i,
          mapping_source = paste0("AnnotationDbi_chip_package:", pkg),
          mapping_status = "mapped_HGNC_like_single_Affy_recovery"
        )
    }
  }

  if (nrow(best_recovery) > 0) {
    recovery_mapping_list[[series_i]] <- best_recovery
  }
}

affy_recovery_qc <- bind_rows(affy_recovery_qc_list)

if (nrow(affy_recovery_qc) == 0) {
  affy_recovery_qc <- empty_affy_recovery_qc()
}

affy_recovery_best <- affy_recovery_qc %>%
  group_by(series_id) %>%
  arrange(desc(n_single_symbol_probes), desc(n_unique_symbols), .by_group = TRUE) %>%
  slice(1) %>%
  ungroup()

affy_recovery_mapping <- bind_rows(recovery_mapping_list)

if (nrow(affy_recovery_best) > 0) {
} else {
}

mapping_final <- mapping %>%
  mutate(
    gene_symbol_clean = as.character(gene_symbol_clean),
    mapping_status = as.character(mapping_status),
    mapping_source = as.character(mapping_source),
    original_mapping_status = mapping_status,
    original_gene_symbol_clean = gene_symbol_clean,
    Affy_recovery_applied = FALSE
  )

if (nrow(affy_recovery_mapping) > 0) {
  mapping_final <- mapping_final %>%
    left_join(
      affy_recovery_mapping %>%
        select(series_id, feature_id, recovery_gene_symbol_clean = gene_symbol_clean, recovery_mapping_source = mapping_source),
      by = c("series_id", "feature_id")
    ) %>%
    mutate(
      should_apply_recovery = mapping_status != "mapped_HGNC_like_single" &
        !is.na(recovery_gene_symbol_clean) &
        recovery_gene_symbol_clean != "",
      gene_symbol_clean = ifelse(should_apply_recovery, recovery_gene_symbol_clean, gene_symbol_clean),
      gene_symbol_raw = ifelse(should_apply_recovery, recovery_gene_symbol_clean, gene_symbol_raw),
      mapping_status = ifelse(should_apply_recovery, "mapped_HGNC_like_single_Affy_recovery", mapping_status),
      mapping_source = ifelse(should_apply_recovery, recovery_mapping_source, mapping_source),
      Affy_recovery_applied = should_apply_recovery
    ) %>%
    select(-recovery_gene_symbol_clean, -recovery_mapping_source, -should_apply_recovery)
}

mapping_final <- mapping_final %>%
  mutate(
    is_final_mapped_gene = mapping_status %in% c(
      "mapped_HGNC_like_single",
      "mapped_HGNC_like_single_Affy_recovery"
    ) &
      !is.na(gene_symbol_clean) &
      gene_symbol_clean != "" &
      looks_like_gene_symbol(gene_symbol_clean)
  )

final_qc <- mapping_final %>%
  group_by(series_id, platform) %>%
  summarise(
    n_features_total = n(),
    n_features_mapped = sum(is_final_mapped_gene, na.rm = TRUE),
    pct_features_mapped = round(100 * n_features_mapped / n_features_total, 3),
    n_unique_genes = dplyr::n_distinct(gene_symbol_clean[is_final_mapped_gene]),
    n_unmapped = sum(mapping_status == "unmapped_no_gene_symbol", na.rm = TRUE),
    n_ambiguous_multiple_gene_symbols = sum(mapping_status == "ambiguous_multiple_gene_symbols", na.rm = TRUE),
    n_Affy_recovery_applied = sum(Affy_recovery_applied, na.rm = TRUE),
    final_mapping_quality_flag = case_when(
      pct_features_mapped >= 50 & n_unique_genes >= 8000 ~ "good",
      pct_features_mapped >= 30 & n_unique_genes >= 5000 ~ "partial_usable_needs_review",
      pct_features_mapped > 0 & n_unique_genes >= 1000 ~ "limited_sensitivity_only",
      pct_features_mapped > 0 ~ "poor_mapping",
      TRUE ~ "failed_no_mapping"
    ),
    .groups = "drop"
  ) %>%
  left_join(
    mapping_qc %>%
      select(series_id, original_mapping_quality_flag = mapping_quality_flag),
    by = "series_id"
  ) %>%
  arrange(final_mapping_quality_flag, series_id)

feature_class_wide <- examples %>%
  select(series_id, feature_class, n) %>%
  tidyr::pivot_wider(
    names_from = feature_class,
    values_from = n,
    values_fill = 0
  )

ensure_col <- function(df, colname) {
  if (!colname %in% names(df)) {
    df[[colname]] <- 0L
  }
  df
}

feature_class_wide <- feature_class_wide %>%
  ensure_col("gene_symbol_like") %>%
  ensure_col("affymetrix_probe") %>%
  ensure_col("other_or_mixed")

inclusion <- final_qc %>%
  left_join(
    structure %>%
      select(series_id, platform_from_structure = platform, n_unique_DE_features),
    by = "series_id"
  ) %>%
  left_join(feature_class_wide, by = "series_id") %>%
  mutate(
    pct_feature_ids_gene_symbol_like = round(100 * gene_symbol_like / n_features_total, 3),
    pct_feature_ids_affymetrix_probe = round(100 * affymetrix_probe / n_features_total, 3),
    include_in_clean_mRNA_meta_core = case_when(
      final_mapping_quality_flag %in% c("good", "partial_usable_needs_review") &
        pct_feature_ids_gene_symbol_like >= 95 ~ TRUE,
      TRUE ~ FALSE
    ),
    include_in_clean_mRNA_meta_sensitivity = case_when(
      include_in_clean_mRNA_meta_core ~ TRUE,
      final_mapping_quality_flag %in% c("good", "partial_usable_needs_review", "limited_sensitivity_only") &
        n_Affy_recovery_applied >= 1000 ~ TRUE,
      TRUE ~ FALSE
    ),
    recommended_role = case_when(
      include_in_clean_mRNA_meta_core ~ "core",
      include_in_clean_mRNA_meta_sensitivity & !include_in_clean_mRNA_meta_core ~ "sensitivity_only",
      TRUE ~ "exclude_from_clean_gene_meta"
    ),
    exclusion_reason = case_when(
      include_in_clean_mRNA_meta_core ~ "Included in core clean gene-level mRNA meta-analysis.",
      include_in_clean_mRNA_meta_sensitivity ~ "Not core; included only as sensitivity after probe-to-symbol recovery.",
      final_mapping_quality_flag == "failed_no_mapping" ~ "Excluded: no usable gene-level mapping.",
      final_mapping_quality_flag == "poor_mapping" ~ "Excluded: mapping too poor for clean mRNA meta-analysis.",
      pct_feature_ids_gene_symbol_like < 95 & n_Affy_recovery_applied == 0 ~ "Excluded: feature IDs are not defensible gene symbols and no recovery mapping applied.",
      TRUE ~ "Excluded or requires manual/platform-specific review."
    )
  ) %>%
  select(
    series_id,
    platform,
    recommended_role,
    include_in_clean_mRNA_meta_core,
    include_in_clean_mRNA_meta_sensitivity,
    final_mapping_quality_flag,
    original_mapping_quality_flag,
    n_features_total,
    n_features_mapped,
    pct_features_mapped,
    n_unique_genes,
    n_Affy_recovery_applied,
    pct_feature_ids_gene_symbol_like,
    pct_feature_ids_affymetrix_probe,
    exclusion_reason
  ) %>%
  arrange(
    factor(recommended_role, levels = c("core", "sensitivity_only", "exclude_from_clean_gene_meta")),
    series_id
  )

n_core <- sum(inclusion$include_in_clean_mRNA_meta_core, na.rm = TRUE)
n_sens_only <- sum(inclusion$recommended_role == "sensitivity_only", na.rm = TRUE)
n_excluded <- sum(inclusion$recommended_role == "exclude_from_clean_gene_meta", na.rm = TRUE)

if (n_core < 2) {
  stop(
    "Only ", n_core,
    " mRNA cohorts pass core inclusion. Need at least 2 for clean mRNA meta. Stop."
  )
}

summary_tbl <- bind_rows(
  tibble(section = "final_mapping", metric = "n_total_feature_series_pairs", value = as.character(nrow(mapping_final)), details = NA_character_),
  tibble(section = "final_mapping", metric = "n_final_mapped_gene_pairs", value = as.character(sum(mapping_final$is_final_mapped_gene, na.rm = TRUE)), details = NA_character_),
  tibble(section = "inclusion", metric = "n_core_mRNA_cohorts", value = as.character(n_core), details = "Used for primary clean gene-level mRNA meta-analysis."),
  tibble(section = "inclusion", metric = "n_sensitivity_only_mRNA_cohorts", value = as.character(n_sens_only), details = "Used only for sensitivity analysis."),
  tibble(section = "inclusion", metric = "n_excluded_mRNA_cohorts", value = as.character(n_excluded), details = "Excluded from clean gene-level meta-analysis.")
)

readr::write_csv(mapping_final, out_final_mapping)
readr::write_csv(final_qc, out_final_qc)
readr::write_csv(inclusion, out_inclusion)
readr::write_csv(affy_recovery_qc, out_affy_recovery_qc)
readr::write_csv(summary_tbl, out_summary)
