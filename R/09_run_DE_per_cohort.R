suppressPackageStartupMessages({
  suppressWarnings({
    library(tidyverse)
    library(here)
    library(readr)
    library(stringr)
    library(purrr)
    library(GEOquery)
    library(Biobase)
    library(limma)
  })
})

root <- here::here()

dir.create(here::here("results"),                            showWarnings = FALSE)
dir.create(here::here("results", "tables"),                  showWarnings = FALSE)
dir.create(here::here("results", "tables", "DE_per_cohort"), showWarnings = FALSE)

group_cfg_path <- here::here("metadata", "GEO_group_definition_template.csv")
overview_path  <- here::here("metadata", "GEO_core_series_overview.csv")

if (!file.exists(group_cfg_path)) {
  stop("فایل GEO_group_definition_template.csv پیدا نشد. مطمئن شو در پوشه metadata است.")
}
if (!file.exists(overview_path)) {
  stop("فایل GEO_core_series_overview.csv پیدا نشد. اول اسکریپت 01_extract_metadata_and_overview.R را اجرا کن.")
}

group_cfg <- readr::read_csv(group_cfg_path, show_col_types = FALSE) %>%
  mutate(
    series_id       = as.character(series_id),
    data_layer      = as.character(data_layer),
    column_name     = as.character(column_name),
    comparison_type = as.character(comparison_type),
    group1_label    = as.character(group1_label),
    group2_label    = as.character(group2_label),
    include_in_DE   = as.character(include_in_DE)
  )

overview <- readr::read_csv(overview_path, show_col_types = FALSE) %>%
  mutate(series_id = as.character(series_id))

cfg_used <- group_cfg %>%
  filter(include_in_DE == "Y")

if (nrow(cfg_used) == 0) {
  stop("در فایل group_definition هیچ ردیفی با include_in_DE == 'Y' پیدا نشد. اول چند مقایسه را علامت بزن.")
}

cfg_used <- cfg_used %>%
  left_join(
    overview %>%
      select(series_id,
             data_layer_overview  = data_layer,
             n_samples_overview   = n_samples,
             n_features_overview  = n_features,
             platform,
             title,
             organism),
    by = "series_id"
  )

sanitize_for_filename <- function(x) {
  x %>%
    str_replace_all("[^A-Za-z0-9_]+", "-") %>%
    str_replace_all("-+", "-") %>%
    str_trim(side = "both")
}

run_DE_one_contrast <- function(series_id,
                                data_layer,
                                comparison_type,
                                column_name,
                                group1_label,
                                group2_label) {

  rds_path <- here::here("data", "raw", paste0(series_id, "_GEO.rds"))
  if (!file.exists(rds_path)) {
    msg <- paste0("RDS file not found for series ", series_id, ": ", rds_path)
    return(tibble::tibble(
      series_id       = series_id,
      data_layer      = data_layer,
      comparison_type = comparison_type,
      column_name     = column_name,
      group1_label    = group1_label,
      group2_label    = group2_label,
      n_samples_total = NA_integer_,
      n_group1        = NA_integer_,
      n_group2        = NA_integer_,
      n_features_used = NA_integer_,
      status          = "error",
      result_file     = NA_character_,
      error_msg       = msg
    ))
  }

  res_idx <- tryCatch(
    {

      eset <- readRDS(rds_path)
      if (!methods::is(eset, "ExpressionSet")) {
        stop("Object loaded from RDS is not an ExpressionSet.")
      }

      expr  <- Biobase::exprs(eset)
      pheno <- Biobase::pData(eset)

      expr <- as.matrix(expr)
      storage.mode(expr) <- "double"

      n_samples_total <- ncol(expr)

      if (!(column_name %in% colnames(pheno))) {
        stop(paste0("Column '", column_name, "' در pData سری ", series_id, " یافت نشد."))
      }

      max_val <- suppressWarnings(max(expr, na.rm = TRUE))
      if (is.finite(max_val) && max_val > 100) {
        expr <- log2(expr + 1)
      }

      group_raw <- as.character(pheno[[column_name]])
      group_raw[is.na(group_raw)] <- NA_character_

      keep_idx <- which(!is.na(group_raw) & group_raw %in% c(group1_label, group2_label))
      if (length(keep_idx) < 4) {
        stop(paste0("نمونه‌های کافی برای دو گروه در سری ", series_id,
                    " وجود ندارد (کمتر از 4 نمونه برای مجموع دو گروه)."))
      }

      group_sub <- factor(group_raw[keep_idx],
                          levels = c(group1_label, group2_label))

      n_group1 <- sum(group_sub == group1_label)
      n_group2 <- sum(group_sub == group2_label)

      if (n_group1 < 2 || n_group2 < 2) {
        stop(paste0("نمونه‌های کافی در هر گروه برای سری ", series_id,
                    " وجود ندارد (group1=", n_group1, ", group2=", n_group2, ")."))
      }

      expr_sub <- expr[, keep_idx, drop = FALSE]

      finite_counts <- rowSums(!is.na(expr_sub))
      base_rows <- finite_counts >= 2

      if (any(base_rows)) {
        expr_tmp <- expr_sub[base_rows, , drop = FALSE]
      } else {
        expr_tmp <- expr_sub
      }

      row_var <- suppressWarnings(apply(expr_tmp, 1, stats::var, na.rm = TRUE))
      var_rows <- row_var > 0

      if (any(var_rows)) {
        expr_filt <- expr_tmp[var_rows, , drop = FALSE]
      } else {

        expr_filt <- expr_tmp
      }

      if (nrow(expr_filt) == 0) {
        stop(paste0("بعد از فیلتر حداقلی، هیچ ژنی برای سری ", series_id, " باقی نماند."))
      }

      design <- model.matrix(~ 0 + group_sub)
      colnames(design) <- c("group1", "group2")

      contrast_matrix <- limma::makeContrasts(
        group2_vs_group1 = group2 - group1,
        levels = design
      )

      fit  <- limma::lmFit(expr_filt, design)
      fit2 <- limma::contrasts.fit(fit, contrast_matrix)
      fit2 <- limma::eBayes(fit2)

      tt <- limma::topTable(
        fit2,
        coef   = "group2_vs_group1",
        number = Inf,
        sort.by = "P"
      )

      de_tbl <- tt %>%
        as.data.frame() %>%
        tibble::rownames_to_column(var = "feature_id") %>%
        as_tibble() %>%
        mutate(
          series_id       = series_id,
          data_layer      = data_layer,
          comparison_type = comparison_type,
          column_name     = column_name,
          group1_label    = group1_label,
          group2_label    = group2_label,
          n_group1        = n_group1,
          n_group2        = n_group2
        ) %>%
        relocate(series_id, data_layer, comparison_type, column_name,
                 group1_label, group2_label, n_group1, n_group2, feature_id)

      comp_clean <- sanitize_for_filename(comparison_type)
      out_file <- here::here(
        "results", "tables", "DE_per_cohort",
        paste0(series_id, "_", comp_clean, "_DE_results.csv")
      )

      readr::write_csv(de_tbl, out_file)

      tibble::tibble(
        series_id       = series_id,
        data_layer      = data_layer,
        comparison_type = comparison_type,
        column_name     = column_name,
        group1_label    = group1_label,
        group2_label    = group2_label,
        n_samples_total = n_samples_total,
        n_group1        = n_group1,
        n_group2        = n_group2,
        n_features_used = nrow(expr_filt),
        status          = "ok",
        result_file     = out_file,
        error_msg       = NA_character_
      )
    },
    error = function(e) {
      msg <- conditionMessage(e)
      tibble::tibble(
        series_id       = series_id,
        data_layer      = data_layer,
        comparison_type = comparison_type,
        column_name     = column_name,
        group1_label    = group1_label,
        group2_label    = group2_label,
        n_samples_total = NA_integer_,
        n_group1        = NA_integer_,
        n_group2        = NA_integer_,
        n_features_used = NA_integer_,
        status          = "error",
        result_file     = NA_character_,
        error_msg       = msg
      )
    }

  )

  return(res_idx)
}

de_index <- purrr::pmap_dfr(
  .l = list(
    series_id       = cfg_used$series_id,
    data_layer      = cfg_used$data_layer,
    comparison_type = cfg_used$comparison_type,
    column_name     = cfg_used$column_name,
    group1_label    = cfg_used$group1_label,
    group2_label    = cfg_used$group2_label
  ),
  .f = run_DE_one_contrast
)

index_path <- here::here("metadata", "GEO_DE_per_cohort_index.csv")
readr::write_csv(de_index, index_path)
