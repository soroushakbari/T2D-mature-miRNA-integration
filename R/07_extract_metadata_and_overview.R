library(tidyverse)
library(here)
library(readr)
library(stringr)
library(purrr)
library(GEOquery)
library(Biobase)

root <- here::here()

catalog_path <- here::here("metadata", "GEO_dataset_catalog_candidates_curated.csv")
status_path  <- here::here("metadata", "GEO_core_series_download_status.csv")

if (!file.exists(catalog_path)) {
  stop("فایل GEO_dataset_catalog_candidates_curated.csv پیدا نشد. مطمئن شو در پوشه metadata است.")
}
if (!file.exists(status_path)) {
  stop("فایل GEO_core_series_download_status.csv پیدا نشد. اول اسکریپت دانلود را اجرا کن.")
}

catalog_raw <- readr::read_csv(catalog_path, show_col_types = FALSE)
status_raw  <- readr::read_csv(status_path,  show_col_types = FALSE)

catalog <- catalog_raw %>%
  mutate(
    gse_id           = as.character(gse_id),
    accession        = as.character(accession),
    organism         = as.character(organism),
    data_layer       = as.character(data_layer),
    include_core     = as.character(include_core),
    include_secondary= as.character(include_secondary)
  )

status <- status_raw %>%
  mutate(
    series_id  = as.character(series_id),
    data_layer = as.character(data_layer),
    gds_type   = as.character(gds_type),
    status     = as.character(status)
  )

status_ok <- status %>%
  filter(status %in% c("ok", "exists"))

if (nrow(status_ok) == 0) {
  stop("هیچ سری با status ok/exists وجود ندارد. فایل GEO_core_series_download_status.csv را چک کن.")
}

catalog_with_series <- catalog %>%
  mutate(
    gse_id_chr    = if_else(is.na(gse_id), NA_character_, gse_id),
    accession_chr = if_else(is.na(accession), NA_character_, accession),
    series_id = case_when(
      !is.na(gse_id_chr) & gse_id_chr != "" ~ if_else(
        str_detect(gse_id_chr, "^GSE"),
        gse_id_chr,
        paste0("GSE", gse_id_chr)
      ),
      !is.na(accession_chr) & str_detect(accession_chr, "^GSE") ~ accession_chr,
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(series_id))

core_info <- status_ok %>%
  left_join(
    catalog_with_series %>%
      select(
        series_id,
        preferred_id,
        gds_id,
        gse_id,
        accession,
        search_category,
        data_layer,
        gds_type,
        title,
        summary,
        organism,
        search_term,
        include_core,
        include_secondary
      ) %>%
      distinct(series_id, .keep_all = TRUE),
    by = c("series_id", "data_layer", "gds_type")
  )

missing_catalog <- core_info %>%
  filter(is.na(title) | is.na(organism))

if (nrow(missing_catalog) > 0) {
  warning("برای بعضی سری‌ها اطلاعات کاتالوگ (title/organism) پیدا نشد. تعداد: ", nrow(missing_catalog))
}

extract_one_series <- function(series_id, data_layer, gds_type) {

  rds_path <- here::here("data", "raw", paste0(series_id, "_GEO.rds"))
  if (!file.exists(rds_path)) {
    msg <- paste0("فایل RDS برای ", series_id, " پیدا نشد: ", rds_path)
    warning(msg)
    return(
      tibble::tibble(
        series_id     = series_id,
        data_layer    = data_layer,
        gds_type      = gds_type,
        n_samples     = NA_integer_,
        n_features    = NA_integer_,
        expr_min      = NA_real_,
        expr_max      = NA_real_,
        expr_median   = NA_real_,
        expr_q99      = NA_real_,
        platform      = NA_character_,
        meta_saved    = FALSE,
        error_msg     = msg
      )
    )
  }

  res <- tryCatch(
    {
      eset <- readRDS(rds_path)

      if (is.list(eset) && !methods::is(eset, "ExpressionSet")) {

        stop("Object read from RDS is a list, not an ExpressionSet.")
      }

      expr <- Biobase::exprs(eset)
      pheno <- Biobase::pData(eset)
      platf <- Biobase::annotation(eset)

      n_samples <- ncol(expr)
      n_features <- nrow(expr)

      v <- as.numeric(expr)
      v <- v[is.finite(v)]
      expr_min    <- ifelse(length(v) > 0, min(v), NA_real_)
      expr_max    <- ifelse(length(v) > 0, max(v), NA_real_)
      expr_median <- ifelse(length(v) > 0, median(v), NA_real_)
      expr_q99    <- ifelse(length(v) > 0, quantile(v, 0.99, na.rm = TRUE), NA_real_)

      meta_out <- here::here("metadata", paste0(series_id, "_sample_metadata.csv"))
      pheno_df <- pheno %>%
        as.data.frame() %>%
        rownames_to_column(var = "sample_id")
      readr::write_csv(pheno_df, meta_out)

      tibble::tibble(
        series_id     = series_id,
        data_layer    = data_layer,
        gds_type      = gds_type,
        n_samples     = n_samples,
        n_features    = n_features,
        expr_min      = expr_min,
        expr_max      = expr_max,
        expr_median   = expr_median,
        expr_q99      = expr_q99,
        platform      = platf,
        meta_saved    = TRUE,
        error_msg     = NA_character_
      )
    },
    error = function(e) {
      msg <- conditionMessage(e)
      warning("  >> ERROR extracting ", series_id, ": ", msg)
      tibble::tibble(
        series_id     = series_id,
        data_layer    = data_layer,
        gds_type      = gds_type,
        n_samples     = NA_integer_,
        n_features    = NA_integer_,
        expr_min      = NA_real_,
        expr_max      = NA_real_,
        expr_median   = NA_real_,
        expr_q99      = NA_real_,
        platform      = NA_character_,
        meta_saved    = FALSE,
        error_msg     = msg
      )
    }
  )

  return(res)
}

extract_res <- purrr::pmap_dfr(
  .l = list(
    series_id  = core_info$series_id,
    data_layer = core_info$data_layer,
    gds_type   = core_info$gds_type
  ),
  .f = extract_one_series
)

overview <- core_info %>%
  select(
    series_id,
    preferred_id,
    gds_id,
    gse_id,
    accession,
    search_category,
    data_layer,
    gds_type,
    title,
    summary,
    organism,
    search_term,
    include_core,
    include_secondary
  ) %>%
  distinct(series_id, .keep_all = TRUE) %>%
  right_join(
    extract_res,
    by = c("series_id", "data_layer", "gds_type")
  ) %>%
  arrange(data_layer, series_id)

overview_path <- here::here("metadata", "GEO_core_series_overview.csv")
readr::write_csv(overview, overview_path)
