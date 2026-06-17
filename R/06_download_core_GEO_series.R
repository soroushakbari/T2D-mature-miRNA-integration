library(tidyverse)
library(here)
library(readr)
library(stringr)
library(purrr)
library(GEOquery)
library(Biobase)

root <- here::here()

catalog_path <- here::here("metadata", "GEO_dataset_catalog_candidates_curated.csv")

if (!file.exists(catalog_path)) {
  stop("فایل GEO_dataset_catalog_candidates_curated.csv در پوشه metadata پیدا نشد. مسیر را چک کن.")
}

catalog_raw <- readr::read_csv(catalog_path, show_col_types = FALSE)

catalog <- catalog_raw %>%
  mutate(
    gse_id       = as.character(gse_id),
    accession    = as.character(accession),
    organism     = as.character(organism),
    data_layer   = as.character(data_layer),
    include_core = as.character(include_core)
  )

core_tbl <- catalog %>%
  mutate(
    organism_lower = tolower(if_else(is.na(organism), "", organism)),
    gse_id_chr     = if_else(is.na(gse_id), NA_character_, gse_id),
    accession_chr  = if_else(is.na(accession), NA_character_, accession)
  ) %>%
  filter(
    include_core == "Y",
    str_detect(organism_lower, "homo sapiens")
  ) %>%
  mutate(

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
  filter(!is.na(series_id)) %>%
  distinct(series_id, .keep_all = TRUE) %>%
  arrange(data_layer, series_id)

if (nrow(core_tbl) == 0) {
  stop("هیچ دیتاست core با series_id معتبر (GSE...) پیدا نشد. CSV یا include_core را چک کن.")
}

download_one_series <- function(series_id, data_layer, gds_type) {

  out_file <- here::here("data", "raw", paste0(series_id, "_GEO.rds"))

  if (file.exists(out_file)) {
    return(tibble::tibble(
      series_id   = series_id,
      data_layer  = data_layer,
      gds_type    = gds_type,
      status      = "exists",
      n_samples   = NA_integer_,
      n_features  = NA_integer_,
      error_msg   = NA_character_
    ))
  }

  res <- tryCatch(
    {
      gset <- GEOquery::getGEO(series_id, GSEMatrix = TRUE, getGPL = FALSE)

      if (is.list(gset)) {
        eset <- gset[[1L]]
      } else {
        eset <- gset
      }

      expr <- Biobase::exprs(eset)
      n_samples <- ncol(expr)
      n_features <- nrow(expr)

      saveRDS(eset, out_file)

      tibble::tibble(
        series_id   = series_id,
        data_layer  = data_layer,
        gds_type    = gds_type,
        status      = "ok",
        n_samples   = n_samples,
        n_features  = n_features,
        error_msg   = NA_character_
      )
    },
    error = function(e) {
      msg <- conditionMessage(e)
      tibble::tibble(
        series_id   = series_id,
        data_layer  = data_layer,
        gds_type    = gds_type,
        status      = "error",
        n_samples   = NA_integer_,
        n_features  = NA_integer_,
        error_msg   = msg
      )
    }
  )

  return(res)
}

download_status <- purrr::pmap_dfr(
  .l = list(
    series_id  = core_tbl$series_id,
    data_layer = core_tbl$data_layer,
    gds_type   = core_tbl$gds_type
  ),
  .f = download_one_series
)

status_path <- here::here("metadata", "GEO_core_series_download_status.csv")
readr::write_csv(download_status, status_path)
