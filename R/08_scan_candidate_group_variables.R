library(tidyverse)
library(here)
library(readr)
library(stringr)
library(purrr)

root <- here::here()

overview_path <- here::here("metadata", "GEO_core_series_overview.csv")
if (!file.exists(overview_path)) {
  stop("فایل GEO_core_series_overview.csv پیدا نشد. اول اسکریپت 01_extract_metadata_and_overview.R را اجرا کن.")
}
overview <- readr::read_csv(overview_path, show_col_types = FALSE) %>%
  mutate(series_id = as.character(series_id))

meta_files <- list.files(
  path = here::here("metadata"),
  pattern = "_sample_metadata\\.csv$",
  full.names = TRUE
)

if (length(meta_files) == 0L) {
  stop("هیچ فایل *_sample_metadata.csv در پوشه metadata پیدا نشد.")
}

scan_one_metadata <- function(path) {
  series_id <- basename(path) %>%
    str_replace("_sample_metadata\\.csv$", "")

  meta <- readr::read_csv(path, show_col_types = FALSE)

  if (nrow(meta) == 0) {
    warning("  >> metadata خالی است برای ", series_id)
    return(tibble())
  }

  col_classes <- vapply(meta, function(x) class(x)[1L], character(1L))

  meta_chr <- meta %>%
    mutate(across(everything(), as.character))

  col_names <- names(meta_chr)
  col_names_lower <- tolower(col_names)

  out_list <- map2(
    .x = col_names,
    .y = seq_along(col_names),
    .f = function(col_name, j) {
      x <- meta_chr[[j]]
      cls <- col_classes[[j]]

      vals <- x[!is.na(x)]
      n_non_na <- length(vals)
      if (n_non_na == 0L) {
        return(NULL)
      }

      uniq_vals <- unique(vals)
      n_unique <- length(uniq_vals)

      if (n_unique <= 1L) {
        return(NULL)
      }

      uniq_vals_example <- uniq_vals[seq_len(min(5L, n_unique))]
      example_values <- paste(uniq_vals_example, collapse = " | ")
      if (nchar(example_values) > 120) {
        example_values <- paste0(substr(example_values, 1, 117), "...")
      }

      vals_lower <- tolower(uniq_vals)
      colname_lower <- tolower(col_name)

      flag_name_groupish <- str_detect(
        colname_lower,
        "group|status|condition|phenotype|disease|diabet|t2d|t2dm|case|control|treatment|treat|therapy|response|responder|visit|timepoint|time_point|class|cluster|cohort|arm"
      )

      flag_val_diabetes   <- any(str_detect(vals_lower, "diabet"))
      flag_val_T2D        <- any(str_detect(vals_lower, "type 2|t2d|t2dm"))
      flag_val_T1D        <- any(str_detect(vals_lower, "type 1|t1d"))
      flag_val_control    <- any(str_detect(vals_lower, "control|non-diabet|healthy|normal"))
      flag_val_case       <- any(str_detect(vals_lower, "case"))
      flag_val_metformin  <- any(str_detect(vals_lower, "metformin"))
      flag_val_obese      <- any(str_detect(vals_lower, "obes"))
      flag_val_lean       <- any(str_detect(vals_lower, "lean|non-obese|normal weight"))
      flag_val_IR         <- any(str_detect(vals_lower, "insulin resist| ir |insulin-resist"))
      flag_val_prediab    <- any(str_detect(vals_lower, "prediabet|pre-diabet"))
      flag_val_drug       <- any(str_detect(vals_lower, "drug|placebo|treatment|treated|untreated"))
      flag_val_yesno      <- any(vals_lower %in% c("yes", "no", "y", "n", "true", "false"))

      is_low_cardinality <- n_unique >= 2L && n_unique <= 20L

      is_candidate <- is_low_cardinality && (
        flag_name_groupish |
          flag_val_diabetes |
          flag_val_T2D |
          flag_val_control |
          flag_val_case |
          flag_val_metformin |
          flag_val_obese |
          flag_val_lean |
          flag_val_IR |
          flag_val_prediab |
          flag_val_drug |
          flag_val_yesno
      )

      tibble(
        series_id        = series_id,
        column_name      = col_name,
        col_class        = cls,
        n_non_na         = n_non_na,
        n_unique         = n_unique,
        example_values   = example_values,
        flag_name_groupish = flag_name_groupish,
        flag_val_diabetes  = flag_val_diabetes,
        flag_val_T2D       = flag_val_T2D,
        flag_val_T1D       = flag_val_T1D,
        flag_val_control   = flag_val_control,
        flag_val_case      = flag_val_case,
        flag_val_metformin = flag_val_metformin,
        flag_val_obese     = flag_val_obese,
        flag_val_lean      = flag_val_lean,
        flag_val_IR        = flag_val_IR,
        flag_val_prediab   = flag_val_prediab,
        flag_val_drug      = flag_val_drug,
        flag_val_yesno     = flag_val_yesno,
        is_candidate       = is_candidate
      )
    }
  )

  out <- bind_rows(out_list)
  if (nrow(out) == 0) {
    return(tibble())
  }

  out %>%
    filter(is_candidate)
}

cand_tbl <- purrr::map_dfr(meta_files, scan_one_metadata)

if (nrow(cand_tbl) == 0L) {
  warning("هیچ ستون candidate group پیدا نشد. شاید معیارها خیلی سخت‌گیرانه‌اند.")
} else {
}

cand_with_overview <- cand_tbl %>%
  left_join(
    overview %>%
      select(series_id, data_layer, title, organism, n_samples, n_features),
    by = "series_id"
  ) %>%
  arrange(data_layer, series_id, column_name)

cand_path <- here::here("metadata", "GEO_candidate_group_variables.csv")
readr::write_csv(cand_with_overview, cand_path)

group_config_template <- cand_with_overview %>%
  transmute(
    series_id,
    data_layer,
    column_name,
    n_samples,
    n_unique,
    example_values,
    col_class,

    comparison_type = "",
    group1_label    = "",
    group2_label    = "",
    include_in_DE   = ""
  )

group_cfg_path <- here::here("metadata", "GEO_group_definition_template.csv")
readr::write_csv(group_config_template, group_cfg_path)
