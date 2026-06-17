options(stringsAsFactors = FALSE)
options(width = 180)

required_packages <- c(
  "here", "readr", "dplyr", "tidyr", "stringr",
  "purrr", "tibble", "Biobase"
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
  library(Biobase)
})

root_dir <- here::here()

dir.create(here::here("metadata", "annotation"), recursive = TRUE, showWarnings = FALSE)
dir.create(here::here("metadata", "external", "GEO_platform_tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(here::here("results", "tables", "audit"), recursive = TRUE, showWarnings = FALSE)
dir.create(here::here("logs"), recursive = TRUE, showWarnings = FALSE)

de_index_path <- here::here("metadata", "GEO_DE_per_cohort_index.csv")

out_mapping <- here::here("metadata", "annotation", "mRNA_feature_to_HGNC_by_series.csv")
out_qc <- here::here("metadata", "annotation", "mRNA_mapping_QC_by_series.csv")
out_column_profile <- here::here("results", "tables", "audit", "mRNA_mapping_column_profile_by_series.csv")
out_gpl_download_qc <- here::here("results", "tables", "audit", "mRNA_mapping_GEO_GPL_download_QC.csv")
out_unmapped_examples <- here::here("results", "tables", "audit", "mRNA_mapping_unmapped_feature_examples.csv")
out_ambiguous_examples <- here::here("results", "tables", "audit", "mRNA_mapping_ambiguous_feature_examples.csv")
out_log <- here::here("logs", "map_mRNA_features_to_HGNC.txt")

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

get_row_value <- function(df, col, default = NA_character_) {
  if (!col %in% names(df)) return(default)
  val <- df[[col]][[1]]
  if (length(val) == 0 || is.na(val) || val == "") return(default)
  as.character(val)
}

empty_profile_tbl <- function() {
  tibble(
    series_id = character(),
    platform = character(),
    source_name = character(),
    column_name = character(),
    n_profiled = integer(),
    pct_values_with_gene_like_token = numeric(),
    example_values = character()
  )
}

empty_evidence_tbl <- function() {
  tibble(
    series_id = character(),
    feature_id = character(),
    evidence_source = character(),
    source_column = character(),
    source_value = character(),
    gene_symbol_clean = character()
  )
}

collapse_unique <- function(x, max_n = 20) {
  x <- unique(as.character(x))
  x <- x[!is.na(x) & x != ""]
  if (length(x) == 0) return(NA_character_)
  if (length(x) > max_n) return(paste0(paste(head(x, max_n), collapse = ";"), ";..."))
  paste(x, collapse = ";")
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
    stringr::str_detect(x, "^NR_[0-9]+") |
    stringr::str_detect(x, "^XM_[0-9]+") |
    stringr::str_detect(x, "^XR_[0-9]+")
}

is_excel_mangled_date_like <- function(x) {
  x <- as.character(x)
  stringr::str_detect(x, "^[0-9]{1,2}-(Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)(\\.[0-9]+)?$")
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

split_symbol_field <- function(x) {
  x <- as.character(x)
  x <- ifelse(is.na(x), "", x)
  x <- stringr::str_replace_all(x, "\r|\n|\t", " ")
  x <- stringr::str_replace_all(x, "///|//|\\|", ";")
  x <- stringr::str_replace_all(x, ",", ";")
  x <- stringr::str_squish(x)

  parts <- strsplit(x, ";", fixed = TRUE)

  lapply(parts, function(v) {
    v <- clean_symbol(v)
    v <- v[looks_like_gene_symbol(v)]

    bad_words <- c(
      "gene", "protein", "hypothetical", "predicted", "similar", "family",
      "member", "transcript", "variant", "clone", "cdna", "mrna",
      "human", "homo", "sapiens", "chromosome", "locus", "uncharacterized",
      "null", "na", "nan", "description", "sequence", "source"
    )

    v <- v[!tolower(v) %in% bad_words]
    unique(v)
  })
}

read_eset_safely <- function(path) {
  if (!file.exists(path)) return(NULL)

  obj <- tryCatch(readRDS(path), error = function(e) NULL)
  if (is.null(obj)) return(NULL)

  if (inherits(obj, "ExpressionSet")) return(obj)

  if (is.list(obj)) {
    idx <- which(vapply(obj, function(z) inherits(z, "ExpressionSet"), logical(1)))
    if (length(idx) > 0) return(obj[[idx[[1]]]])
  }

  NULL
}

candidate_gene_symbol_cols <- function(df) {
  if (is.null(df) || !is.data.frame(df) || ncol(df) == 0) return(character())

  nms <- names(df)
  nms_low <- stringr::str_to_lower(nms)

  high_priority <- stringr::str_detect(
    nms_low,
    "gene.?symbol|symbol|hgnc|gene.?name|gene_assignment|gene.?assignment|ilmn.?gene|target.?gene|associated.?gene"
  )

  medium_priority <- stringr::str_detect(
    nms_low,
    "gene|entrez|refseq|transcript|annotation|description|title"
  )

  cols <- unique(c(nms[high_priority], nms[medium_priority]))

  cols <- cols[!stringr::str_detect(
    stringr::str_to_lower(cols),
    "^logfc$|^aveexpr$|^t$|^b$|p\\.value|adj\\.p\\.val|p_value|pvalue|fdr|q_value|qvalue|stat|coeff|stderr"
  )]

  cols
}

profile_cols_fast <- function(df, series_id, platform, source_name, max_rows = 3000) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0) return(empty_profile_tbl())

  cols <- candidate_gene_symbol_cols(df)
  if (length(cols) == 0) return(empty_profile_tbl())

  df_sample <- df[seq_len(min(nrow(df), max_rows)), , drop = FALSE]

  out <- purrr::map_dfr(cols, function(cl) {
    x <- as.character(df_sample[[cl]])
    x <- x[!is.na(x) & x != ""]

    if (length(x) == 0) {
      return(tibble(
        series_id = series_id,
        platform = platform,
        source_name = source_name,
        column_name = cl,
        n_profiled = 0L,
        pct_values_with_gene_like_token = 0,
        example_values = NA_character_
      ))
    }

    token_list <- split_symbol_field(x)
    has_token <- lengths(token_list) > 0

    tibble(
      series_id = series_id,
      platform = platform,
      source_name = source_name,
      column_name = cl,
      n_profiled = length(x),
      pct_values_with_gene_like_token = round(100 * mean(has_token), 3),
      example_values = collapse_unique(x[has_token], max_n = 8)
    )
  })

  if (is.null(out) || nrow(out) == 0) empty_profile_tbl() else out
}

extract_mapping_from_cols <- function(df, feature_col, cols, series_id, source_name) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0) return(empty_evidence_tbl())
  if (is.na(feature_col) || !(feature_col %in% names(df))) return(empty_evidence_tbl())

  cols <- cols[cols %in% names(df)]
  if (length(cols) == 0) return(empty_evidence_tbl())

  base <- df %>%
    mutate(feature_id = as.character(.data[[feature_col]])) %>%
    filter(!is.na(feature_id), feature_id != "") %>%
    select(feature_id, any_of(cols)) %>%
    distinct()

  ev <- purrr::map_dfr(cols, function(cl) {
    vals <- as.character(base[[cl]])
    token_list <- split_symbol_field(vals)

    tibble(
      feature_id = base$feature_id,
      source_column = cl,
      source_value = vals,
      gene_symbol_clean = token_list
    ) %>%
      tidyr::unnest(gene_symbol_clean) %>%
      mutate(
        series_id = series_id,
        evidence_source = source_name
      ) %>%
      select(series_id, feature_id, evidence_source, source_column, source_value, gene_symbol_clean)
  })

  if (is.null(ev) || nrow(ev) == 0) empty_evidence_tbl() else ev %>% distinct()
}

get_gpl_table <- function(platform) {
  if (is.na(platform) || platform == "") return(NULL)

  local_path <- here::here("metadata", "external", "GEO_platform_tables", paste0(platform, "_GEO_platform_table.csv"))

  if (file.exists(local_path)) {
    return(safe_read_csv(local_path, required = TRUE))
  }

  if (!requireNamespace("GEOquery", quietly = TRUE)) {
    return(NULL)
  }

  gpl_tbl <- tryCatch({
    gpl_obj <- GEOquery::getGEO(platform, AnnotGPL = FALSE)
    as_tibble(GEOquery::Table(gpl_obj))
  }, error = function(e) {
    NULL
  })

  if (!is.null(gpl_tbl) && is.data.frame(gpl_tbl) && nrow(gpl_tbl) > 0) {
    readr::write_csv(gpl_tbl, local_path)
  }

  gpl_tbl
}

match_gpl_to_features <- function(gpl_tbl, de_features) {
  if (is.null(gpl_tbl) || !is.data.frame(gpl_tbl) || nrow(gpl_tbl) == 0) {
    return(list(tbl = tibble(), key_col = NA_character_))
  }

  key_candidates <- c(
    "ID", "ID_REF", "Name", "ProbeID", "Probe_Id", "PROBEID",
    "TargetID", "ILMN_Gene", "SPOT_ID", "Reporter Identifier"
  )

  key_candidates <- unique(c(key_candidates, names(gpl_tbl)))
  key_candidates <- key_candidates[key_candidates %in% names(gpl_tbl)]

  de_features <- as.character(de_features)

  overlap <- purrr::map_dfr(key_candidates, function(cl) {
    vals <- as.character(gpl_tbl[[cl]])
    tibble(key_col = cl, n_overlap = sum(vals %in% de_features, na.rm = TRUE))
  }) %>%
    arrange(desc(n_overlap))

  if (nrow(overlap) == 0 || overlap$n_overlap[[1]] == 0) {
    return(list(tbl = tibble(), key_col = NA_character_))
  }

  best_col <- overlap$key_col[[1]]

  matched <- gpl_tbl %>%
    mutate(feature_id = as.character(.data[[best_col]])) %>%
    filter(feature_id %in% de_features)

  list(tbl = matched, key_col = best_col)
}

de_index <- safe_read_csv(de_index_path, required = TRUE)

mrna_index <- de_index %>%
  mutate(
    series_id = as.character(series_id),
    data_layer = as.character(data_layer),
    status = as.character(status)
  ) %>%
  filter(data_layer == "mRNA", status == "ok")

if (nrow(mrna_index) == 0) stop("No ok mRNA rows found.")

process_one <- function(row_i) {
  series_id <- row_i$series_id[[1]]
  de_rel <- row_i$de_results_file[[1]]
  de_path <- here::here(de_rel)
  raw_rds_path <- here::here("data", "raw", paste0(series_id, "_GEO.rds"))

  de_tbl <- safe_read_csv(de_path, required = TRUE)

  index_feature_col <- get_row_value(row_i, "feature_col", NA_character_)

  feature_col <- first_existing_col(
    de_tbl,
    c(index_feature_col, "feature_id", "gene_symbol", "Gene", "gene", "ID", "id", "Name", "TargetID")
  )

  if (is.na(feature_col)) {
    stop("Could not detect feature column for ", series_id)
  }

  de_features <- de_tbl %>%
    transmute(feature_id = as.character(.data[[feature_col]])) %>%
    filter(!is.na(feature_id), feature_id != "") %>%
    distinct()

  direct_evidence <- de_features %>%
    mutate(
      gene_symbol_clean = clean_symbol(feature_id),
      keep = looks_like_gene_symbol(gene_symbol_clean)
    ) %>%
    filter(keep) %>%
    transmute(
      series_id = series_id,
      feature_id = feature_id,
      evidence_source = "direct_feature_id_gene_symbol_like",
      source_column = "feature_id",
      source_value = feature_id,
      gene_symbol_clean = gene_symbol_clean
    )

  platform <- NA_character_

  fdata_evidence <- empty_evidence_tbl()
  fdata_profile <- empty_profile_tbl()

  gpl_evidence <- empty_evidence_tbl()
  gpl_profile <- empty_profile_tbl()

  gpl_qc <- tibble(
    series_id = series_id,
    platform = NA_character_,
    gpl_available = FALSE,
    n_gpl_rows = NA_integer_,
    n_gpl_cols = NA_integer_,
    gpl_key_col = NA_character_,
    status = "not_attempted"
  )

  eset <- read_eset_safely(raw_rds_path)

  if (!is.null(eset)) {
    platform <- tryCatch(Biobase::annotation(eset), error = function(e) NA_character_)
    if (length(platform) == 0 || is.na(platform) || platform == "") platform <- NA_character_

    fd <- tryCatch(Biobase::fData(eset), error = function(e) NULL)
    if (is.null(fd) || !is.data.frame(fd)) {
      fd <- data.frame(row.names = Biobase::featureNames(eset))
    }

    fd <- as.data.frame(fd)
    fd$.fdata_rowname <- rownames(fd)

    fdata_profile <- profile_cols_fast(fd, series_id, platform, "ExpressionSet_fData")

    fd2 <- fd %>%
      mutate(feature_id = as.character(.fdata_rowname)) %>%
      filter(feature_id %in% de_features$feature_id)

    fdata_cols <- character(0)

    if (nrow(fdata_profile) > 0 && "pct_values_with_gene_like_token" %in% names(fdata_profile)) {
      fdata_cols <- fdata_profile %>%
        filter(pct_values_with_gene_like_token > 0) %>%
        arrange(desc(pct_values_with_gene_like_token)) %>%
        pull(column_name) %>%
        head(8)
    }

    fdata_evidence <- extract_mapping_from_cols(
      df = fd2,
      feature_col = "feature_id",
      cols = fdata_cols,
      series_id = series_id,
      source_name = "ExpressionSet_fData"
    )

  } else {
  }

  early_evidence_n <- nrow(bind_rows(direct_evidence, fdata_evidence))

  if (early_evidence_n < 1000 && !is.na(platform) && platform != "") {

    gpl_tbl <- get_gpl_table(platform)

    if (!is.null(gpl_tbl) && is.data.frame(gpl_tbl) && nrow(gpl_tbl) > 0) {
      matched_gpl <- match_gpl_to_features(gpl_tbl, de_features$feature_id)
      gpl_matched_tbl <- matched_gpl$tbl
      gpl_key_col <- matched_gpl$key_col

      gpl_profile <- profile_cols_fast(gpl_tbl, series_id, platform, "GEO_GPL_platform_table")

      gpl_cols <- character(0)

      if (nrow(gpl_profile) > 0 && "pct_values_with_gene_like_token" %in% names(gpl_profile)) {
        gpl_cols <- gpl_profile %>%
          filter(pct_values_with_gene_like_token > 0) %>%
          arrange(desc(pct_values_with_gene_like_token)) %>%
          pull(column_name) %>%
          head(8)
      }

      gpl_evidence <- extract_mapping_from_cols(
        df = gpl_matched_tbl,
        feature_col = "feature_id",
        cols = gpl_cols,
        series_id = series_id,
        source_name = paste0("GEO_GPL_platform_table:", platform)
      )

      gpl_qc <- tibble(
        series_id = series_id,
        platform = platform,
        gpl_available = TRUE,
        n_gpl_rows = nrow(gpl_tbl),
        n_gpl_cols = ncol(gpl_tbl),
        gpl_key_col = gpl_key_col,
        status = paste0("GPL_used; matched_rows=", nrow(gpl_matched_tbl), "; cols_used=", paste(gpl_cols, collapse = ";"))
      )
    } else {
      gpl_qc <- tibble(
        series_id = series_id,
        platform = platform,
        gpl_available = FALSE,
        n_gpl_rows = NA_integer_,
        n_gpl_cols = NA_integer_,
        gpl_key_col = NA_character_,
        status = "GPL_unavailable_or_download_failed"
      )
    }
  } else {
    gpl_qc <- tibble(
      series_id = series_id,
      platform = platform,
      gpl_available = NA,
      n_gpl_rows = NA_integer_,
      n_gpl_cols = NA_integer_,
      gpl_key_col = NA_character_,
      status = paste0("GPL_skipped; early_evidence_rows=", early_evidence_n)
    )
  }

  evidence <- bind_rows(direct_evidence, fdata_evidence, gpl_evidence) %>%
    distinct()

  evidence_summary <- if (nrow(evidence) > 0) {
    evidence %>%
      group_by(series_id, feature_id) %>%
      summarise(
        gene_symbol_raw = collapse_unique(gene_symbol_clean, max_n = 50),
        n_candidate_symbols = n_distinct(gene_symbol_clean),
        mapping_source = collapse_unique(evidence_source, max_n = 20),
        evidence_columns = collapse_unique(source_column, max_n = 20),
        .groups = "drop"
      )
  } else {
    tibble(
      series_id = character(),
      feature_id = character(),
      gene_symbol_raw = character(),
      n_candidate_symbols = integer(),
      mapping_source = character(),
      evidence_columns = character()
    )
  }

  mapping <- de_features %>%
    mutate(
      series_id = series_id,
      platform = platform,
      is_probe_like = is_bad_probe_like(feature_id),
      is_feature_gene_symbol_like = looks_like_gene_symbol(feature_id)
    ) %>%
    left_join(evidence_summary, by = c("series_id", "feature_id")) %>%
    mutate(
      n_candidate_symbols = ifelse(is.na(n_candidate_symbols), 0L, n_candidate_symbols),
      gene_symbol_clean = ifelse(n_candidate_symbols == 1L, gene_symbol_raw, NA_character_),
      mapping_status = case_when(
        n_candidate_symbols == 1L ~ "mapped_HGNC_like_single",
        n_candidate_symbols > 1L ~ "ambiguous_multiple_gene_symbols",
        TRUE ~ "unmapped_no_gene_symbol"
      ),
      notes = case_when(
        mapping_status == "mapped_HGNC_like_single" ~ "Usable for clean gene-level analysis.",
        mapping_status == "ambiguous_multiple_gene_symbols" ~ "Multiple gene-like symbols found; excluded from core collapse.",
        TRUE ~ "No usable HGNC-like symbol found."
      )
    ) %>%
    transmute(
      series_id, platform, feature_id,
      gene_symbol_raw,
      gene_symbol_clean,
      mapping_source,
      mapping_status,
      is_probe_like,
      is_feature_gene_symbol_like,
      n_candidate_symbols,
      evidence_columns,
      notes
    )

  qc <- mapping %>%
    summarise(
      series_id = first(series_id),
      platform = first(platform),
      n_features_total = n(),
      n_features_mapped = sum(mapping_status == "mapped_HGNC_like_single", na.rm = TRUE),
      pct_features_mapped = round(100 * n_features_mapped / n_features_total, 3),
      n_unique_genes = n_distinct(gene_symbol_clean[!is.na(gene_symbol_clean)]),
      n_unmapped = sum(mapping_status == "unmapped_no_gene_symbol", na.rm = TRUE),
      n_ambiguous_multiple_gene_symbols = sum(mapping_status == "ambiguous_multiple_gene_symbols", na.rm = TRUE),
      n_probe_like_features = sum(is_probe_like, na.rm = TRUE),
      n_feature_gene_symbol_like = sum(is_feature_gene_symbol_like, na.rm = TRUE),
      n_evidence_rows = nrow(evidence),
      mapping_quality_flag = case_when(
        pct_features_mapped >= 50 & n_unique_genes >= 8000 ~ "good",
        pct_features_mapped >= 30 & n_unique_genes >= 5000 ~ "partial_usable_needs_review",
        pct_features_mapped > 0 & n_unique_genes >= 1000 ~ "limited_sensitivity_only",
        pct_features_mapped > 0 ~ "poor_mapping",
        TRUE ~ "failed_no_mapping"
      ),
      .groups = "drop"
    )

  list(
    mapping = mapping,
    qc = qc,
    profile = bind_rows(fdata_profile, gpl_profile),
    gpl_qc = gpl_qc
  )
}

results <- purrr::map(
  split(mrna_index, mrna_index$series_id),
  process_one
)

mapping_all <- purrr::map_dfr(results, "mapping") %>%
  arrange(series_id, mapping_status, feature_id)

qc_all <- purrr::map_dfr(results, "qc") %>%
  arrange(mapping_quality_flag, series_id)

profile_all <- purrr::map_dfr(results, "profile") %>%
  arrange(series_id, desc(pct_values_with_gene_like_token), column_name)

gpl_qc_all <- purrr::map_dfr(results, "gpl_qc") %>%
  arrange(series_id)

unmapped_examples <- mapping_all %>%
  filter(mapping_status == "unmapped_no_gene_symbol") %>%
  group_by(series_id) %>%
  slice_head(n = 40) %>%
  ungroup()

ambiguous_examples <- mapping_all %>%
  filter(mapping_status == "ambiguous_multiple_gene_symbols") %>%
  group_by(series_id) %>%
  slice_head(n = 40) %>%
  ungroup()

readr::write_csv(mapping_all, out_mapping)
readr::write_csv(qc_all, out_qc)
readr::write_csv(profile_all, out_column_profile)
readr::write_csv(gpl_qc_all, out_gpl_download_qc)
readr::write_csv(unmapped_examples, out_unmapped_examples)
readr::write_csv(ambiguous_examples, out_ambiguous_examples)

if (nrow(profile_all) > 0) {
} else {
}
