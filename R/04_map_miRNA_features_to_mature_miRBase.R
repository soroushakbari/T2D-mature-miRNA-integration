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
dir.create(here::here("results", "tables", "audit"), recursive = TRUE, showWarnings = FALSE)
dir.create(here::here("results", "tables", "annotation"), recursive = TRUE, showWarnings = FALSE)
dir.create(here::here("logs"), recursive = TRUE, showWarnings = FALSE)

de_index_path <- here::here("metadata", "GEO_DE_per_cohort_index.csv")
previous_mirna_annotation_path <- here::here("metadata", "T2D_miRNA_feature_annotation.csv")
manual_alias_map_path <- here::here("metadata", "annotation", "miRNA_manual_alias_map.csv")
manual_alias_template_path <- here::here("metadata", "annotation", "miRNA_manual_alias_map_TEMPLATE.csv")

out_mapping <- here::here("metadata", "annotation", "miRNA_feature_to_mature_by_series.csv")
out_qc <- here::here("metadata", "annotation", "miRNA_mapping_QC_by_series.csv")
out_evidence <- here::here("results", "tables", "annotation", "miRNA_feature_mapping_evidence_long.csv")
out_evcore_coverage <- here::here("results", "tables", "audit", "T2D_current_EVcore_candidate_coverage_after_miRNA_mapping.csv")
out_unmapped_examples <- here::here("results", "tables", "audit", "T2D_miRNA_mapping_unmapped_feature_examples.csv")
out_ambiguous_examples <- here::here("results", "tables", "audit", "T2D_miRNA_mapping_ambiguous_feature_examples.csv")
out_log <- here::here("logs", "map_miRNA_features_to_mature_miRBase.txt")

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

empty_evidence_tbl <- function() {
  tibble(
    series_id = character(),
    feature_id = character(),
    evidence_source = character(),
    source_column = character(),
    source_value = character(),
    candidate_raw = character(),
    candidate_clean = character(),
    token_class = character(),
    is_mature_like = logical(),
    is_hsa_like = logical(),
    is_hsa_like_no_arm = logical(),
    is_MIMAT_like = logical()
  )
}

collapse_unique <- function(x, max_n = 30) {
  x <- unique(as.character(x))
  x <- x[!is.na(x) & x != ""]
  if (length(x) == 0) return(NA_character_)
  if (length(x) > max_n) {
    return(paste0(paste(head(x, max_n), collapse = ";"), ";..."))
  }
  paste(x, collapse = ";")
}

detect_feature_col <- function(df) {
  first_existing_col(
    df,
    c(
      "feature_id", "probe_id", "probe", "ProbeID", "PROBEID",
      "ID", "id", "Name", "TargetID", "target_id",
      "gene_symbol", "mirna_id"
    )
  )
}

detect_mirna_col <- function(df) {
  first_existing_col(
    df,
    c(
      "mirna_id", "miRNA_id", "miRNA", "mirna",
      "mature_miRNA", "mature_mirna", "mature_id",
      "mirna_mature_id", "miRNA_ID", "miRNA_ID_LIST"
    )
  )
}

detect_series_col <- function(df) {
  first_existing_col(df, c("series_id", "gse_id", "accession", "GSE", "gse"))
}

detect_relevant_annotation_cols <- function(df) {
  if (is.null(df) || !is.data.frame(df) || ncol(df) == 0) return(character())

  nms <- names(df)
  nms_low <- stringr::str_to_lower(nms)

  include <- stringr::str_detect(
    nms_low,
    "mir|mimat|target|probe|name|symbol|gene|id|accession|annotation|description|seq"
  )

  exclude <- stringr::str_detect(
    nms_low,
    "^logfc$|^aveexpr$|^t$|^b$|p\\.value|adj\\.p\\.val|p_value|pvalue|fdr|q_value|qvalue|stat|coeff|stderr"
  )

  unique(nms[include & !exclude])
}

normalize_mirna_token <- function(x) {
  x <- as.character(x)
  x <- stringr::str_squish(x)
  x <- stringr::str_replace_all(x, "_", "-")
  x <- stringr::str_replace_all(x, "\\s+", "")
  x <- stringr::str_replace_all(x, "^[\\(\\[\\{<]+", "")
  x <- stringr::str_replace_all(x, "[\\)\\]\\}>\\.,;:]+$", "")
  x <- stringr::str_replace_all(x, "\\*$", "-star")

  x <- dplyr::case_when(
    stringr::str_detect(x, stringr::regex("^(miR|mir)-", ignore_case = TRUE)) ~ paste0("hsa-", x),
    stringr::str_detect(x, stringr::regex("^let-", ignore_case = TRUE)) ~ paste0("hsa-", x),
    TRUE ~ x
  )

  x <- stringr::str_replace(x, stringr::regex("^hsa-mir-", ignore_case = TRUE), "hsa-miR-")
  x <- stringr::str_replace(x, stringr::regex("^hsa-miR-", ignore_case = TRUE), "hsa-miR-")
  x <- stringr::str_replace(x, stringr::regex("^hsa-let-", ignore_case = TRUE), "hsa-let-")

  x
}

is_mature_like_id <- function(x) {
  x <- as.character(x)
  stringr::str_detect(x, "^hsa-(miR|let)-[A-Za-z0-9]+(-[A-Za-z0-9]+)*-(3p|5p)$")
}

is_hsa_like_id <- function(x) {
  x <- as.character(x)
  stringr::str_detect(x, "^hsa-(miR|let)-")
}

is_mimat_like <- function(x) {
  x <- as.character(x)
  stringr::str_detect(x, "^MIMAT[0-9]+$")
}

is_probe_like_feature <- function(x) {
  x <- as.character(x)
  x_trim <- stringr::str_squish(x)

  stringr::str_detect(stringr::str_to_upper(x_trim), "ILMN") |
    stringr::str_detect(x_trim, "^A_[0-9]+") |
    stringr::str_detect(x_trim, "^[0-9]+(_at|_s_at|_x_at|_f_at|_g_at)$") |
    stringr::str_detect(x_trim, "^[0-9]+$")
}

extract_tokens_from_one_value <- function(value) {
  value <- as.character(value)

  if (length(value) == 0 || is.na(value) || !nzchar(value)) {
    return(tibble(
      candidate_raw = character(),
      candidate_clean = character(),
      token_class = character()
    ))
  }

  value_norm <- value %>%
    stringr::str_replace_all("_", "-") %>%
    stringr::str_replace_all("\\s+", " ")

  hsa_matches <- stringr::str_extract_all(
    value_norm,
    stringr::regex(
      "hsa-(?:miR|mir|let)-[A-Za-z0-9]+(?:-[A-Za-z0-9]+){0,6}\\*?",
      ignore_case = TRUE
    )
  )[[1]]

  mimat_matches <- stringr::str_extract_all(
    value_norm,
    stringr::regex("MIMAT[0-9]+", ignore_case = FALSE)
  )[[1]]

  split_tokens <- unlist(stringr::str_split(value_norm, "[\\s;,\\|/]+"))
  split_tokens <- split_tokens[!is.na(split_tokens) & split_tokens != ""]

  speciesless_matches <- split_tokens[
    stringr::str_detect(
      split_tokens,
      stringr::regex("^(miR|mir|let)-[A-Za-z0-9]+(?:-[A-Za-z0-9]+){0,6}\\*?$", ignore_case = TRUE)
    )
  ]

  raw_tokens <- unique(c(hsa_matches, speciesless_matches, mimat_matches))
  raw_tokens <- raw_tokens[!is.na(raw_tokens) & raw_tokens != ""]

  if (length(raw_tokens) == 0) {
    return(tibble(
      candidate_raw = character(),
      candidate_clean = character(),
      token_class = character()
    ))
  }

  clean_tokens <- normalize_mirna_token(raw_tokens)

  token_class <- dplyr::case_when(
    is_mature_like_id(clean_tokens) ~ "mature_like_hsa_3p5p",
    is_hsa_like_id(clean_tokens) ~ "hsa_like_no_arm_or_noncanonical",
    is_mimat_like(clean_tokens) ~ "MIMAT_accession",
    TRUE ~ "other_token"
  )

  tibble(
    candidate_raw = raw_tokens,
    candidate_clean = clean_tokens,
    token_class = token_class
  ) %>%
    distinct(candidate_clean, .keep_all = TRUE)
}

extract_tokens_from_long_values <- function(df, value_col = "source_value") {
  if (is.null(df) || nrow(df) == 0) {
    return(empty_evidence_tbl())
  }

  token_list <- purrr::map(df[[value_col]], extract_tokens_from_one_value)

  out <- df %>%
    mutate(.row_id_for_tokens = row_number()) %>%
    select(.row_id_for_tokens, everything()) %>%
    left_join(
      tibble(
        .row_id_for_tokens = seq_along(token_list),
        .tokens = token_list
      ) %>%
        tidyr::unnest(.tokens),
      by = ".row_id_for_tokens"
    ) %>%
    select(-.row_id_for_tokens) %>%
    filter(!is.na(candidate_clean), candidate_clean != "")

  if (nrow(out) == 0) {
    return(empty_evidence_tbl())
  }

  out
}

make_evidence_from_df <- function(df, series_id, feature_id_col, source_table) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0) return(empty_evidence_tbl())
  if (is.na(feature_id_col) || !(feature_id_col %in% names(df))) return(empty_evidence_tbl())

  relevant_cols <- unique(c(feature_id_col, detect_relevant_annotation_cols(df)))
  relevant_cols <- relevant_cols[relevant_cols %in% names(df)]

  if (length(relevant_cols) == 0) return(empty_evidence_tbl())

  df_small <- df %>%
    mutate(feature_id = as.character(.data[[feature_id_col]])) %>%
    filter(!is.na(feature_id), feature_id != "") %>%
    select(feature_id, any_of(relevant_cols)) %>%
    distinct()

  if (nrow(df_small) == 0) return(empty_evidence_tbl())

  long <- df_small %>%
    tidyr::pivot_longer(
      cols = -feature_id,
      names_to = "source_column",
      values_to = "source_value",
      values_transform = list(source_value = as.character)
    ) %>%
    mutate(
      source_value = as.character(source_value),
      source_value = ifelse(is.na(source_value), "", source_value)
    ) %>%
    filter(source_value != "") %>%
    mutate(
      likely_contains_mirna_token = stringr::str_detect(
        source_value,
        stringr::regex("hsa[-_](miR|mir|let)|(^|[ ;,/\\|])(?:miR|mir|let)[-_]|MIMAT[0-9]+", ignore_case = TRUE)
      )
    ) %>%
    filter(likely_contains_mirna_token)

  if (nrow(long) == 0) return(empty_evidence_tbl())

  extracted <- extract_tokens_from_long_values(long, value_col = "source_value")

  if (nrow(extracted) == 0) return(empty_evidence_tbl())

  extracted %>%
    mutate(
      series_id = series_id,
      evidence_source = source_table,
      is_mature_like = is_mature_like_id(candidate_clean),
      is_hsa_like = is_hsa_like_id(candidate_clean),
      is_hsa_like_no_arm = is_hsa_like & !is_mature_like,
      is_MIMAT_like = is_mimat_like(candidate_clean)
    ) %>%
    select(
      series_id, feature_id, evidence_source, source_column, source_value,
      candidate_raw, candidate_clean, token_class,
      is_mature_like, is_hsa_like, is_hsa_like_no_arm, is_MIMAT_like
    ) %>%
    distinct()
}

read_eset_safely <- function(path) {
  if (!file.exists(path)) return(NULL)

  obj <- tryCatch(readRDS(path), error = function(e) NULL)

  if (is.null(obj)) return(NULL)

  if (inherits(obj, "ExpressionSet")) {
    return(obj)
  }

  if (is.list(obj)) {
    eset_idx <- which(vapply(obj, function(z) inherits(z, "ExpressionSet"), logical(1)))
    if (length(eset_idx) > 0) return(obj[[eset_idx[[1]]]])
  }

  NULL
}

get_fdata_matched_to_de_features <- function(eset, de_features) {
  if (is.null(eset)) return(tibble())

  fd <- tryCatch(Biobase::fData(eset), error = function(e) NULL)

  if (is.null(fd) || !is.data.frame(fd)) {
    fd <- data.frame(row.names = Biobase::featureNames(eset))
  }

  fd <- as.data.frame(fd)
  fd$.fdata_rowname <- rownames(fd)

  de_features_tbl <- tibble(feature_id = as.character(de_features)) %>%
    filter(!is.na(feature_id), feature_id != "") %>%
    distinct()

  if (nrow(de_features_tbl) == 0) return(tibble())

  matched_by_rownames <- fd %>%
    mutate(.key_value = as.character(.fdata_rowname)) %>%
    inner_join(de_features_tbl, by = c(".key_value" = "feature_id")) %>%
    mutate(feature_id = .key_value)

  key_cols <- detect_relevant_annotation_cols(fd)
  key_cols <- key_cols[
    stringr::str_detect(
      stringr::str_to_lower(key_cols),
      "probe|id|target|name|accession|array|ilmn|mir"
    )
  ]

  matched_by_cols <- purrr::map_dfr(key_cols, function(kc) {
    fd %>%
      mutate(.key_value = as.character(.data[[kc]])) %>%
      filter(!is.na(.key_value), .key_value != "") %>%
      inner_join(de_features_tbl, by = c(".key_value" = "feature_id")) %>%
      mutate(feature_id = .key_value, .matched_key_col = kc)
  })

  bind_rows(matched_by_rownames, matched_by_cols) %>%
    distinct(feature_id, .fdata_rowname, .keep_all = TRUE)
}

de_index <- safe_read_csv(de_index_path, required = TRUE)

required_de_index_cols <- c("series_id", "data_layer", "comparison_type", "status", "de_results_file")
missing_de_index_cols <- setdiff(required_de_index_cols, names(de_index))

if (length(missing_de_index_cols) > 0) {
  stop(
    "GEO_DE_per_cohort_index.csv is missing required columns: ",
    paste(missing_de_index_cols, collapse = ", ")
  )
}

mirna_index <- de_index %>%
  mutate(
    data_layer = as.character(data_layer),
    status = as.character(status),
    series_id = as.character(series_id)
  ) %>%
  filter(data_layer == "miRNA", status == "ok")

if (nrow(mirna_index) == 0) {
  stop("No ok miRNA rows found in repaired GEO_DE_per_cohort_index.csv.")
}

previous_anno <- safe_read_csv(previous_mirna_annotation_path, required = FALSE)

if (is.null(previous_anno)) {
} else {
}

if (!file.exists(manual_alias_map_path)) {
  manual_template <- tibble(
    series_id = character(),
    feature_id = character(),
    alias_raw = character(),
    mirna_mature_id = character(),
    notes = character()
  )
  readr::write_csv(manual_template, manual_alias_template_path)
}

manual_map <- safe_read_csv(manual_alias_map_path, required = FALSE)

process_one_series <- function(index_row) {
  series_id_i <- index_row$series_id[[1]]
  de_rel_path <- index_row$de_results_file[[1]]
  de_path <- here::here(de_rel_path)
  raw_rds_path <- here::here("data", "raw", paste0(series_id_i, "_GEO.rds"))

  if (!file.exists(de_path)) stop("DE file not found: ", de_path)

  de_tbl <- safe_read_csv(de_path, required = TRUE)

  preferred_cols <- unique(c(
    index_row$mirna_col[[1]],
    index_row$feature_col[[1]],
    "mirna_id", "miRNA_id", "feature_id", "probe_id", "ID", "id",
    "Name", "TargetID", "gene_symbol"
  ))
  preferred_cols <- preferred_cols[!is.na(preferred_cols) & preferred_cols != ""]

  de_feature_col <- first_existing_col(de_tbl, preferred_cols)

  if (is.na(de_feature_col)) {
    stop(
      "Could not detect feature/miRNA ID column in DE file for ",
      series_id_i,
      ". Columns: ",
      paste(names(de_tbl), collapse = ", ")
    )
  }

  de_features <- de_tbl %>%
    transmute(feature_id = as.character(.data[[de_feature_col]])) %>%
    filter(!is.na(feature_id), feature_id != "") %>%
    distinct()

  de_evidence <- make_evidence_from_df(
    df = de_tbl,
    series_id = series_id_i,
    feature_id_col = de_feature_col,
    source_table = "DE_results_file"
  )

  eset <- read_eset_safely(raw_rds_path)

  platform <- NA_character_
  fdata_evidence <- empty_evidence_tbl()
  n_fdata_rows <- NA_integer_
  n_fdata_matched_rows <- NA_integer_

  if (!is.null(eset)) {
    platform <- tryCatch(Biobase::annotation(eset), error = function(e) NA_character_)
    if (length(platform) == 0 || is.na(platform) || platform == "") platform <- NA_character_

    fdata_matched <- get_fdata_matched_to_de_features(eset, de_features$feature_id)
    n_fdata_rows <- tryCatch(nrow(Biobase::fData(eset)), error = function(e) NA_integer_)
    n_fdata_matched_rows <- nrow(fdata_matched)

    if (nrow(fdata_matched) > 0) {
      fdata_evidence <- make_evidence_from_df(
        df = fdata_matched,
        series_id = series_id_i,
        feature_id_col = "feature_id",
        source_table = "ExpressionSet_fData"
      )
    }
  } else {
  }

  prev_evidence <- empty_evidence_tbl()

  if (!is.null(previous_anno) && nrow(previous_anno) > 0) {
    prev_series_col <- detect_series_col(previous_anno)
    prev_feature_col <- detect_feature_col(previous_anno)

    prev_sub <- previous_anno

    if (!is.na(prev_series_col)) {
      prev_sub <- prev_sub %>%
        filter(as.character(.data[[prev_series_col]]) == series_id_i)
    }

    if (!is.na(prev_feature_col) && nrow(prev_sub) > 0) {
      prev_sub <- prev_sub %>%
        mutate(feature_id = as.character(.data[[prev_feature_col]])) %>%
        semi_join(de_features, by = "feature_id")

      if (nrow(prev_sub) > 0) {
        prev_evidence <- make_evidence_from_df(
          df = prev_sub,
          series_id = series_id_i,
          feature_id_col = "feature_id",
          source_table = "previous_T2D_miRNA_feature_annotation"
        )
      }
    }
  }

  manual_evidence <- empty_evidence_tbl()

  if (!is.null(manual_map) && nrow(manual_map) > 0) {
    manual_required_cols <- c("series_id", "feature_id", "mirna_mature_id")

    if (all(manual_required_cols %in% names(manual_map))) {
      manual_sub <- manual_map %>%
        mutate(
          series_id = as.character(series_id),
          feature_id = as.character(feature_id),
          mirna_mature_id = normalize_mirna_token(as.character(mirna_mature_id))
        ) %>%
        filter(
          series_id == series_id_i,
          feature_id %in% de_features$feature_id,
          is_mature_like_id(mirna_mature_id)
        )

      if (nrow(manual_sub) > 0) {
        manual_evidence <- manual_sub %>%
          transmute(
            series_id = series_id,
            feature_id = feature_id,
            evidence_source = "manual_alias_map",
            source_column = "mirna_mature_id",
            source_value = mirna_mature_id,
            candidate_raw = mirna_mature_id,
            candidate_clean = mirna_mature_id,
            token_class = "mature_like_hsa_3p5p",
            is_mature_like = TRUE,
            is_hsa_like = TRUE,
            is_hsa_like_no_arm = FALSE,
            is_MIMAT_like = FALSE
          )
      }
    }
  }

  evidence <- bind_rows(
    de_evidence,
    fdata_evidence,
    prev_evidence,
    manual_evidence
  ) %>%
    distinct()

  if (nrow(evidence) == 0) {
    evidence <- empty_evidence_tbl()
  }

  evidence_summary <- if (nrow(evidence) > 0) {
    evidence %>%
      group_by(series_id, feature_id) %>%
      summarise(
        all_candidate_tokens = collapse_unique(candidate_clean, max_n = 50),
        mature_candidates = collapse_unique(candidate_clean[is_mature_like], max_n = 50),
        hsa_no_arm_candidates = collapse_unique(candidate_clean[is_hsa_like_no_arm], max_n = 50),
        mimat_candidates = collapse_unique(candidate_clean[is_MIMAT_like], max_n = 50),
        n_candidate_tokens = n_distinct(candidate_clean),
        n_mature_candidates = n_distinct(candidate_clean[is_mature_like]),
        n_hsa_no_arm_candidates = n_distinct(candidate_clean[is_hsa_like_no_arm]),
        n_mimat_candidates = n_distinct(candidate_clean[is_MIMAT_like]),
        evidence_sources = collapse_unique(evidence_source, max_n = 20),
        evidence_columns = collapse_unique(source_column, max_n = 20),
        .groups = "drop"
      )
  } else {
    tibble(
      series_id = character(),
      feature_id = character(),
      all_candidate_tokens = character(),
      mature_candidates = character(),
      hsa_no_arm_candidates = character(),
      mimat_candidates = character(),
      n_candidate_tokens = integer(),
      n_mature_candidates = integer(),
      n_hsa_no_arm_candidates = integer(),
      n_mimat_candidates = integer(),
      evidence_sources = character(),
      evidence_columns = character()
    )
  }

  feature_summary <- de_features %>%
    mutate(
      series_id = series_id_i,
      platform = platform,
      is_probe_like = is_probe_like_feature(feature_id)
    ) %>%
    left_join(evidence_summary, by = c("series_id", "feature_id")) %>%
    mutate(
      n_candidate_tokens = ifelse(is.na(n_candidate_tokens), 0L, n_candidate_tokens),
      n_mature_candidates = ifelse(is.na(n_mature_candidates), 0L, n_mature_candidates),
      n_hsa_no_arm_candidates = ifelse(is.na(n_hsa_no_arm_candidates), 0L, n_hsa_no_arm_candidates),
      n_mimat_candidates = ifelse(is.na(n_mimat_candidates), 0L, n_mimat_candidates),
      mirna_mature_id = case_when(
        n_mature_candidates == 1L ~ mature_candidates,
        TRUE ~ NA_character_
      ),
      mirna_raw = all_candidate_tokens,
      mirna_clean = case_when(
        n_mature_candidates == 1L ~ mature_candidates,
        n_mature_candidates > 1L ~ mature_candidates,
        n_hsa_no_arm_candidates > 0L ~ hsa_no_arm_candidates,
        n_mimat_candidates > 0L ~ mimat_candidates,
        TRUE ~ NA_character_
      ),
      mapping_status = case_when(
        n_mature_candidates == 1L ~ "mapped_mature_single",
        n_mature_candidates > 1L ~ "ambiguous_multiple_mature_ids",
        n_mature_candidates == 0L & n_hsa_no_arm_candidates > 0L ~ "hsa_like_no_arm_or_noncanonical_only",
        n_mature_candidates == 0L & n_mimat_candidates > 0L ~ "MIMAT_only_without_mature_resolution",
        TRUE ~ "unmapped_no_mature_candidate"
      ),
      mapping_source = evidence_sources,
      is_mature_like = !is.na(mirna_mature_id) & is_mature_like_id(mirna_mature_id),
      notes = case_when(
        mapping_status == "mapped_mature_single" ~ "Usable for clean mature-miRNA-level analysis.",
        mapping_status == "ambiguous_multiple_mature_ids" ~ "Do not use in core analysis until resolved; multiple mature IDs map to one feature.",
        mapping_status == "hsa_like_no_arm_or_noncanonical_only" ~ "Not mature-arm-resolved; requires reference/manual recovery or exclusion from core.",
        mapping_status == "MIMAT_only_without_mature_resolution" ~ "MIMAT detected but no local mature reference resolved it.",
        TRUE ~ "No usable mature miRNA annotation found."
      )
    ) %>%
    transmute(
      series_id,
      platform,
      feature_id,
      mirna_raw,
      mirna_clean,
      mirna_mature_id,
      mapping_source,
      mapping_status,
      is_mature_like,
      is_probe_like,
      n_candidate_tokens,
      n_mature_candidates,
      n_hsa_no_arm_candidates,
      n_mimat_candidates,
      evidence_columns,
      notes
    )

  qc <- feature_summary %>%
    summarise(
      series_id = first(series_id),
      platform = first(platform),
      n_features_total = n(),
      n_features_mature_mapped = sum(mapping_status == "mapped_mature_single", na.rm = TRUE),
      pct_mature_mapped = round(100 * n_features_mature_mapped / n_features_total, 3),
      n_unique_mature_miRNA = n_distinct(mirna_mature_id[!is.na(mirna_mature_id)]),
      n_probe_like = sum(is_probe_like, na.rm = TRUE),
      n_unmapped = sum(mapping_status == "unmapped_no_mature_candidate", na.rm = TRUE),
      n_ambiguous_multiple_mature = sum(mapping_status == "ambiguous_multiple_mature_ids", na.rm = TRUE),
      n_hsa_no_arm_only = sum(mapping_status == "hsa_like_no_arm_or_noncanonical_only", na.rm = TRUE),
      n_MIMAT_only = sum(mapping_status == "MIMAT_only_without_mature_resolution", na.rm = TRUE),
      n_evidence_rows = nrow(evidence),
      n_fdata_rows = n_fdata_rows,
      n_fdata_matched_rows = n_fdata_matched_rows,
      mapping_quality_flag = case_when(
        pct_mature_mapped >= 50 & n_unique_mature_miRNA >= 50 ~ "good",
        pct_mature_mapped >= 20 & n_unique_mature_miRNA >= 20 ~ "partial_usable_needs_review",
        pct_mature_mapped > 0 ~ "poor_recovery_needed",
        TRUE ~ "failed_no_mature_mapping"
      ),
      .groups = "drop"
    )

  list(
    mapping = feature_summary,
    evidence = evidence,
    qc = qc
  )
}

series_results <- purrr::map(
  split(mirna_index, mirna_index$series_id),
  process_one_series
)

mapping_all <- purrr::map_dfr(series_results, "mapping")
evidence_all <- purrr::map_dfr(series_results, "evidence")
qc_all <- purrr::map_dfr(series_results, "qc") %>%
  arrange(mapping_quality_flag, series_id)

current_evcore_path <- here::here("results", "tables", "manuscript", "T2D_EV_core_panel_for_downstream.csv")
evcore_coverage <- tibble()

if (file.exists(current_evcore_path)) {
  evcore_tbl <- safe_read_csv(current_evcore_path, required = FALSE)
  evcore_col <- detect_mirna_col(evcore_tbl)

  if (!is.null(evcore_tbl) && !is.na(evcore_col)) {
    current_candidates <- evcore_tbl %>%
      transmute(mirna_mature_id = normalize_mirna_token(as.character(.data[[evcore_col]]))) %>%
      filter(is_mature_like_id(mirna_mature_id)) %>%
      distinct()

    evcore_coverage <- tidyr::crossing(
      series_id = unique(mapping_all$series_id),
      current_candidates
    ) %>%
      left_join(
        mapping_all %>%
          filter(mapping_status == "mapped_mature_single") %>%
          count(series_id, mirna_mature_id, name = "n_features_mapping_to_candidate"),
        by = c("series_id", "mirna_mature_id")
      ) %>%
      mutate(
        n_features_mapping_to_candidate = ifelse(is.na(n_features_mapping_to_candidate), 0L, n_features_mapping_to_candidate),
        candidate_detected_in_series = n_features_mapping_to_candidate > 0
      ) %>%
      arrange(mirna_mature_id, series_id)

    readr::write_csv(evcore_coverage, out_evcore_coverage)
  }
}

mapping_all <- mapping_all %>%
  arrange(series_id, mapping_status, feature_id)

evidence_all <- evidence_all %>%
  arrange(series_id, feature_id, evidence_source, source_column, candidate_clean)

readr::write_csv(mapping_all, out_mapping)
readr::write_csv(qc_all, out_qc)
readr::write_csv(evidence_all, out_evidence)

unmapped_examples <- mapping_all %>%
  filter(mapping_status %in% c(
    "unmapped_no_mature_candidate",
    "hsa_like_no_arm_or_noncanonical_only",
    "MIMAT_only_without_mature_resolution"
  )) %>%
  group_by(series_id, mapping_status) %>%
  slice_head(n = 30) %>%
  ungroup()

ambiguous_examples <- mapping_all %>%
  filter(mapping_status == "ambiguous_multiple_mature_ids") %>%
  group_by(series_id) %>%
  slice_head(n = 50) %>%
  ungroup()

readr::write_csv(unmapped_examples, out_unmapped_examples)
readr::write_csv(ambiguous_examples, out_ambiguous_examples)

global_summary <- mapping_all %>%
  summarise(
    n_series = n_distinct(series_id),
    n_series_feature_pairs = n(),
    n_mature_mapped_feature_pairs = sum(mapping_status == "mapped_mature_single", na.rm = TRUE),
    pct_mature_mapped_feature_pairs = round(100 * n_mature_mapped_feature_pairs / n_series_feature_pairs, 3),
    n_unique_mature_miRNA = n_distinct(mirna_mature_id[!is.na(mirna_mature_id)]),
    n_unmapped = sum(mapping_status == "unmapped_no_mature_candidate", na.rm = TRUE),
    n_ambiguous = sum(mapping_status == "ambiguous_multiple_mature_ids", na.rm = TRUE),
    n_hsa_no_arm_only = sum(mapping_status == "hsa_like_no_arm_or_noncanonical_only", na.rm = TRUE),
    n_MIMAT_only = sum(mapping_status == "MIMAT_only_without_mature_resolution", na.rm = TRUE)
  )

if (nrow(evcore_coverage) > 0) {
}
