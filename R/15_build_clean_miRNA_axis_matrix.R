options(stringsAsFactors = FALSE)

if (!requireNamespace("here", quietly = TRUE)) {
  stop("Package 'here' is required. Install it first: install.packages('here')")
}

project_root <- here::here()

pathway_dir <- file.path(project_root, "results", "tables", "pathway")
log_dir     <- file.path(project_root, "logs")

dir.create(pathway_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(log_dir, "build_clean_miRNA_axis_matrix_v1.txt")

sink(log_file, split = TRUE)
on.exit({
  sink()
}, add = TRUE)

expected_panel <- c(
  "hsa-miR-1271-5p",
  "hsa-let-7e-5p",
  "hsa-miR-146b-3p"
)

primary_claim_miRNAs <- c(
  "hsa-miR-1271-5p",
  "hsa-let-7e-5p"
)

low_input_miRNA <- "hsa-miR-146b-3p"

mirna_to_target_set <- c(
  "hsa-miR-1271-5p" = "hsa_miR_1271_5p",
  "hsa-let-7e-5p"   = "hsa_let_7e_5p",
  "hsa-miR-146b-3p" = "hsa_miR_146b_3p"
)

Q_MAIN <- 0.10

safe_read_csv <- function(rel_path, required = TRUE) {
  abs_path <- file.path(project_root, rel_path)

  if (!file.exists(abs_path)) {
    if (required) {
      stop("Required file missing: ", rel_path)
    } else {
      warning("Optional file missing: ", rel_path)
      return(data.frame())
    }
  }

  dat <- tryCatch(
    utils::read.csv(
      abs_path,
      check.names = FALSE,
      stringsAsFactors = FALSE,
      fileEncoding = "UTF-8-BOM"
    ),
    error = function(e) e
  )

  if (inherits(dat, "error")) {
    if (required) {
      stop("Could not read file: ", rel_path, "\nError: ", conditionMessage(dat))
    } else {
      warning("Could not read optional file: ", rel_path)
      return(data.frame())
    }
  }

  dat
}

clean_chr <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x[x %in% c("", "NA", "NaN", "NULL", "null", "None")] <- NA_character_
  x
}

clean_gene_symbol <- function(x) {
  x <- clean_chr(x)
  x <- gsub("\\s+", "", x)
  x
}

safe_num <- function(x) {
  suppressWarnings(as.numeric(x))
}

collapse_unique <- function(x, max_n = 30) {
  x <- unique(clean_chr(x))
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_character_)

  if (length(x) > max_n) {
    return(paste0(paste(head(x, max_n), collapse = "; "), "; ..."))
  }

  paste(x, collapse = "; ")
}

find_first_col <- function(dat, candidates) {
  hit <- candidates[candidates %in% colnames(dat)]
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

split_gene_symbols <- function(x) {
  if (is.na(x) || !nzchar(x)) return(character(0))

  z <- unlist(strsplit(as.character(x), "/", fixed = TRUE))
  z <- clean_gene_symbol(z)
  z <- z[!is.na(z)]
  unique(z)
}

parse_axis_ids <- function(x) {
  if (is.na(x) || !nzchar(x)) return(character(0))
  z <- unlist(strsplit(as.character(x), ";", fixed = TRUE))
  z <- trimws(z)
  z <- z[!is.na(z) & nzchar(z)]
  unique(z)
}

first_non_na <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA)
  x[1]
}

target_pairs_rel <- "results/tables/integration/clean_T2D_miRNA_mRNA_anticorrelated_target_pairs_current_meta.csv"
q10_terms_rel    <- "results/tables/pathway/clean_T2D_core_pathways_q_le_0.1_tagged_v1.csv"
axis_summary_rel <- "results/tables/pathway/clean_T2D_core_axes_summary_v1.csv"
axis_dict_rel    <- "results/tables/pathway/clean_T2D_pathway_axis_dictionary_v1.csv"
target_counts_rel <- "results/tables/pathway/clean_pathway_axis_target_counts_by_miRNA_v1.csv"

target_pairs <- safe_read_csv(target_pairs_rel)
q10_terms <- safe_read_csv(q10_terms_rel)
axis_summary <- safe_read_csv(axis_summary_rel)
axis_dict <- safe_read_csv(axis_dict_rel)
target_counts <- safe_read_csv(target_counts_rel, required = FALSE)

mir_col <- find_first_col(
  target_pairs,
  c("mirna_mature_id", "miRNA", "miRNA_ID", "mirna", "mature_miRNA")
)

gene_col <- find_first_col(
  target_pairs,
  c("gene_symbol_clean", "gene_symbol", "gene", "symbol", "HGNC_symbol")
)

if (is.na(mir_col)) stop("Could not detect miRNA column in target-pair table.")
if (is.na(gene_col)) stop("Could not detect gene-symbol column in target-pair table.")

required_q10_cols <- c(
  "database",
  "target_set",
  "candidate_context",
  "ID",
  "Description",
  "p.adjust",
  "gene_symbols_in_term",
  "axis_ids",
  "axis_labels"
)

missing_q10_cols <- setdiff(required_q10_cols, colnames(q10_terms))
if (length(missing_q10_cols) > 0) {
  stop(
    "q<=0.10 tagged pathway table is missing required columns: ",
    paste(missing_q10_cols, collapse = "; ")
  )
}

required_axis_cols <- c(
  "target_set",
  "axis_id",
  "axis_label",
  "n_terms_q_le_0.10_axis",
  "best_p_adjust_axis",
  "best_term_axis",
  "axis_status"
)

missing_axis_cols <- setdiff(required_axis_cols, colnames(axis_summary))
if (length(missing_axis_cols) > 0) {
  stop(
    "Axis summary table is missing required columns: ",
    paste(missing_axis_cols, collapse = "; ")
  )
}

if (!all(c("axis_id", "axis_label") %in% colnames(axis_dict))) {
  stop("Axis dictionary must contain axis_id and axis_label.")
}

target_pairs[[mir_col]] <- clean_chr(target_pairs[[mir_col]])
target_pairs[[gene_col]] <- clean_gene_symbol(target_pairs[[gene_col]])

target_pairs <- target_pairs[
  !is.na(target_pairs[[mir_col]]) &
    !is.na(target_pairs[[gene_col]]),
  ,
  drop = FALSE
]

colnames(target_pairs)[colnames(target_pairs) == mir_col] <- "mirna_mature_id"
colnames(target_pairs)[colnames(target_pairs) == gene_col] <- "gene_symbol_clean"

if ("pair_priority_score" %in% colnames(target_pairs)) {
  target_pairs$pair_priority_score_num <- safe_num(target_pairs$pair_priority_score)
} else {
  target_pairs$pair_priority_score_num <- NA_real_
}

if ("gene_FDR_RE" %in% colnames(target_pairs)) {
  target_pairs$gene_FDR_RE_num <- safe_num(target_pairs$gene_FDR_RE)
} else {
  target_pairs$gene_FDR_RE_num <- NA_real_
}

if ("gene_beta_RE" %in% colnames(target_pairs)) {
  target_pairs$gene_beta_RE_num <- safe_num(target_pairs$gene_beta_RE)
} else {
  target_pairs$gene_beta_RE_num <- NA_real_
}

q10_terms$p.adjust <- safe_num(q10_terms$p.adjust)
q10_terms$qvalue <- if ("qvalue" %in% colnames(q10_terms)) safe_num(q10_terms$qvalue) else NA_real_
q10_terms$Count <- if ("Count" %in% colnames(q10_terms)) suppressWarnings(as.integer(q10_terms$Count)) else NA_integer_

q10_terms <- q10_terms[
  !is.na(q10_terms$target_set) &
    !is.na(q10_terms$Description) &
    !is.na(q10_terms$p.adjust) &
    q10_terms$p.adjust <= Q_MAIN,
  ,
  drop = FALSE
]

gene_rows <- list()
row_i <- 1L

for (mir in expected_panel) {
  mir_targets <- target_pairs[target_pairs$mirna_mature_id == mir, , drop = FALSE]
  mir_target_genes <- unique(mir_targets$gene_symbol_clean)

  single_target_set <- unname(mirna_to_target_set[mir])

  if (mir %in% primary_claim_miRNAs) {
    candidate_terms <- q10_terms[
      q10_terms$target_set == single_target_set,
      ,
      drop = FALSE
    ]

    evidence_mode <- "single_candidate_q_le_0.10_axis_evidence"
    independent_axis_claim_allowed <- TRUE

  } else {

    candidate_terms <- q10_terms[
      q10_terms$target_set %in% c("all_panel_combined", "primary_core_combined"),
      ,
      drop = FALSE
    ]

    evidence_mode <- "contextual_low_input_combined_panel_overlap_only"
    independent_axis_claim_allowed <- FALSE
  }

  if (nrow(candidate_terms) > 0 && length(mir_target_genes) > 0) {
    for (j in seq_len(nrow(candidate_terms))) {
      term_gene_symbols <- split_gene_symbols(candidate_terms$gene_symbols_in_term[j])
      overlapping_genes <- intersect(mir_target_genes, term_gene_symbols)

      if (length(overlapping_genes) == 0) next

      axis_ids <- parse_axis_ids(candidate_terms$axis_ids[j])
      axis_ids <- axis_ids[axis_ids != "other_contextual"]

      if (length(axis_ids) == 0) next

      for (axis_id in axis_ids) {
        axis_label <- axis_dict$axis_label[match(axis_id, axis_dict$axis_id)]
        axis_label <- first_non_na(axis_label)

        for (gg in overlapping_genes) {
          target_row <- mir_targets[mir_targets$gene_symbol_clean == gg, , drop = FALSE]
          target_row <- target_row[1, , drop = FALSE]

          gene_rows[[row_i]] <- data.frame(
            mirna_mature_id = mir,
            axis_id = axis_id,
            axis_label = axis_label,
            gene_symbol_clean = gg,
            evidence_mode = evidence_mode,
            independent_axis_claim_allowed = independent_axis_claim_allowed,
            target_set_source = candidate_terms$target_set[j],
            database = candidate_terms$database[j],
            term_id = candidate_terms$ID[j],
            term_description = candidate_terms$Description[j],
            term_p_adjust = candidate_terms$p.adjust[j],
            term_qvalue = candidate_terms$qvalue[j],
            term_count = candidate_terms$Count[j],
            candidate_context = candidate_terms$candidate_context[j],
            gene_direction = if ("gene_direction" %in% colnames(target_row)) target_row$gene_direction[1] else NA_character_,
            gene_beta_RE = target_row$gene_beta_RE_num[1],
            gene_FDR_RE = target_row$gene_FDR_RE_num[1],
            gene_priority_set = if ("gene_priority_set" %in% colnames(target_row)) target_row$gene_priority_set[1] else NA_character_,
            target_evidence_tier = if ("target_evidence_tier" %in% colnames(target_row)) target_row$target_evidence_tier[1] else NA_character_,
            pair_priority_score = target_row$pair_priority_score_num[1],
            claim_guardrail = ifelse(
              independent_axis_claim_allowed,
              "Axis may be described as candidate-specific enrichment-supported, with cautious wording.",
              "Contextual target-overlap only; do NOT claim independent miRNA-specific pathway enrichment."
            ),
            stringsAsFactors = FALSE
          )

          row_i <- row_i + 1L
        }
      }
    }
  }

  existing_mir_rows <- if (length(gene_rows) > 0) {
    sum(vapply(gene_rows, function(z) z$mirna_mature_id[1] == mir, logical(1)))
  } else {
    0L
  }

  if (existing_mir_rows == 0 && nrow(mir_targets) > 0) {
    for (k in seq_len(nrow(mir_targets))) {
      gene_rows[[row_i]] <- data.frame(
        mirna_mature_id = mir,
        axis_id = NA_character_,
        axis_label = NA_character_,
        gene_symbol_clean = mir_targets$gene_symbol_clean[k],
        evidence_mode = "target_only_no_q_le_0.10_axis_overlap",
        independent_axis_claim_allowed = FALSE,
        target_set_source = single_target_set,
        database = NA_character_,
        term_id = NA_character_,
        term_description = NA_character_,
        term_p_adjust = NA_real_,
        term_qvalue = NA_real_,
        term_count = NA_integer_,
        candidate_context = "target_only",
        gene_direction = if ("gene_direction" %in% colnames(mir_targets)) mir_targets$gene_direction[k] else NA_character_,
        gene_beta_RE = mir_targets$gene_beta_RE_num[k],
        gene_FDR_RE = mir_targets$gene_FDR_RE_num[k],
        gene_priority_set = if ("gene_priority_set" %in% colnames(mir_targets)) mir_targets$gene_priority_set[k] else NA_character_,
        target_evidence_tier = if ("target_evidence_tier" %in% colnames(mir_targets)) mir_targets$target_evidence_tier[k] else NA_character_,
        pair_priority_score = mir_targets$pair_priority_score_num[k],
        claim_guardrail = "Target support only; no axis enrichment claim.",
        stringsAsFactors = FALSE
      )

      row_i <- row_i + 1L
    }
  }
}

if (length(gene_rows) == 0) {
  gene_table <- data.frame()
} else {
  gene_table <- do.call(rbind, gene_rows)
}

summary_rows <- list()
s_i <- 1L

axis_ids_all <- axis_dict$axis_id
axis_ids_all <- axis_ids_all[axis_ids_all != "other_contextual"]

for (mir in expected_panel) {
  mir_target_set <- unname(mirna_to_target_set[mir])
  mir_targets <- target_pairs[target_pairs$mirna_mature_id == mir, , drop = FALSE]

  for (axis_id in axis_ids_all) {
    axis_label <- axis_dict$axis_label[match(axis_id, axis_dict$axis_id)]
    axis_label <- first_non_na(axis_label)

    sub_gene <- gene_table[
      gene_table$mirna_mature_id == mir &
        gene_table$axis_id == axis_id,
      ,
      drop = FALSE
    ]

    if (mir %in% primary_claim_miRNAs) {
      axis_sum_row <- axis_summary[
        axis_summary$target_set == mir_target_set &
          axis_summary$axis_id == axis_id,
        ,
        drop = FALSE
      ]
      claim_scope <- "candidate_specific_axis_claim_allowed_if_supported"
    } else {
      axis_sum_row <- axis_summary[
        axis_summary$target_set == mir_target_set &
          axis_summary$axis_id == axis_id,
        ,
        drop = FALSE
      ]
      claim_scope <- "low_input_contextual_only_no_independent_enrichment_claim"
    }

    n_genes <- length(unique(sub_gene$gene_symbol_clean[!is.na(sub_gene$gene_symbol_clean)]))
    n_terms <- length(unique(sub_gene$term_id[!is.na(sub_gene$term_id)]))
    n_databases <- length(unique(sub_gene$database[!is.na(sub_gene$database)]))

    best_p <- if (nrow(sub_gene) > 0 && any(!is.na(sub_gene$term_p_adjust))) {
      min(sub_gene$term_p_adjust, na.rm = TRUE)
    } else {
      NA_real_
    }

    top_terms <- if (nrow(sub_gene) > 0) {
      term_order <- unique(sub_gene$term_description[order(sub_gene$term_p_adjust)])
      collapse_unique(term_order, max_n = 10)
    } else {
      NA_character_
    }

    if (nrow(sub_gene) > 0) {
      genes <- unique(sub_gene$gene_symbol_clean)
      gene_rank_rows <- lapply(genes, function(gg) {
        z <- sub_gene[sub_gene$gene_symbol_clean == gg, , drop = FALSE]
        data.frame(
          gene_symbol_clean = gg,
          n_supporting_terms = length(unique(z$term_id[!is.na(z$term_id)])),
          n_supporting_databases = length(unique(z$database[!is.na(z$database)])),
          best_term_p_adjust = ifelse(
            any(!is.na(z$term_p_adjust)),
            min(z$term_p_adjust, na.rm = TRUE),
            NA_real_
          ),
          pair_priority_score = suppressWarnings(max(z$pair_priority_score, na.rm = TRUE)),
          gene_FDR_RE = suppressWarnings(min(z$gene_FDR_RE, na.rm = TRUE)),
          stringsAsFactors = FALSE
        )
      })
      gene_rank <- do.call(rbind, gene_rank_rows)
      gene_rank$pair_priority_score[is.infinite(gene_rank$pair_priority_score)] <- NA_real_
      gene_rank$gene_FDR_RE[is.infinite(gene_rank$gene_FDR_RE)] <- NA_real_
      gene_rank <- gene_rank[
        order(
          -gene_rank$n_supporting_terms,
          -gene_rank$n_supporting_databases,
          gene_rank$best_term_p_adjust,
          -gene_rank$pair_priority_score,
          gene_rank$gene_FDR_RE
        ),
        ,
        drop = FALSE
      ]
      top_genes <- collapse_unique(gene_rank$gene_symbol_clean, max_n = 20)
    } else {
      top_genes <- NA_character_
    }

    axis_status_from_enrichment <- if (nrow(axis_sum_row) > 0) {
      axis_sum_row$axis_status[1]
    } else {
      NA_character_
    }

    n_terms_q10_axis_from_enrichment <- if (nrow(axis_sum_row) > 0) {
      suppressWarnings(as.integer(axis_sum_row$`n_terms_q_le_0.10_axis`[1]))
    } else {
      0L
    }

    best_term_from_enrichment <- if (nrow(axis_sum_row) > 0) {
      axis_sum_row$best_term_axis[1]
    } else {
      NA_character_
    }

    independent_claim_allowed <- mir %in% primary_claim_miRNAs &&
      !is.na(axis_status_from_enrichment) &&
      axis_status_from_enrichment == "main_axis_supported_q_le_0.10" &&
      n_genes > 0 &&
      n_terms > 0

    contextual_only <- mir == low_input_miRNA && n_genes > 0

    axis_support_score <- ifelse(
      n_genes > 0,
      n_genes + 5 * n_terms + 3 * n_databases,
      0
    )

    support_class <- "no_axis_signal"

    if (independent_claim_allowed && n_terms >= 3 && n_genes >= 10) {
      support_class <- "strong_candidate_specific_axis"
    } else if (independent_claim_allowed && n_terms >= 1 && n_genes >= 3) {
      support_class <- "moderate_candidate_specific_axis"
    } else if (independent_claim_allowed && n_terms >= 1 && n_genes > 0) {
      support_class <- "weak_candidate_specific_axis"
    } else if (contextual_only) {
      support_class <- "contextual_low_input_axis_overlap"
    } else if (mir == low_input_miRNA) {
      support_class <- "low_input_no_axis_overlap"
    }

    claim_guardrail <- if (mir == low_input_miRNA) {
      "Use only as contextual/conditional target-axis overlap; do NOT claim independent pathway enrichment."
    } else if (independent_claim_allowed) {
      "Candidate-specific target enrichment supports this axis; wording must remain computational and hypothesis-generating."
    } else {
      "No candidate-specific q<=0.10 axis support; do not use as a main claim."
    }

    summary_rows[[s_i]] <- data.frame(
      mirna_mature_id = mir,
      axis_id = axis_id,
      axis_label = axis_label,
      target_set_source = mir_target_set,
      claim_scope = claim_scope,
      independent_axis_claim_allowed = independent_claim_allowed,
      n_total_anticorrelated_targets = nrow(mir_targets),
      n_axis_genes = n_genes,
      n_axis_terms = n_terms,
      n_axis_databases = n_databases,
      n_terms_q_le_0.10_axis_from_enrichment = n_terms_q10_axis_from_enrichment,
      best_p_adjust_from_gene_table = best_p,
      best_term_from_enrichment = best_term_from_enrichment,
      axis_status_from_enrichment = axis_status_from_enrichment,
      axis_support_score = axis_support_score,
      support_class = support_class,
      top_terms = top_terms,
      top_genes = top_genes,
      claim_guardrail = claim_guardrail,
      stringsAsFactors = FALSE
    )

    s_i <- s_i + 1L
  }
}

miRNA_axis_summary <- do.call(rbind, summary_rows)

top_gene_rows <- list()
tg_i <- 1L

valid_gene_table <- gene_table[
  !is.na(gene_table$axis_id) &
    !is.na(gene_table$gene_symbol_clean),
  ,
  drop = FALSE
]

if (nrow(valid_gene_table) > 0) {
  keys <- unique(paste(
    valid_gene_table$mirna_mature_id,
    valid_gene_table$axis_id,
    valid_gene_table$gene_symbol_clean,
    sep = "___"
  ))

  for (kk in keys) {
    parts <- strsplit(kk, "___", fixed = TRUE)[[1]]
    mir <- parts[1]
    axis_id <- parts[2]
    gg <- parts[3]

    z <- valid_gene_table[
      valid_gene_table$mirna_mature_id == mir &
        valid_gene_table$axis_id == axis_id &
        valid_gene_table$gene_symbol_clean == gg,
      ,
      drop = FALSE
    ]

    axis_label <- first_non_na(z$axis_label)

    top_gene_rows[[tg_i]] <- data.frame(
      mirna_mature_id = mir,
      axis_id = axis_id,
      axis_label = axis_label,
      gene_symbol_clean = gg,
      n_supporting_terms = length(unique(z$term_id[!is.na(z$term_id)])),
      n_supporting_databases = length(unique(z$database[!is.na(z$database)])),
      best_term_p_adjust = ifelse(
        any(!is.na(z$term_p_adjust)),
        min(z$term_p_adjust, na.rm = TRUE),
        NA_real_
      ),
      supporting_terms = collapse_unique(z$term_description, max_n = 12),
      supporting_databases = collapse_unique(z$database, max_n = 6),
      gene_direction = first_non_na(z$gene_direction),
      gene_beta_RE = first_non_na(z$gene_beta_RE),
      gene_FDR_RE = first_non_na(z$gene_FDR_RE),
      gene_priority_set = first_non_na(z$gene_priority_set),
      target_evidence_tier = first_non_na(z$target_evidence_tier),
      pair_priority_score = suppressWarnings(max(z$pair_priority_score, na.rm = TRUE)),
      independent_axis_claim_allowed = any(z$independent_axis_claim_allowed, na.rm = TRUE),
      claim_guardrail = first_non_na(z$claim_guardrail),
      stringsAsFactors = FALSE
    )

    tg_i <- tg_i + 1L
  }
}

if (length(top_gene_rows) > 0) {
  top_genes <- do.call(rbind, top_gene_rows)
  top_genes$pair_priority_score[is.infinite(top_genes$pair_priority_score)] <- NA_real_
  top_genes <- top_genes[
    order(
      top_genes$mirna_mature_id,
      top_genes$axis_id,
      -top_genes$n_supporting_terms,
      -top_genes$n_supporting_databases,
      top_genes$best_term_p_adjust,
      -top_genes$pair_priority_score
    ),
    ,
    drop = FALSE
  ]
} else {
  top_genes <- data.frame()
}

wide_base <- miRNA_axis_summary[, c(
  "mirna_mature_id",
  "axis_id",
  "axis_support_score",
  "support_class",
  "independent_axis_claim_allowed"
), drop = FALSE]

axis_ids <- unique(wide_base$axis_id)
miRNAs <- expected_panel

wide_rows <- list()

for (mir in miRNAs) {
  row <- data.frame(
    mirna_mature_id = mir,
    stringsAsFactors = FALSE
  )

  for (ax in axis_ids) {
    sub <- wide_base[
      wide_base$mirna_mature_id == mir &
        wide_base$axis_id == ax,
      ,
      drop = FALSE
    ]

    score <- ifelse(nrow(sub) > 0, sub$axis_support_score[1], 0)
    class <- ifelse(nrow(sub) > 0, sub$support_class[1], "no_axis_signal")
    claim <- ifelse(nrow(sub) > 0, sub$independent_axis_claim_allowed[1], FALSE)

    safe_ax <- gsub("[^A-Za-z0-9]+", "_", ax)

    row[[paste0("score_", safe_ax)]] <- score
    row[[paste0("class_", safe_ax)]] <- class
    row[[paste0("independent_claim_", safe_ax)]] <- claim
  }

  wide_rows[[mir]] <- row
}

miRNA_axis_wide <- do.call(rbind, wide_rows)
rownames(miRNA_axis_wide) <- NULL

main_axis_summary <- miRNA_axis_summary[
  miRNA_axis_summary$independent_axis_claim_allowed == TRUE,
  ,
  drop = FALSE
]

let7_main_n <- length(unique(main_axis_summary$axis_id[
  main_axis_summary$mirna_mature_id == "hsa-let-7e-5p"
]))

mir1271_main_n <- length(unique(main_axis_summary$axis_id[
  main_axis_summary$mirna_mature_id == "hsa-miR-1271-5p"
]))

mir146_independent_n <- length(unique(main_axis_summary$axis_id[
  main_axis_summary$mirna_mature_id == "hsa-miR-146b-3p"
]))

mir146_contextual_n <- length(unique(miRNA_axis_summary$axis_id[
  miRNA_axis_summary$mirna_mature_id == "hsa-miR-146b-3p" &
    miRNA_axis_summary$support_class == "contextual_low_input_axis_overlap"
]))

status_reason <- character(0)

if (let7_main_n >= 2 && mir1271_main_n >= 1 && mir146_independent_n == 0) {
  status_reason <- c(
    status_reason,
    "let_7e_has_multiple_candidate_specific_axes",
    "miR_1271_has_at_least_one_candidate_specific_axis",
    "miR_146b_has_no_independent_axis_claim_as_required"
  )
} else if (let7_main_n >= 1 && mir1271_main_n >= 1 && mir146_independent_n == 0) {
  status_reason <- c(
    status_reason,
    "both_primary_candidates_have_some_axis_support_but_axis_strength_needs_cautious_wording",
    "miR_146b_guardrail_preserved"
  )
} else {
  status_reason <- c(
    status_reason,
    "primary_candidate_axis_support_insufficient_or_guardrail_failed"
  )
}

qc <- data.frame(
  audit_version = "v1",
  timestamp = as.character(Sys.time()),
  project_root = project_root,
  n_panel_miRNAs = length(expected_panel),
  n_gene_axis_rows = nrow(gene_table),
  n_unique_axis_genes = ifelse(nrow(gene_table) > 0, length(unique(gene_table$gene_symbol_clean)), 0),
  n_axis_summary_rows = nrow(miRNA_axis_summary),
  n_top_gene_rows = nrow(top_genes),
  let7_main_axis_count = let7_main_n,
  miR1271_main_axis_count = mir1271_main_n,
  miR146_independent_axis_count = mir146_independent_n,
  miR146_contextual_axis_overlap_count = mir146_contextual_n,
  miR146_independent_axis_interpretation_allowed = FALSE,
  status = status,
  status_reason = paste(unique(status_reason), collapse = "; "),
  stringsAsFactors = FALSE
)

gene_table_out <- file.path(
  pathway_dir,
  "clean_T2D_miRNA_axis_gene_table_v1.csv"
)

summary_out <- file.path(
  pathway_dir,
  "clean_T2D_miRNA_axis_summary_v1.csv"
)

wide_out <- file.path(
  pathway_dir,
  "clean_T2D_miRNA_axis_summary_wide_v1.csv"
)

top_genes_out <- file.path(
  pathway_dir,
  "clean_T2D_miRNA_axis_top_genes_v1.csv"
)

qc_out <- file.path(
  pathway_dir,
  "clean_T2D_miRNA_axis_matrix_QC_v1.csv"
)

utils::write.csv(gene_table, gene_table_out, row.names = FALSE)
utils::write.csv(miRNA_axis_summary, summary_out, row.names = FALSE)
utils::write.csv(miRNA_axis_wide, wide_out, row.names = FALSE)
utils::write.csv(top_genes, top_genes_out, row.names = FALSE)
utils::write.csv(qc, qc_out, row.names = FALSE)

main_preview <- miRNA_axis_summary[
  miRNA_axis_summary$independent_axis_claim_allowed == TRUE,
  c(
    "mirna_mature_id",
    "axis_id",
    "axis_label",
    "n_axis_genes",
    "n_axis_terms",
    "n_axis_databases",
    "best_p_adjust_from_gene_table",
    "support_class",
    "top_terms",
    "top_genes"
  ),
  drop = FALSE
]

if (nrow(main_preview) > 0) {
} else {
}
