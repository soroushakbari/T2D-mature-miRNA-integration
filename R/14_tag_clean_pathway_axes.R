options(stringsAsFactors = FALSE)

if (!requireNamespace("here", quietly = TRUE)) {
  stop("Package 'here' is required. Install it first: install.packages('here')")
}

project_root <- here::here()

pathway_dir <- file.path(project_root, "results", "tables", "pathway")
log_dir     <- file.path(project_root, "logs")

dir.create(pathway_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(log_dir, "tag_clean_pathway_axes_v1.txt")

sink(log_file, split = TRUE)
on.exit({
  sink()
}, add = TRUE)

Q_MAIN <- 0.10
Q_REVIEW <- 0.25

expected_panel <- c(
  "hsa-miR-1271-5p",
  "hsa-let-7e-5p",
  "hsa-miR-146b-3p"
)

low_input_target_set <- "hsa_miR_146b_3p"

primary_target_sets <- c(
  "all_panel_combined",
  "primary_core_combined",
  "hsa_miR_1271_5p",
  "hsa_let_7e_5p"
)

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
      warning("Could not read optional file: ", rel_path, "\nError: ", conditionMessage(dat))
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

standardize_enrichment_input <- function(dat, database_name) {
  if (nrow(dat) == 0) return(dat)

  required_cols <- c(
    "database",
    "target_set",
    "target_set_label",
    "candidate_context",
    "input_gene_id_type",
    "n_input_symbols",
    "n_input_mappable_ids",
    "skipped",
    "skip_reason",
    "ID",
    "Description",
    "GeneRatio",
    "BgRatio",
    "pvalue",
    "p.adjust",
    "qvalue",
    "geneID",
    "Count",
    "gene_symbols_in_term",
    "relevance_keyword_flag",
    "source_error"
  )

  for (cc in required_cols) {
    if (!cc %in% colnames(dat)) {
      dat[[cc]] <- NA
    }
  }

  dat$database <- ifelse(is.na(dat$database) | dat$database == "", database_name, dat$database)
  dat$pvalue <- safe_num(dat$pvalue)
  dat$p.adjust <- safe_num(dat$p.adjust)
  dat$qvalue <- safe_num(dat$qvalue)
  dat$Count <- suppressWarnings(as.integer(dat$Count))
  dat$n_input_symbols <- suppressWarnings(as.integer(dat$n_input_symbols))
  dat$n_input_mappable_ids <- suppressWarnings(as.integer(dat$n_input_mappable_ids))

  dat$skipped <- as.logical(dat$skipped)
  dat$skipped[is.na(dat$skipped)] <- FALSE

  dat$Description <- clean_chr(dat$Description)
  dat$target_set <- clean_chr(dat$target_set)
  dat$candidate_context <- clean_chr(dat$candidate_context)
  dat$gene_symbols_in_term <- clean_chr(dat$gene_symbols_in_term)

  dat[, required_cols, drop = FALSE]
}

tag_axis <- function(text, pattern) {
  text <- clean_chr(text)
  if (is.na(text)) return(FALSE)
  grepl(pattern, text, ignore.case = TRUE, perl = TRUE)
}

axis_flags_for_text <- function(text, axis_dictionary) {
  flags <- vapply(
    seq_len(nrow(axis_dictionary)),
    function(i) {
      tag_axis(text, axis_dictionary$regex[i])
    },
    logical(1)
  )

  names(flags) <- axis_dictionary$axis_id
  flags
}

axis_dictionary <- data.frame(
  axis_id = c(
    "inflammatory_innate_immunity",
    "insulin_metabolic",
    "AMPK_energy_stress",
    "beta_cell_endocrine_stress",
    "adipogenesis_lipid_metabolism",
    "vascular_endothelial_stress",
    "small_GTPase_signalling",
    "growth_factor_stress_response",
    "RNA_protein_turnover",
    "other_contextual"
  ),
  axis_label = c(
    "Inflammatory / innate immune signalling",
    "Insulin / glucose / metabolic signalling",
    "AMPK / energy stress / autophagy",
    "Beta-cell / endocrine / secretion stress",
    "Adipogenesis / lipid metabolism",
    "Vascular / endothelial / renal-microvascular stress",
    "Small GTPase / cytoskeletal signalling",
    "Growth-factor / MAPK / stress-response signalling",
    "RNA / protein turnover / post-transcriptional control",
    "Other contextual pathway"
  ),
  regex = c(
    paste(
      c(
        "nf[- ]?kappa",
        "nfkb",
        "tnf",
        "tumou?r necrosis",
        "interleukin",
        "\\bil[- ]?[0-9]",
        "cytokine",
        "chemokine",
        "toll",
        "\\btlr\\b",
        "lipopolysaccharide",
        "bacterial",
        "innate",
        "immune",
        "leukocyte",
        "macrophage",
        "monocyte",
        "inflamm"
      ),
      collapse = "|"
    ),
    paste(
      c(
        "insulin",
        "glucose",
        "glycol",
        "gluconeogenesis",
        "glycogen",
        "metabolic",
        "metabolism",
        "diabetes",
        "adiponectin",
        "pi3k",
        "\\bakt\\b",
        "mtor",
        "foxo",
        "carbohydrate"
      ),
      collapse = "|"
    ),
    paste(
      c(
        "\\bampk\\b",
        "energy",
        "nutrient",
        "autophag",
        "oxidative",
        "reactive oxygen",
        "\\bros\\b",
        "mitochond",
        "osmotic stress",
        "starvation",
        "hypoxia"
      ),
      collapse = "|"
    ),
    paste(
      c(
        "beta[- ]?cell",
        "pancreatic",
        "endocrine",
        "insulin secretion",
        "secretion",
        "er stress",
        "unfolded protein"
      ),
      collapse = "|"
    ),
    paste(
      c(
        "adip",
        "lipid",
        "fatty acid",
        "cholesterol",
        "triglyceride",
        "\\bppar",
        "sterol",
        "lipoprotein"
      ),
      collapse = "|"
    ),
    paste(
      c(
        "endothelial",
        "vascular",
        "vasculature",
        "angiogen",
        "smooth muscle",
        "platelet",
        "glomerulus",
        "glomerular",
        "kidney",
        "renal",
        "hypoxia",
        "blood vessel"
      ),
      collapse = "|"
    ),
    paste(
      c(
        "small gtpase",
        "\\bgtpase",
        "\\brho\\b",
        "\\bras\\b",
        "\\brac\\b",
        "\\brab\\b",
        "cytoskeleton",
        "actin",
        "cell migration",
        "cell motility",
        "focal adhesion"
      ),
      collapse = "|"
    ),
    paste(
      c(
        "growth factor",
        "\\bngf\\b",
        "\\begf\\b",
        "\\bfgf\\b",
        "\\bvegf\\b",
        "\\bpdgf\\b",
        "mapk",
        "erk",
        "jak",
        "stat",
        "tgf",
        "notch",
        "wnt",
        "runx",
        "stress response",
        "apoptotic signaling",
        "apoptosis"
      ),
      collapse = "|"
    ),
    paste(
      c(
        "\\brna\\b",
        "mrna",
        "transcription",
        "translation",
        "ribosom",
        "splice",
        "splicing",
        "protein turnover",
        "ubiquitin",
        "proteasome",
        "post[- ]?transcription"
      ),
      collapse = "|"
    ),
    paste(
      c(
        ".+"
      ),
      collapse = "|"
    )
  ),
  intended_interpretation = c(
    "T2D-compatible inflammatory and innate immune signalling, including NF-kB/TNF/LPS-like response terms.",
    "Glucose, insulin, PI3K-AKT/mTOR/FoxO and broad metabolic stress terms relevant to T2D biology.",
    "Energy stress, autophagy, oxidative/osmotic stress and mitochondrial-adaptive processes.",
    "Pancreatic endocrine, beta-cell, secretion and ER-stress contextual terms.",
    "Adipocyte, lipid, fatty-acid, cholesterol and PPAR-related metabolic context.",
    "Vascular, endothelial, smooth muscle, hypoxia and renal-microvascular terms relevant to diabetic complications.",
    "Small GTPase, Rho/Ras/Rab, cytoskeletal and migration-related signalling.",
    "Growth-factor, MAPK/ERK, Notch/Wnt/RUNX and stress-response/apoptosis signalling.",
    "RNA processing, transcription/translation, ubiquitin/protein turnover and post-transcriptional control.",
    "Terms not captured by the main biological axes; should not be overinterpreted."
  ),
  stringsAsFactors = FALSE
)

go_rel <- "results/tables/pathway/clean_T2D_target_GO_BP_enrichment_v1.csv"
kegg_rel <- "results/tables/pathway/clean_T2D_target_KEGG_enrichment_v1.csv"
reactome_rel <- "results/tables/pathway/clean_T2D_target_Reactome_enrichment_v1.csv"
hallmark_rel <- "results/tables/pathway/clean_T2D_target_Hallmark_enrichment_v1.csv"
enrich_qc_rel <- "results/tables/pathway/clean_T2D_target_enrichment_QC_v1.csv"

go_df <- standardize_enrichment_input(safe_read_csv(go_rel), "GO_BP")
kegg_df <- standardize_enrichment_input(safe_read_csv(kegg_rel), "KEGG")
reactome_df <- standardize_enrichment_input(safe_read_csv(reactome_rel), "Reactome")
hallmark_df <- standardize_enrichment_input(safe_read_csv(hallmark_rel), "Hallmark")
enrich_qc <- safe_read_csv(enrich_qc_rel, required = FALSE)

all_terms <- rbind(go_df, kegg_df, reactome_df, hallmark_df)

all_terms$is_tested_term <- all_terms$skipped == FALSE &
  !is.na(all_terms$ID) &
  !is.na(all_terms$Description) &
  !is.na(all_terms$p.adjust)

all_terms$is_q_le_0_25 <- all_terms$is_tested_term & all_terms$p.adjust <= Q_REVIEW
all_terms$is_q_le_0_10 <- all_terms$is_tested_term & all_terms$p.adjust <= Q_MAIN
all_terms$is_q_le_0_05 <- all_terms$is_tested_term & all_terms$p.adjust <= 0.05

all_terms$is_low_input_candidate <- all_terms$target_set == low_input_target_set
all_terms$interpretation_scope <- ifelse(
  all_terms$is_low_input_candidate,
  "low_input_conditional_do_not_use_as_independent_enrichment_claim",
  ifelse(
    all_terms$target_set %in% primary_target_sets,
    "primary_or_combined_interpretable",
    "review_only"
  )
)

axis_flags <- matrix(
  FALSE,
  nrow = nrow(all_terms),
  ncol = nrow(axis_dictionary)
)

colnames(axis_flags) <- paste0("axis_", axis_dictionary$axis_id)

for (i in seq_len(nrow(all_terms))) {
  desc <- all_terms$Description[i]

  text_for_axis <- desc

  flags <- axis_flags_for_text(text_for_axis, axis_dictionary)

  specific_flags <- flags[names(flags) != "other_contextual"]
  flags["other_contextual"] <- !any(specific_flags, na.rm = TRUE)

  axis_flags[i, ] <- flags
}

axis_flags_df <- as.data.frame(axis_flags, stringsAsFactors = FALSE)

all_tagged <- cbind(all_terms, axis_flags_df)

get_axis_ids <- function(row_flags) {
  axis_ids <- axis_dictionary$axis_id[as.logical(row_flags)]
  if (length(axis_ids) == 0) return(NA_character_)
  paste(axis_ids, collapse = "; ")
}

get_axis_labels <- function(row_flags) {
  axis_labels <- axis_dictionary$axis_label[as.logical(row_flags)]
  if (length(axis_labels) == 0) return(NA_character_)
  paste(axis_labels, collapse = "; ")
}

axis_flag_cols <- colnames(axis_flags_df)

all_tagged$axis_ids <- apply(
  all_tagged[, axis_flag_cols, drop = FALSE],
  1,
  get_axis_ids
)

all_tagged$axis_labels <- apply(
  all_tagged[, axis_flag_cols, drop = FALSE],
  1,
  get_axis_labels
)

all_tagged$term_strength_class <- ifelse(
  !all_tagged$is_tested_term,
  "not_tested_or_skipped",
  ifelse(
    all_tagged$is_q_le_0_05,
    "q_le_0.05",
    ifelse(
      all_tagged$is_q_le_0_10,
      "q_le_0.10",
      ifelse(
        all_tagged$is_q_le_0_25,
        "q_le_0.25_review",
        "not_significant_for_axis_summary"
      )
    )
  )
)

all_tagged$axis_claim_allowed <- all_tagged$is_q_le_0_10 &
  !all_tagged$is_low_input_candidate &
  all_tagged$interpretation_scope == "primary_or_combined_interpretable"

all_tagged$axis_review_allowed <- all_tagged$is_q_le_0_25 &
  !all_tagged$is_low_input_candidate

q10_tagged <- all_tagged[
  all_tagged$is_q_le_0_10 &
    all_tagged$is_tested_term,
  ,
  drop = FALSE
]

q10_tagged <- q10_tagged[
  order(
    q10_tagged$database,
    q10_tagged$target_set,
    q10_tagged$p.adjust,
    q10_tagged$pvalue
  ),
  ,
  drop = FALSE
]

build_axis_summary <- function(tagged_df, axis_dictionary) {
  rows <- list()
  k <- 1L

  target_sets <- sort(unique(tagged_df$target_set[!is.na(tagged_df$target_set)]))

  for (ts in target_sets) {
    sub_ts <- tagged_df[tagged_df$target_set == ts, , drop = FALSE]

    for (a in seq_len(nrow(axis_dictionary))) {
      axis_id <- axis_dictionary$axis_id[a]
      axis_label <- axis_dictionary$axis_label[a]
      flag_col <- paste0("axis_", axis_id)

      sub_axis <- sub_ts[
        sub_ts[[flag_col]] == TRUE &
          sub_ts$is_tested_term,
        ,
        drop = FALSE
      ]

      sub_axis_q25 <- sub_axis[sub_axis$p.adjust <= Q_REVIEW, , drop = FALSE]
      sub_axis_q10 <- sub_axis[sub_axis$p.adjust <= Q_MAIN, , drop = FALSE]
      sub_axis_q05 <- sub_axis[sub_axis$p.adjust <= 0.05, , drop = FALSE]

      sub_axis_q10_allowed <- sub_axis_q10[
        sub_axis_q10$axis_claim_allowed == TRUE,
        ,
        drop = FALSE
      ]

      sub_axis_q25_review <- sub_axis_q25[
        sub_axis_q25$axis_review_allowed == TRUE,
        ,
        drop = FALSE
      ]

      best <- sub_axis[order(sub_axis$p.adjust, sub_axis$pvalue), , drop = FALSE]
      best_q10 <- sub_axis_q10[order(sub_axis_q10$p.adjust, sub_axis_q10$pvalue), , drop = FALSE]
      best_q25 <- sub_axis_q25[order(sub_axis_q25$p.adjust, sub_axis_q25$pvalue), , drop = FALSE]

      top_terms_q10 <- if (nrow(best_q10) > 0) {
        collapse_unique(best_q10$Description, max_n = 8)
      } else {
        NA_character_
      }

      top_terms_q25 <- if (nrow(best_q25) > 0) {
        collapse_unique(best_q25$Description, max_n = 8)
      } else {
        NA_character_
      }

      top_genes_q10 <- if (nrow(best_q10) > 0) {
        collapse_unique(unlist(strsplit(paste(best_q10$gene_symbols_in_term, collapse = "/"), "/", fixed = TRUE)), max_n = 40)
      } else {
        NA_character_
      }

      axis_status <- "no_signal"

      if (ts == low_input_target_set) {
        axis_status <- "low_input_candidate_not_interpretable_for_enrichment"
      } else if (nrow(sub_axis_q10_allowed) > 0) {
        axis_status <- "main_axis_supported_q_le_0.10"
      } else if (nrow(sub_axis_q25_review) > 0) {
        axis_status <- "review_axis_supported_q_le_0.25"
      } else if (nrow(sub_axis) > 0) {
        axis_status <- "terms_present_but_not_significant"
      }

      rows[[k]] <- data.frame(
        target_set = ts,
        target_set_label = collapse_unique(sub_ts$target_set_label, max_n = 3),
        candidate_context = collapse_unique(sub_ts$candidate_context, max_n = 3),
        axis_id = axis_id,
        axis_label = axis_label,
        interpretation_scope = collapse_unique(sub_ts$interpretation_scope, max_n = 3),
        n_tested_terms_axis = nrow(sub_axis),
        n_terms_q_le_0.25_axis = nrow(sub_axis_q25),
        n_terms_q_le_0.10_axis = nrow(sub_axis_q10),
        n_terms_q_le_0.05_axis = nrow(sub_axis_q05),
        n_main_claim_terms_q_le_0.10 = nrow(sub_axis_q10_allowed),
        best_p_adjust_axis = ifelse(nrow(best) > 0, best$p.adjust[1], NA_real_),
        best_term_axis = ifelse(nrow(best) > 0, best$Description[1], NA_character_),
        top_terms_q_le_0.10 = top_terms_q10,
        top_terms_q_le_0.25 = top_terms_q25,
        top_genes_from_q_le_0.10_terms = top_genes_q10,
        axis_status = axis_status,
        stringsAsFactors = FALSE
      )

      k <- k + 1L
    }
  }

  do.call(rbind, rows)
}

axis_summary <- build_axis_summary(all_tagged, axis_dictionary)

primary_axis_summary <- axis_summary[
  axis_summary$target_set %in% primary_target_sets,
  ,
  drop = FALSE
]

main_axes_supported <- primary_axis_summary[
  primary_axis_summary$axis_status == "main_axis_supported_q_le_0.10" &
    primary_axis_summary$axis_id != "other_contextual",
  ,
  drop = FALSE
]

let7_axes <- axis_summary[
  axis_summary$target_set == "hsa_let_7e_5p" &
    axis_summary$axis_status == "main_axis_supported_q_le_0.10" &
    axis_summary$axis_id != "other_contextual",
  ,
  drop = FALSE
]

mir1271_axes <- axis_summary[
  axis_summary$target_set == "hsa_miR_1271_5p" &
    axis_summary$axis_status == "main_axis_supported_q_le_0.10" &
    axis_summary$axis_id != "other_contextual",
  ,
  drop = FALSE
]

miR146_axes <- axis_summary[
  axis_summary$target_set == "hsa_miR_146b_3p",
  ,
  drop = FALSE
]

n_primary_axes_supported <- length(unique(main_axes_supported$axis_id))
n_let7_axes_supported <- length(unique(let7_axes$axis_id))
n_mir1271_axes_supported <- length(unique(mir1271_axes$axis_id))

status_reason <- character(0)

if (n_primary_axes_supported >= 2 && n_let7_axes_supported >= 2 && n_mir1271_axes_supported >= 1) {
  status_reason <- c(
    status_reason,
    "at_least_two_primary_or_combined_axes_supported",
    "let_7e_has_multiple_supported_axes",
    "miR_1271_has_at_least_one_supported_axis"
  )
} else if (n_primary_axes_supported >= 2 && n_let7_axes_supported >= 2 && n_mir1271_axes_supported == 0) {
  status_reason <- c(
    status_reason,
    "combined_and_let_7e_axes_supported_but_miR_1271_single_candidate_axis_signal_is_weak"
  )
} else if (n_primary_axes_supported >= 1) {
  status <- "conditional_support_CURATED_AXIS_REVIEW_NEEDED_BEFORE_1D"
  status_reason <- c(
    status_reason,
    "limited_axis_signal_detected_but_manual_review_needed_before_miRNA_axis_matrix"
  )
} else {
  status_reason <- c(
    status_reason,
    "no_noncontextual_axis_supported_at_q_le_0.10_for_primary_target_sets"
  )
}

status_reason <- c(
  status_reason,
  "miR_146b_3p_low_input_candidate_not_independent_pathway_enrichment_claim"
)

qc <- data.frame(
  audit_version = "v1",
  timestamp = as.character(Sys.time()),
  project_root = project_root,
  n_total_enrichment_rows = nrow(all_tagged),
  n_tested_terms = sum(all_tagged$is_tested_term, na.rm = TRUE),
  n_terms_q_le_0.25 = sum(all_tagged$is_q_le_0_25, na.rm = TRUE),
  n_terms_q_le_0.10 = sum(all_tagged$is_q_le_0_10, na.rm = TRUE),
  n_terms_q_le_0.05 = sum(all_tagged$is_q_le_0_05, na.rm = TRUE),
  n_axis_dictionary_entries = nrow(axis_dictionary),
  n_primary_axes_supported_q_le_0.10 = n_primary_axes_supported,
  n_let7_axes_supported_q_le_0.10 = n_let7_axes_supported,
  n_miR1271_axes_supported_q_le_0.10 = n_mir1271_axes_supported,
  miR146_independent_axis_interpretation_allowed = FALSE,
  status = status,
  status_reason = paste(unique(status_reason), collapse = "; "),
  stringsAsFactors = FALSE
)

all_tagged_out <- file.path(
  pathway_dir,
  "clean_T2D_core_pathways_all_tagged_v1.csv"
)

q10_tagged_out <- file.path(
  pathway_dir,
  "clean_T2D_core_pathways_q_le_0.1_tagged_v1.csv"
)

axis_summary_out <- file.path(
  pathway_dir,
  "clean_T2D_core_axes_summary_v1.csv"
)

axis_dictionary_out <- file.path(
  pathway_dir,
  "clean_T2D_pathway_axis_dictionary_v1.csv"
)

qc_out <- file.path(
  pathway_dir,
  "clean_T2D_pathway_axis_tagging_QC_v1.csv"
)

utils::write.csv(all_tagged, all_tagged_out, row.names = FALSE)
utils::write.csv(q10_tagged, q10_tagged_out, row.names = FALSE)
utils::write.csv(axis_summary, axis_summary_out, row.names = FALSE)
utils::write.csv(axis_dictionary, axis_dictionary_out, row.names = FALSE)
utils::write.csv(qc, qc_out, row.names = FALSE)

supported_axes_preview <- axis_summary[
  axis_summary$axis_status == "main_axis_supported_q_le_0.10" &
    axis_summary$axis_id != "other_contextual",
  ,
  drop = FALSE
]

if (nrow(supported_axes_preview) > 0) {
  preview_cols <- c(
    "target_set",
    "candidate_context",
    "axis_id",
    "axis_label",
    "n_terms_q_le_0.10_axis",
    "best_p_adjust_axis",
    "best_term_axis",
    "top_terms_q_le_0.10"
  )

} else {
}
