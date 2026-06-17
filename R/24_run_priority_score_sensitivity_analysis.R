options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  if (!requireNamespace("here", quietly = TRUE)) stop("Missing package: here")
})

project_root <- here::here()

in_dir <- file.path(project_root, "results", "tables", "integration")
out_dir <- in_dir
log_dir <- file.path(project_root, "logs")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(log_dir, "run_priority_score_sensitivity_analysis_v1.txt")
sink(log_file, split = TRUE)
on.exit(sink(), add = TRUE)

set.seed(20260518)

expected_panel <- c(
  "hsa-miR-1271-5p",
  "hsa-let-7e-5p",
  "hsa-miR-146b-3p"
)

layers <- c(
  "disease_meta",
  "target_network",
  "pathway_axis",
  "EV",
  "validation",
  "metformin",
  "comparative_experimental"
)

component_cols <- c(
  disease_meta = "disease_meta_component",
  target_network = "target_network_component",
  pathway_axis = "pathway_axis_component",
  EV = "EV_component",
  validation = "validation_component",
  metformin = "metformin_component",
  comparative_experimental = "comparative_experimental_component"
)

read_csv_required <- function(path) {
  if (!file.exists(path)) stop("Missing required file: ", path)

  tryCatch(
    utils::read.csv(
      path,
      check.names = FALSE,
      stringsAsFactors = FALSE,
      fileEncoding = "UTF-8-BOM"
    ),
    error = function(e) stop("Could not read file: ", path, "\n", conditionMessage(e))
  )
}

clean_chr <- function(x) {
  x <- as.character(x)
  x <- iconv(x, from = "", to = "UTF-8", sub = "byte")
  x <- trimws(x)
  x[x %in% c("", "NA", "NaN", "NULL", "null", "None")] <- NA_character_
  x
}

collapse_unique <- function(x, max_n = 20) {
  x <- unique(clean_chr(x))
  x <- x[!is.na(x)]

  if (length(x) == 0) return(NA_character_)
  if (length(x) > max_n) return(paste0(paste(head(x, max_n), collapse = "; "), "; ..."))

  paste(x, collapse = "; ")
}

normalize_mirna <- function(x) {
  x <- clean_chr(x)
  x <- gsub("_", "-", x, fixed = TRUE)
  x <- gsub("\\.", "-", x)
  x <- gsub("\\s+", "", x, perl = TRUE)
  x <- gsub("^HSA-", "hsa-", x, ignore.case = TRUE, perl = TRUE)
  x <- gsub("^hsa-mir-", "hsa-miR-", x, ignore.case = TRUE, perl = TRUE)
  x <- gsub("^hsa-miR-", "hsa-miR-", x, ignore.case = TRUE, perl = TRUE)
  x <- gsub("^hsa-let-", "hsa-let-", x, ignore.case = TRUE, perl = TRUE)
  x
}

required_cols_present <- function(dat, cols) {
  missing <- setdiff(cols, colnames(dat))
  if (length(missing) > 0) stop("Missing required columns: ", paste(missing, collapse = "; "))
  TRUE
}

rank_desc_ties_min <- function(x) {
  rank(-as.numeric(x), ties.method = "min")
}

top_set <- function(score_vec, ids) {
  mx <- max(score_vec, na.rm = TRUE)
  ids[abs(score_vec - mx) < 1e-9]
}

dirichlet_sample <- function(alpha) {
  x <- rgamma(length(alpha), shape = alpha, rate = 1)
  x / sum(x)
}

score_one_profile <- function(component_dat, weight_vec) {
  score <- rep(0, nrow(component_dat))

  for (layer in names(weight_vec)) {
    comp_col <- component_cols[[layer]]
    score <- score + component_dat[[comp_col]] * weight_vec[[layer]]
  }

  score
}

build_score_rows <- function(component_dat, scenario_name, scenario_type, weight_vec) {
  score <- score_one_profile(component_dat, weight_vec)
  rk <- rank_desc_ties_min(score)
  top_ids <- top_set(score, component_dat$mirna_mature_id)

  rows <- lapply(seq_len(nrow(component_dat)), function(i) {
    data.frame(
      scenario_name = scenario_name,
      scenario_type = scenario_type,
      mirna_mature_id = component_dat$mirna_mature_id[i],
      score_100 = score[i],
      rank = rk[i],
      is_top_rank = component_dat$mirna_mature_id[i] %in% top_ids,
      top_rank_set = collapse_unique(top_ids, 10),
      disease_meta_weight = weight_vec[["disease_meta"]],
      target_network_weight = weight_vec[["target_network"]],
      pathway_axis_weight = weight_vec[["pathway_axis"]],
      EV_weight = weight_vec[["EV"]],
      validation_weight = weight_vec[["validation"]],
      metformin_weight = weight_vec[["metformin"]],
      comparative_experimental_weight = weight_vec[["comparative_experimental"]],
      stringsAsFactors = FALSE
    )
  })

  do.call(rbind, rows)
}

component_summary_by_candidate <- function(dat, scenario_filter, label) {
  sub <- dat[dat$scenario_group == scenario_filter, , drop = FALSE]

  rows <- lapply(unique(sub$mirna_mature_id), function(miR) {
    s <- sub[sub$mirna_mature_id == miR, , drop = FALSE]

    data.frame(
      scenario_group = label,
      mirna_mature_id = miR,
      n_scenarios = length(unique(s$scenario_name)),
      score_min = min(s$score_100, na.rm = TRUE),
      score_median = stats::median(s$score_100, na.rm = TRUE),
      score_mean = mean(s$score_100, na.rm = TRUE),
      score_max = max(s$score_100, na.rm = TRUE),
      score_sd = stats::sd(s$score_100),
      best_rank = min(s$rank, na.rm = TRUE),
      worst_rank = max(s$rank, na.rm = TRUE),
      top_rank_frequency = mean(s$is_top_rank, na.rm = TRUE),
      stringsAsFactors = FALSE
    )
  })

  do.call(rbind, rows)
}

final_path <- file.path(in_dir, "T2D_miRNA_priority_index_final_multilayer_v1.csv")
weights_path <- file.path(in_dir, "T2D_miRNA_priority_score_weights_v1.csv")
repair_qc_path <- file.path(in_dir, "T2D_miRNA_priority_score_metformin_repair_QC_v1.csv")
feature_qc_path <- file.path(in_dir, "T2D_miRNA_multilayer_feature_matrix_QC_v1.csv")

final_index <- read_csv_required(final_path)
base_weights <- read_csv_required(weights_path)
metformin_repair_qc <- read_csv_required(repair_qc_path)
feature_qc <- read_csv_required(feature_qc_path)

required_cols_present(final_index, c("mirna_mature_id", unname(component_cols)))
required_cols_present(base_weights, c("score_profile", "layer", "weight_points"))

final_index$mirna_mature_id <- normalize_mirna(final_index$mirna_mature_id)

missing_panel <- setdiff(expected_panel, final_index$mirna_mature_id)
if (length(missing_panel) > 0) {
  stop("Final priority index missing expected candidate(s): ", paste(missing_panel, collapse = "; "))
}

component_dat <- final_index[match(expected_panel, final_index$mirna_mature_id), c("mirna_mature_id", unname(component_cols)), drop = FALSE]

for (cc in unname(component_cols)) {
  component_dat[[cc]] <- suppressWarnings(as.numeric(component_dat[[cc]]))
  component_dat[[cc]][is.na(component_dat[[cc]])] <- 0
}

deterministic_weights <- list(
  manuscript_base_repaired = c(
    disease_meta = 30,
    target_network = 25,
    pathway_axis = 18,
    EV = 15,
    validation = 7,
    metformin = 5,
    comparative_experimental = 0
  ),
  manuscript_no_contextual_metformin = c(
    disease_meta = 31.58,
    target_network = 26.32,
    pathway_axis = 18.95,
    EV = 15.79,
    validation = 7.36,
    metformin = 0,
    comparative_experimental = 0
  ),
  manuscript_ev_downweighted = c(
    disease_meta = 35,
    target_network = 30,
    pathway_axis = 22,
    EV = 5,
    validation = 5,
    metformin = 3,
    comparative_experimental = 0
  ),
  manuscript_pathway_downweighted = c(
    disease_meta = 38,
    target_network = 34,
    pathway_axis = 5,
    EV = 18,
    validation = 2,
    metformin = 3,
    comparative_experimental = 0
  ),
  manuscript_target_dominant = c(
    disease_meta = 25,
    target_network = 45,
    pathway_axis = 15,
    EV = 10,
    validation = 2,
    metformin = 3,
    comparative_experimental = 0
  ),
  manuscript_EV_stress_test = c(
    disease_meta = 25,
    target_network = 25,
    pathway_axis = 15,
    EV = 30,
    validation = 2,
    metformin = 3,
    comparative_experimental = 0
  ),
  manuscript_disease_target_only = c(
    disease_meta = 45,
    target_network = 40,
    pathway_axis = 15,
    EV = 0,
    validation = 0,
    metformin = 0,
    comparative_experimental = 0
  ),
  experimental_translation_base_repaired = c(
    disease_meta = 20,
    target_network = 20,
    pathway_axis = 15,
    EV = 10,
    validation = 5,
    metformin = 5,
    comparative_experimental = 25
  ),
  experimental_translation_strict_comparative = c(
    disease_meta = 20,
    target_network = 20,
    pathway_axis = 10,
    EV = 5,
    validation = 0,
    metformin = 0,
    comparative_experimental = 45
  )
)

for (nm in names(deterministic_weights)) {
  deterministic_weights[[nm]] <- deterministic_weights[[nm]][layers]

  if (abs(sum(deterministic_weights[[nm]]) - 100) > 1e-6) {
    stop("Deterministic scenario does not sum to 100: ", nm)
  }
}

det_rows <- list()

for (nm in names(deterministic_weights)) {
  scenario_type <- ifelse(grepl("^experimental_", nm), "deterministic_experimental_translation", "deterministic_manuscript")
  det_rows[[nm]] <- build_score_rows(component_dat, nm, scenario_type, deterministic_weights[[nm]])
}

deterministic_scores <- do.call(rbind, det_rows)

n_iter <- 3000
alpha_strength <- 80

manuscript_base <- deterministic_weights$manuscript_base_repaired
translation_base <- deterministic_weights$experimental_translation_base_repaired

random_rows <- list()

manuscript_active_layers <- names(manuscript_base)[manuscript_base > 0 & names(manuscript_base) != "comparative_experimental"]
manuscript_base_prop <- manuscript_base[manuscript_active_layers] / sum(manuscript_base[manuscript_active_layers])
manuscript_alpha <- manuscript_base_prop * alpha_strength

for (i in seq_len(n_iter)) {
  w_prop <- dirichlet_sample(manuscript_alpha)
  w <- setNames(rep(0, length(layers)), layers)
  w[manuscript_active_layers] <- w_prop * 100

  random_rows[[paste0("manuscript_", i)]] <- build_score_rows(
    component_dat,
    paste0("random_manuscript_", sprintf("%04d", i)),
    "random_manuscript",
    w
  )
}

translation_active_layers <- names(translation_base)[translation_base > 0]
translation_base_prop <- translation_base[translation_active_layers] / sum(translation_base[translation_active_layers])
translation_alpha <- translation_base_prop * alpha_strength

for (i in seq_len(n_iter)) {
  w_prop <- dirichlet_sample(translation_alpha)
  w <- setNames(rep(0, length(layers)), layers)
  w[translation_active_layers] <- w_prop * 100

  random_rows[[paste0("translation_", i)]] <- build_score_rows(
    component_dat,
    paste0("random_experimental_translation_", sprintf("%04d", i)),
    "random_experimental_translation",
    w
  )
}

random_scores <- do.call(rbind, random_rows)

deterministic_scores$scenario_group <- ifelse(
  deterministic_scores$scenario_type == "deterministic_experimental_translation",
  "deterministic_experimental_translation",
  "deterministic_manuscript"
)

random_scores$scenario_group <- ifelse(
  random_scores$scenario_type == "random_experimental_translation",
  "random_experimental_translation",
  "random_manuscript"
)

all_scores <- rbind(deterministic_scores, random_scores)

sensitivity_summary <- rbind(
  component_summary_by_candidate(all_scores, "deterministic_manuscript", "deterministic manuscript scenarios"),
  component_summary_by_candidate(all_scores, "random_manuscript", "Monte Carlo manuscript-weight perturbation"),
  component_summary_by_candidate(all_scores, "deterministic_experimental_translation", "deterministic rat-translation scenarios"),
  component_summary_by_candidate(all_scores, "random_experimental_translation", "Monte Carlo rat-translation-weight perturbation")
)

manuscript_random <- all_scores[all_scores$scenario_group == "random_manuscript", , drop = FALSE]
translation_random <- all_scores[all_scores$scenario_group == "random_experimental_translation", , drop = FALSE]

top_freq <- aggregate(
  is_top_rank ~ scenario_group + mirna_mature_id,
  data = all_scores,
  FUN = mean
)

colnames(top_freq)[colnames(top_freq) == "is_top_rank"] <- "top_rank_frequency"

rank_range <- aggregate(
  rank ~ scenario_group + mirna_mature_id,
  data = all_scores,
  FUN = function(x) paste0(min(x, na.rm = TRUE), "-", max(x, na.rm = TRUE))
)

score_range <- aggregate(
  score_100 ~ scenario_group + mirna_mature_id,
  data = all_scores,
  FUN = function(x) paste0(round(min(x, na.rm = TRUE), 3), "-", round(max(x, na.rm = TRUE), 3))
)

robustness <- merge(top_freq, rank_range, by = c("scenario_group", "mirna_mature_id"), all = TRUE)
robustness <- merge(robustness, score_range, by = c("scenario_group", "mirna_mature_id"), all = TRUE)

colnames(robustness)[colnames(robustness) == "rank"] <- "rank_range"
colnames(robustness)[colnames(robustness) == "score_100"] <- "score_range"

robustness$interpretation <- ifelse(
  robustness$scenario_group %in% c("deterministic_manuscript", "random_manuscript") &
    robustness$mirna_mature_id %in% c("hsa-miR-1271-5p", "hsa-let-7e-5p") &
    robustness$top_rank_frequency > 0.95,
  "robust_co_top_human_priority",
  ifelse(
    robustness$scenario_group %in% c("deterministic_experimental_translation", "random_experimental_translation") &
      robustness$mirna_mature_id == "hsa-let-7e-5p" &
      robustness$top_rank_frequency > 0.95,
    "robust_top_experimental_translation_priority",
    ifelse(
      robustness$top_rank_frequency == 0,
      "not_top_under_this_scenario_group",
      "weight_sensitive_or_partial_top_frequency"
    )
  )
)

manuscript_top_freq <- robustness[
  robustness$scenario_group == "random_manuscript" &
    robustness$mirna_mature_id %in% c("hsa-miR-1271-5p", "hsa-let-7e-5p"),
  ,
  drop = FALSE
]

mir146_random <- robustness[
  robustness$scenario_group == "random_manuscript" &
    robustness$mirna_mature_id == "hsa-miR-146b-3p",
  ,
  drop = FALSE
]

experimental_top <- robustness[
  robustness$scenario_group == "random_experimental_translation" &
    robustness$mirna_mature_id == "hsa-let-7e-5p",
  ,
  drop = FALSE
]

human_co_top_stable <- nrow(manuscript_top_freq) == 2 &&
  all(manuscript_top_freq$top_rank_frequency > 0.95)

mir146_not_top <- nrow(mir146_random) == 1 &&
  mir146_random$top_rank_frequency == 0

experimental_top_stable <- nrow(experimental_top) == 1 &&
  experimental_top$top_rank_frequency > 0.95

status_reason <- "rank_sensitivity_supports_two_human_co_top_candidates_and_one_experimental_translation_candidate"

if (!human_co_top_stable || !mir146_not_top) {
  status <- "conditional_support_REVIEW_HUMAN_PRIORITY_RANKING"
  status_reason <- "human_priority_rank_is_weight_sensitive"
}

if (!experimental_top_stable) {
  status <- "conditional_support_REVIEW_RAT_TRANSLATION_RANKING"
  status_reason <- "experimental_translation_priority_is_weight_sensitive"
}

qc <- data.frame(
  audit_version = "v1",
  timestamp = as.character(Sys.time()),
  project_root = project_root,
  n_candidates = nrow(component_dat),
  n_deterministic_scenarios = length(deterministic_weights),
  n_random_manuscript_iterations = n_iter,
  n_random_experimental_translation_iterations = n_iter,
  human_manuscript_co_top_stable = human_co_top_stable,
  mir146b_not_top_in_random_manuscript = mir146_not_top,
  experimental_translation_let7e_top_stable = experimental_top_stable,
  status = status,
  status_reason = status_reason,
  interpretation_boundary = paste(
    "Sensitivity analysis tests score robustness only.",
    "It does not create validation evidence.",
    "Human manuscript ranking should preserve miR-1271-5p and let-7e-5p as co-top priorities if stable.",
    "Rat translation ranking should be separated from human manuscript ranking."
  ),
  stringsAsFactors = FALSE
)

det_out <- file.path(out_dir, "T2D_miRNA_priority_score_deterministic_scenarios_v1.csv")
random_out <- file.path(out_dir, "T2D_miRNA_priority_score_random_sensitivity_long_v1.csv")
summary_out <- file.path(out_dir, "T2D_miRNA_priority_score_sensitivity_analysis_v1.csv")
robustness_out <- file.path(out_dir, "T2D_miRNA_priority_rank_robustness_summary_v1.csv")
scenario_weights_out <- file.path(out_dir, "T2D_miRNA_priority_score_sensitivity_scenario_weights_v1.csv")
qc_out <- file.path(out_dir, "T2D_miRNA_priority_score_sensitivity_QC_v1.csv")

scenario_weights <- do.call(rbind, lapply(names(deterministic_weights), function(nm) {
  data.frame(
    scenario_name = nm,
    layer = names(deterministic_weights[[nm]]),
    weight_points = as.numeric(deterministic_weights[[nm]]),
    stringsAsFactors = FALSE
  )
}))

utils::write.csv(deterministic_scores, det_out, row.names = FALSE)
utils::write.csv(random_scores, random_out, row.names = FALSE)
utils::write.csv(sensitivity_summary, summary_out, row.names = FALSE)
utils::write.csv(robustness, robustness_out, row.names = FALSE)
utils::write.csv(scenario_weights, scenario_weights_out, row.names = FALSE)
utils::write.csv(qc, qc_out, row.names = FALSE)
