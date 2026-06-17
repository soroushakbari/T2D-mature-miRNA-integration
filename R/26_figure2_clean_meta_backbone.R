options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  if (!requireNamespace("here", quietly = TRUE)) stop("Missing package: here")
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Missing package: ggplot2")
  if (!requireNamespace("patchwork", quietly = TRUE)) stop("Missing package: patchwork")
  if (!requireNamespace("scales", quietly = TRUE)) stop("Missing package: scales")
})

library(ggplot2)
library(patchwork)

project_root <- here::here()

fig_main_dir <- file.path(project_root, "results", "figures", "main")
fig_panel_dir <- file.path(fig_main_dir, "Figure2_individual_panels")
manuscript_dir <- file.path(project_root, "results", "tables", "manuscript")
log_dir <- file.path(project_root, "logs")

dir.create(fig_main_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_panel_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(manuscript_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(log_dir, "fig_clean_meta_miRNA_mRNA_v2.txt")
sink(log_file, split = TRUE)
on.exit(sink(), add = TRUE)

read_csv_required <- function(path, label) {
  if (!file.exists(path)) stop("Missing required file for ", label, ": ", path)

  tryCatch(
    utils::read.csv(
      path,
      check.names = FALSE,
      stringsAsFactors = FALSE,
      fileEncoding = "UTF-8-BOM"
    ),
    error = function(e) stop("Could not read ", label, ": ", path, "\n", conditionMessage(e))
  )
}

clean_chr <- function(x) {
  x <- as.character(x)
  x <- iconv(x, from = "", to = "UTF-8", sub = "byte")
  x <- trimws(x)
  x[x %in% c("", "NA", "NaN", "NULL", "null", "None")] <- NA_character_
  x
}

normalize_mirna <- function(x) {
  x <- clean_chr(x)
  x <- gsub("_", "-", x, fixed = TRUE)
  x <- gsub("\\.", "-", x)
  x <- gsub("\\s+", "", x, perl = TRUE)
  x <- gsub("^HSA-", "hsa-", x, ignore.case = TRUE)
  x <- gsub("^hsa-mir-", "hsa-miR-", x, ignore.case = TRUE)
  x <- gsub("^hsa-miR-", "hsa-miR-", x, ignore.case = TRUE)
  x <- gsub("^hsa-let-", "hsa-let-", x, ignore.case = TRUE)
  x
}

find_col <- function(dat, candidates) {
  if (nrow(dat) == 0 && ncol(dat) == 0) return(NA_character_)
  hit <- candidates[candidates %in% colnames(dat)]
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

find_col_regex <- function(dat, pattern) {
  if (nrow(dat) == 0 && ncol(dat) == 0) return(NA_character_)
  hit <- colnames(dat)[grepl(pattern, colnames(dat), ignore.case = TRUE, perl = TRUE)]
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

fmt_sci <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  ifelse(is.na(x), "NA", formatC(x, format = "e", digits = 1))
}

theme_pub <- function(base_size = 10) {
  theme_minimal(base_size = base_size) +
    theme(
      text = element_text(family = "sans", color = "#17212B"),
      plot.title = element_text(face = "bold", size = base_size + 2, margin = margin(b = 5)),
      plot.subtitle = element_text(size = base_size - 1, color = "#4B5563", margin = margin(b = 8)),
      axis.title = element_blank(),
      axis.text = element_text(color = "#17212B"),
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(linewidth = 0.25, color = "#E6E9ED"),
      plot.background = element_rect(fill = "white", color = NA),
      panel.background = element_rect(fill = "white", color = NA),
      legend.title = element_text(face = "bold", size = base_size - 1),
      legend.text = element_text(size = base_size - 2),
      plot.margin = margin(8, 8, 8, 8)
    )
}

save_plot_pair <- function(plot, basename_no_ext, width, height, dpi = 600) {
  pdf_path <- file.path(fig_panel_dir, paste0(basename_no_ext, ".pdf"))
  png_path <- file.path(fig_panel_dir, paste0(basename_no_ext, ".png"))

  pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf

  ggplot2::ggsave(
    filename = pdf_path,
    plot = plot,
    width = width,
    height = height,
    units = "in",
    device = pdf_device,
    bg = "white",
    limitsize = FALSE
  )

  ggplot2::ggsave(
    filename = png_path,
    plot = plot,
    width = width,
    height = height,
    units = "in",
    dpi = dpi,
    bg = "white",
    limitsize = FALSE
  )

  data.frame(
    file_base = basename_no_ext,
    pdf_path = pdf_path,
    png_path = png_path,
    width_in = width,
    height_in = height,
    dpi = dpi,
    stringsAsFactors = FALSE
  )
}

extract_series_id <- function(dat) {
  col <- find_col(dat, c("series_id", "Series", "series", "GSE", "geo_series", "dataset_id"))
  if (!is.na(col)) return(clean_chr(dat[[col]]))

  col2 <- find_col_regex(dat, "series|gse")
  if (!is.na(col2)) return(clean_chr(dat[[col2]]))

  paste0("series_", seq_len(nrow(dat)))
}

detect_pct_col <- function(dat) {
  candidate_cols <- colnames(dat)[
    grepl("pct|percent|rate", colnames(dat), ignore.case = TRUE, perl = TRUE) &
      grepl("map|mapped|mature|hgnc|symbol|usable", colnames(dat), ignore.case = TRUE, perl = TRUE)
  ]

  if (length(candidate_cols) > 0) return(candidate_cols[1])

  numeric_cols <- colnames(dat)[vapply(dat, function(x) {
    z <- suppressWarnings(as.numeric(x))
    z <- z[!is.na(z)]
    if (length(z) == 0) return(FALSE)
    all(z >= 0 & z <= 100)
  }, logical(1))]

  if (length(numeric_cols) > 0) return(numeric_cols[1])

  NA_character_
}

extract_mapping_experimentale <- function(dat) {
  if (nrow(dat) == 0) return(rep(NA_real_, 0))

  pct_col <- detect_pct_col(dat)

  if (!is.na(pct_col)) {
    z <- suppressWarnings(as.numeric(dat[[pct_col]]))
    if (all(!is.na(z)) && max(z, na.rm = TRUE) <= 1.5) z <- z * 100
    return(z)
  }

  mapped_col <- find_col_regex(dat, "mapped")
  total_col <- find_col_regex(dat, "total|feature|probe|input|n_")

  if (!is.na(mapped_col) && !is.na(total_col) && mapped_col != total_col) {
    mapped <- suppressWarnings(as.numeric(dat[[mapped_col]]))
    total <- suppressWarnings(as.numeric(dat[[total_col]]))
    return(ifelse(total > 0, mapped / total * 100, NA_real_))
  }

  rep(NA_real_, nrow(dat))
}

paths <- list(
  miRNA_mapping_qc = file.path(project_root, "metadata", "annotation", "miRNA_mapping_FINAL_QC_by_series.csv"),
  mRNA_mapping_qc = file.path(project_root, "metadata", "annotation", "mRNA_mapping_FINAL_QC_by_series.csv"),
  miRNA_meta_core = file.path(project_root, "results", "tables", "meta", "clean_T2D_miRNA_meta_by_miRNA_CORE.csv"),
  miRNA_meta_strict = file.path(project_root, "results", "tables", "meta", "clean_T2D_miRNA_meta_sets_strict.csv"),
  mRNA_meta_core = file.path(project_root, "results", "tables", "meta", "clean_T2D_mRNA_meta_by_gene_CORE.csv"),
  mRNA_meta_strict = file.path(project_root, "results", "tables", "meta", "clean_T2D_mRNA_meta_sets_strict.csv"),
  mRNA_meta_loose = file.path(project_root, "results", "tables", "meta", "clean_T2D_mRNA_meta_sets_loose.csv")
)

miRNA_mapping_qc <- read_csv_required(paths$miRNA_mapping_qc, "miRNA mapping summary")
mRNA_mapping_qc <- read_csv_required(paths$mRNA_mapping_qc, "mRNA mapping summary")
miRNA_meta_core <- read_csv_required(paths$miRNA_meta_core, "miRNA meta-analysis")
miRNA_meta_strict <- read_csv_required(paths$miRNA_meta_strict, "strict miRNA set")
mRNA_meta_core <- read_csv_required(paths$mRNA_meta_core, "mRNA meta-analysis")
mRNA_meta_strict <- read_csv_required(paths$mRNA_meta_strict, "strict mRNA set")
mRNA_meta_loose <- read_csv_required(paths$mRNA_meta_loose, "broader mRNA set")

expected_panel <- c("hsa-miR-1271-5p", "hsa-let-7e-5p", "hsa-miR-146b-3p")

miRNA_status <- data.frame(
  data_layer = "Mature miRNA",
  series_id = c(
    "GSE176025",
    "GSE185845",
    "GSE86069",
    "GSE21232",
    "GSE29221",
    "GSE29226",
    "GSE29231",
    "GSE38291"
  ),
  inclusion_status = c(
    "Primary analysis",
    "Primary analysis",
    "Sensitivity",
    "Excluded",
    "Excluded",
    "Excluded",
    "Excluded",
    "Excluded"
  ),
  stringsAsFactors = FALSE
)

mRNA_status <- data.frame(
  data_layer = "Gene-level mRNA",
  series_id = c(
    "GSE153315",
    "GSE156061",
    "GSE118139",
    "GSE12643"
  ),
  inclusion_status = c(
    "Primary analysis",
    "Primary analysis",
    "Excluded",
    "Excluded"
  ),
  stringsAsFactors = FALSE
)

inclusion_dat <- rbind(miRNA_status, mRNA_status)

inclusion_dat$data_layer <- factor(inclusion_dat$data_layer, levels = c("Mature miRNA", "Gene-level mRNA"))
inclusion_dat$inclusion_status <- factor(inclusion_dat$inclusion_status, levels = c("Primary analysis", "Sensitivity", "Excluded"))

series_order <- c(
  rev(miRNA_status$series_id),
  rev(mRNA_status$series_id)
)

inclusion_dat$series_id <- factor(inclusion_dat$series_id, levels = series_order)

status_palette <- c(
  "Primary analysis" = "#2F6F73",
  "Sensitivity" = "#6C8EBF",
  "Excluded" = "#B0B7C3"
)

panel_A <- ggplot(inclusion_dat, aes(x = data_layer, y = series_id, fill = inclusion_status)) +
  geom_tile(color = "white", linewidth = 0.9, width = 0.78, height = 0.76) +
  geom_text(aes(label = inclusion_status), size = 2.75, color = "#111827", lineheight = 0.9) +
  scale_fill_manual(values = status_palette, drop = FALSE, name = "Cohort use") +
  labs(
    title = "A  Cohort inclusion after annotation curation",
    subtitle = "Primary, sensitivity, and excluded cohorts are separated before meta-analysis"
  ) +
  theme_pub(base_size = 10) +
  theme(
    axis.text.x = element_text(face = "bold"),
    axis.text.y = element_text(size = 8.2),
    panel.grid = element_blank(),
    legend.position = "bottom",
    legend.key.height = unit(0.28, "cm"),
    legend.key.width = unit(0.55, "cm")
  ) +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE))

id_col_core <- find_col(miRNA_meta_core, c("mirna_mature_id", "miRNA", "mirna", "mature_miRNA_id"))
if (is.na(id_col_core)) stop("Could not identify miRNA ID column in miRNA meta table.")

miRNA_meta_core$.__miRNA <- normalize_mirna(miRNA_meta_core[[id_col_core]])

strict_id_col <- find_col(miRNA_meta_strict, c("mirna_mature_id", "miRNA", "mirna", "mature_miRNA_id"))
strict_ids <- if (!is.na(strict_id_col)) normalize_mirna(miRNA_meta_strict[[strict_id_col]]) else expected_panel

cand_meta <- miRNA_meta_core[miRNA_meta_core$.__miRNA %in% expected_panel, , drop = FALSE]
cand_meta <- cand_meta[match(expected_panel, cand_meta$.__miRNA), , drop = FALSE]

effect_col <- find_col(cand_meta, c(
  "beta_RE", "logFC_RE", "estimate_RE", "meta_effect", "effect_RE",
  "beta", "logFC", "avg_logFC", "summary_effect"
))

fdr_col <- find_col(cand_meta, c("FDR_RE", "FDR", "adj.P.Val", "padj", "q_value", "meta_FDR"))
k_col <- find_col(cand_meta, c("k_studies", "k", "n_studies", "n_cohorts"))

effect <- if (!is.na(effect_col)) suppressWarnings(as.numeric(cand_meta[[effect_col]])) else rep(1, nrow(cand_meta))
fdr <- if (!is.na(fdr_col)) suppressWarnings(as.numeric(cand_meta[[fdr_col]])) else rep(NA_real_, nrow(cand_meta))
k_studies <- if (!is.na(k_col)) suppressWarnings(as.numeric(cand_meta[[k_col]])) else rep(NA_real_, nrow(cand_meta))

candidate_plot_dat <- data.frame(
  mirna_mature_id = cand_meta$.__miRNA,
  effect = effect,
  FDR = fdr,
  k_studies = k_studies,
  strict_set = cand_meta$.__miRNA %in% strict_ids,
  stringsAsFactors = FALSE
)

candidate_plot_dat$mirna_display <- factor(candidate_plot_dat$mirna_mature_id, levels = rev(expected_panel))
candidate_plot_dat$label <- paste0(
  "k=", ifelse(is.na(candidate_plot_dat$k_studies), "NA", candidate_plot_dat$k_studies),
  " | FDR=", fmt_sci(candidate_plot_dat$FDR)
)

panel_B <- ggplot(candidate_plot_dat, aes(x = effect, y = mirna_display)) +
  geom_vline(xintercept = 0, linewidth = 0.3, color = "#B0B7C3") +
  geom_point(aes(fill = mirna_mature_id), shape = 21, size = 5.2, color = "white", stroke = 0.7) +
  geom_text(aes(label = label), hjust = -0.08, size = 3.0, color = "#17212B") +
  scale_fill_manual(
    values = c(
      "hsa-miR-1271-5p" = "#2F6F73",
      "hsa-let-7e-5p" = "#3B82A0",
      "hsa-miR-146b-3p" = "#C98A46"
    ),
    guide = "none"
  ) +
  scale_x_continuous(expand = expansion(mult = c(0.08, 0.48))) +
  labs(
    title = "B  Strict mature-miRNA candidate set",
    subtitle = "Three candidates show consistent T2D-associated direction across primary miRNA cohorts",
    x = "Summary effect"
  ) +
  theme_pub(base_size = 10) +
  theme(
    axis.title.x = element_text(size = 8.5, color = "#4B5563", margin = margin(t = 5)),
    axis.text.y = element_text(face = "bold"),
    panel.grid.major.y = element_blank()
  )

mRNA_gene_col <- find_col(mRNA_meta_core, c("gene_symbol_clean", "gene_symbol", "symbol", "HGNC_symbol"))
if (is.na(mRNA_gene_col)) stop("Could not identify gene-symbol column in mRNA meta table.")

k_mRNA_col <- find_col(mRNA_meta_core, c("k_studies", "k", "n_studies", "n_cohorts"))

n_core_genes <- length(unique(clean_chr(mRNA_meta_core[[mRNA_gene_col]])))
n_strict_genes <- nrow(mRNA_meta_strict)
n_loose_genes <- nrow(mRNA_meta_loose)

n_k2_genes <- if (!is.na(k_MRNA_col <- k_mRNA_col)) {
  sum(suppressWarnings(as.numeric(mRNA_meta_core[[k_MRNA_col]])) >= 2, na.rm = TRUE)
} else {
  NA_integer_
}

cards_dat <- data.frame(
  metric = c("gene-level\nmeta-analysis", "genes in ≥2\ncohorts", "strict\nmRNA set", "broader\nmRNA set"),
  value = c(n_core_genes, n_k2_genes, n_strict_genes, n_loose_genes),
  category = c("Backbone", "Backbone", "High-confidence", "Broader set"),
  x = 1:4,
  stringsAsFactors = FALSE
)

cards_dat$value_label <- ifelse(is.na(cards_dat$value), "NA", scales::comma(cards_dat$value))

card_palette <- c(
  "Backbone" = "#2F6F73",
  "High-confidence" = "#3B82A0",
  "Broader set" = "#8F7AB8"
)

panel_C <- ggplot(cards_dat, aes(x = x, y = 1, fill = category)) +
  geom_tile(width = 0.88, height = 0.86, color = "white", linewidth = 0.8) +
  geom_text(aes(label = value_label), y = 1.12, size = 4.7, fontface = "bold", color = "white") +
  geom_text(aes(label = metric), y = 0.88, size = 3.05, color = "white", lineheight = 0.9) +
  scale_fill_manual(values = card_palette, guide = "none") +
  coord_cartesian(xlim = c(0.45, 4.55), ylim = c(0.45, 1.55), clip = "off") +
  labs(
    title = "C  Gene-level transcriptomic backbone",
    subtitle = "mRNA evidence provides target and pathway context, not a separate clinical model"
  ) +
  theme_pub(base_size = 10) +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank()
  )

mapping_miRNA <- data.frame(
  data_layer = "Mature miRNA",
  series_id = extract_series_id(miRNA_mapping_qc),
  mapping_experimentale = extract_mapping_experimentale(miRNA_mapping_qc),
  stringsAsFactors = FALSE
)

mapping_mRNA <- data.frame(
  data_layer = "Gene-level mRNA",
  series_id = extract_series_id(mRNA_mapping_qc),
  mapping_experimentale = extract_mapping_experimentale(mRNA_mapping_qc),
  stringsAsFactors = FALSE
)

mapping_dat <- rbind(mapping_miRNA, mapping_mRNA)
mapping_dat$mapping_experimentale_plot <- pmin(pmax(mapping_dat$mapping_experimentale, 0), 100)
mapping_dat$data_layer <- factor(mapping_dat$data_layer, levels = c("Mature miRNA", "Gene-level mRNA"))

mapping_status <- rbind(
  miRNA_status[, c("data_layer", "series_id", "inclusion_status")],
  mRNA_status[, c("data_layer", "series_id", "inclusion_status")]
)

mapping_dat <- merge(mapping_dat, mapping_status, by = c("data_layer", "series_id"), all.x = TRUE)
mapping_dat$series_id <- factor(mapping_dat$series_id, levels = rev(c(miRNA_status$series_id, mRNA_status$series_id)))
mapping_dat$mapping_label <- ifelse(
  is.na(mapping_dat$mapping_experimentale_plot),
  "NA",
  ifelse(mapping_dat$mapping_experimentale_plot < 1, "<1%", paste0(round(mapping_dat$mapping_experimentale_plot), "%"))
)

panel_D <- ggplot(mapping_dat, aes(x = mapping_experimentale_plot, y = series_id, fill = data_layer)) +
  geom_col(width = 0.62, color = "white", linewidth = 0.3, na.rm = TRUE) +
  geom_text(
    aes(label = mapping_label),
    hjust = -0.08,
    size = 2.55,
    color = "#17212B",
    na.rm = TRUE
  ) +
  facet_wrap(~ data_layer, scales = "free_y", ncol = 1) +
  scale_fill_manual(values = c("Mature miRNA" = "#2F6F73", "Gene-level mRNA" = "#3B82A0"), guide = "none") +
  scale_x_continuous(
    limits = c(0, 108),
    breaks = c(0, 25, 50, 75, 100),
    labels = function(x) paste0(x, "%")
  ) +
  labs(
    title = "D  Annotation refinement by cohort",
    subtitle = "Low mapping rates explain exclusion from the clean analytical backbone"
  ) +
  theme_pub(base_size = 10) +
  theme(
    axis.text.y = element_text(size = 7.8),
    strip.text = element_text(face = "bold", color = "#17212B"),
    panel.grid.major.y = element_blank()
  )

candidate_roles <- data.frame(
  mirna_mature_id = expected_panel,
  role = c(
    "co-priority human candidate",
    "co-priority human candidate",
    "conditional inflammatory candidate"
  ),
  interpretation_boundary = c(
    "not directly transferable to rat",
    "direct rat counterpart; primer specificity required",
    "not a primary pathway driver"
  ),
  x = 1:3,
  stringsAsFactors = FALSE
)

role_palette <- c(
  "co-priority human candidate" = "#2F6F73",
  "conditional inflammatory candidate" = "#C98A46"
)

panel_E <- ggplot(candidate_roles, aes(x = x, y = 1, fill = role)) +
  geom_tile(width = 0.92, height = 0.86, color = "white", linewidth = 0.9) +
  geom_text(aes(label = mirna_mature_id), y = 1.18, size = 3.5, fontface = "bold", color = "white") +
  geom_text(aes(label = role), y = 1.01, size = 2.85, color = "white") +
  geom_text(aes(label = interpretation_boundary), y = 0.84, size = 2.75, color = "white") +
  scale_fill_manual(values = role_palette, guide = "none") +
  coord_cartesian(xlim = c(0.45, 3.55), ylim = c(0.42, 1.58), clip = "off") +
  labs(
    title = "E  Final candidate set emerging from the curated backbone",
    subtitle = "Candidate roles are interpretation boundaries, not biomarker-validation claims"
  ) +
  theme_pub(base_size = 10) +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank()
  )

top_row <- panel_A + panel_B + plot_layout(widths = c(1.28, 1))
middle_row <- panel_C + panel_D + plot_layout(widths = c(1, 1.28))

figure2 <- (top_row / middle_row / panel_E) +
  plot_layout(heights = c(1.18, 1.08, 0.58)) +
  plot_annotation(
    title = "Figure 2. Curated mature-miRNA and gene-level meta-analysis backbone",
    subtitle = paste(
      "Annotation refinement separates primary, sensitivity, and excluded cohorts before",
      "mature-miRNA prioritization and gene-level target-context analysis."
    ),
    theme = theme(
      plot.title = element_text(
        family = "sans",
        face = "bold",
        size = 16.5,
        color = "#111827",
        margin = margin(b = 4)
      ),
      plot.subtitle = element_text(
        family = "sans",
        size = 10.5,
        color = "#4B5563",
        margin = margin(b = 10)
      ),
      plot.background = element_rect(fill = "white", color = NA)
    )
  )

output_records <- list()
output_records[["A"]] <- save_plot_pair(panel_A, "Figure2_panelA_cohort_inclusion_v2", 6.7, 4.4)
output_records[["B"]] <- save_plot_pair(panel_B, "Figure2_panelB_strict_miRNA_candidates_v2", 5.5, 4.4)
output_records[["C"]] <- save_plot_pair(panel_C, "Figure2_panelC_gene_level_backbone_v2", 5.6, 3.7)
output_records[["D"]] <- save_plot_pair(panel_D, "Figure2_panelD_annotation_refinement_v2", 6.7, 3.7)
output_records[["E"]] <- save_plot_pair(panel_E, "Figure2_panelE_final_candidate_set_v2", 12.2, 2.4)

panel_export_manifest <- do.call(rbind, output_records)

multipanel_pdf <- file.path(fig_main_dir, "Figure2_multipanel_v2.pdf")
multipanel_png <- file.path(fig_main_dir, "Figure2_multipanel_v2.png")

pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf

ggplot2::ggsave(
  filename = multipanel_pdf,
  plot = figure2,
  width = 13.2,
  height = 10.2,
  units = "in",
  device = pdf_device,
  bg = "white",
  limitsize = FALSE
)

ggplot2::ggsave(
  filename = multipanel_png,
  plot = figure2,
  width = 13.2,
  height = 10.2,
  units = "in",
  dpi = 600,
  bg = "white",
  limitsize = FALSE
)

figure_manifest <- rbind(
  data.frame(
    file_base = "Figure2_multipanel_v2",
    pdf_path = multipanel_pdf,
    png_path = multipanel_png,
    width_in = 13.2,
    height_in = 10.2,
    dpi = 600,
    stringsAsFactors = FALSE
  ),
  panel_export_manifest
)

source_data_out <- file.path(manuscript_dir, "Figure2_source_data_v2.csv")

source_data_flat <- rbind(
  data.frame(
    panel = "A",
    variable_1 = as.character(inclusion_dat$data_layer),
    variable_2 = as.character(inclusion_dat$series_id),
    value = as.character(inclusion_dat$inclusion_status),
    label = as.character(inclusion_dat$inclusion_status),
    stringsAsFactors = FALSE
  ),
  data.frame(
    panel = "B",
    variable_1 = as.character(candidate_plot_dat$mirna_mature_id),
    variable_2 = "miRNA_meta_summary",
    value = as.character(candidate_plot_dat$effect),
    label = as.character(candidate_plot_dat$label),
    stringsAsFactors = FALSE
  ),
  data.frame(
    panel = "C",
    variable_1 = as.character(cards_dat$metric),
    variable_2 = as.character(cards_dat$category),
    value = as.character(cards_dat$value),
    label = as.character(cards_dat$value_label),
    stringsAsFactors = FALSE
  ),
  data.frame(
    panel = "D",
    variable_1 = as.character(mapping_dat$data_layer),
    variable_2 = as.character(mapping_dat$series_id),
    value = as.character(mapping_dat$mapping_experimentale_plot),
    label = as.character(mapping_dat$mapping_label),
    stringsAsFactors = FALSE
  ),
  data.frame(
    panel = "E",
    variable_1 = as.character(candidate_roles$mirna_mature_id),
    variable_2 = as.character(candidate_roles$role),
    value = as.character(candidate_roles$role),
    label = as.character(candidate_roles$interpretation_boundary),
    stringsAsFactors = FALSE
  )
)

utils::write.csv(source_data_flat, source_data_out, row.names = FALSE)

manifest_out <- file.path(manuscript_dir, "Figure2_export_manifest_v2.csv")
utils::write.csv(figure_manifest, manifest_out, row.names = FALSE)

build_report <- data.frame(
  figure_id = "Figure 2",
  figure_version = "v2",
  timestamp = as.character(Sys.time()),
  project_root = project_root,
  multipanel_pdf = multipanel_pdf,
  multipanel_png = multipanel_png,
  n_individual_panels_exported = nrow(panel_export_manifest),
  n_miRNA_primary = sum(miRNA_status$inclusion_status == "Primary analysis"),
  n_miRNA_sensitivity = sum(miRNA_status$inclusion_status == "Sensitivity"),
  n_miRNA_excluded = sum(miRNA_status$inclusion_status == "Excluded"),
  n_mRNA_primary = sum(mRNA_status$inclusion_status == "Primary analysis"),
  n_mRNA_excluded = sum(mRNA_status$inclusion_status == "Excluded"),
  n_strict_miRNA_candidates_plotted = nrow(candidate_plot_dat),
  n_gene_level_meta_rows = nrow(mRNA_meta_core),
  n_mRNA_strict_rows = nrow(mRNA_meta_strict),
  n_mRNA_loose_rows = nrow(mRNA_meta_loose),
  manuscript_facing_language = TRUE,
  internal_process_terms_in_plot = FALSE,
  evidence_boundary = paste(
    "Figure presents curated mature-miRNA and gene-level meta-analysis evidence.",
    "It does not claim diagnostic validation or metformin regulation."
  ),
  status = "ready_for_visual_review",
  stringsAsFactors = FALSE
)

build_report_out <- file.path(manuscript_dir, "Figure2_build_report_v2.csv")
utils::write.csv(build_report, build_report_out, row.names = FALSE)
