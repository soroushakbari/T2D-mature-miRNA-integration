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

pathway_dir <- file.path(project_root, "results", "tables", "pathway")
integration_dir <- file.path(project_root, "results", "tables", "integration")
manuscript_dir <- file.path(project_root, "results", "tables", "manuscript")
fig_main_dir <- file.path(project_root, "results", "figures", "main")
fig_panel_dir <- file.path(fig_main_dir, "Figure4_individual_panels")
log_dir <- file.path(project_root, "logs")

dir.create(fig_main_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_panel_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(manuscript_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(log_dir, "fig_pathway_axis_matrix_v2.txt")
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

read_csv_optional <- function(path) {
  if (!file.exists(path)) return(data.frame())

  tryCatch(
    utils::read.csv(
      path,
      check.names = FALSE,
      stringsAsFactors = FALSE,
      fileEncoding = "UTF-8-BOM"
    ),
    error = function(e) data.frame()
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

wrap_label <- function(x, width = 42) {
  x <- clean_chr(x)
  vapply(
    x,
    function(z) {
      if (is.na(z)) return(NA_character_)
      paste(strwrap(z, width = width), collapse = "\n")
    },
    character(1)
  )
}

as_num <- function(x) {
  suppressWarnings(as.numeric(x))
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

target_set_to_mirna <- function(x) {
  z <- clean_chr(x)
  z_low <- tolower(z)

  out <- rep(NA_character_, length(z_low))
  out[grepl("let.*7e|let_7e|let-7e", z_low)] <- "hsa-let-7e-5p"
  out[grepl("1271", z_low)] <- "hsa-miR-1271-5p"
  out[grepl("146b", z_low)] <- "hsa-miR-146b-3p"

  out
}

prettify_term <- function(x) {
  x <- clean_chr(x)
  x <- gsub("^HALLMARK_", "", x)
  x <- gsub("_", " ", x)
  x <- gsub("TNFA", "TNFα", x)
  x <- gsub("NFKB", "NF-κB", x)
  x <- gsub("TGF BETA", "TGF-β", x)
  x <- gsub("UV RESPONSE UP", "UV/stress response", x)
  x <- gsub("HEME METABOLISM", "heme/metabolic programme", x)
  x <- gsub("TNFα SIGNALING VIA NF-κB", "TNFα/NF-κB signalling", x)
  x <- gsub("small GTPase-mediated signal transduction", "small GTPase signalling", x)
  x <- gsub("Downregulation of SMAD2/3:SMAD4 transcriptional activity", "SMAD2/3–SMAD4 transcriptional regulation", x)
  x <- gsub("Regulation of gene expression in late stage \\(branching morphogenesis\\) pancreatic bud precursor cells", "pancreatic bud / endocrine development", x)
  x <- gsub("vascular associated smooth muscle contraction", "vascular smooth-muscle contraction", x)
  x
}

axis_short_map <- c(
  "Inflammatory / innate immune signalling" = "inflammatory / innate immune",
  "Insulin / glucose / metabolic signalling" = "insulin / metabolic",
  "AMPK / energy stress / autophagy" = "energy stress / autophagy",
  "Beta-cell / endocrine / secretion stress" = "beta-cell / endocrine stress",
  "Vascular / endothelial / renal-microvascular stress" = "vascular / endothelial stress",
  "Small GTPase / cytoskeletal signalling" = "small GTPase / cytoskeletal",
  "Growth-factor / MAPK / stress-response signalling" = "growth-factor / MAPK stress",
  "RNA / protein turnover / post-transcriptional control" = "RNA / protein turnover",
  "Adipogenesis / lipid metabolism" = "adipogenesis / lipid metabolism",
  "Other contextual pathway" = "contextual pathway"
)

axes_summary_path <- file.path(pathway_dir, "clean_T2D_core_axes_summary_v1.csv")
tagged_terms_path <- file.path(pathway_dir, "clean_T2D_core_pathways_q_le_0.1_tagged_v1.csv")
tier_path <- file.path(integration_dir, "T2D_final_miRNA_tier_assignment_v1.csv")

axes_summary <- read_csv_required(axes_summary_path, "biological-axis summary")
tagged_terms <- read_csv_optional(tagged_terms_path)
tier_assignment <- read_csv_optional(tier_path)

target_set_col <- find_col(axes_summary, c("target_set", "candidate", "target_group", "comparison_group"))
context_col <- find_col(axes_summary, c("candidate_context", "context", "analysis_context"))
axis_id_col <- find_col(axes_summary, c("axis_id", "axis", "axis_name"))
axis_label_col <- find_col(axes_summary, c("axis_label", "axis_name", "axis"))
n_terms_col <- find_col(axes_summary, c("n_terms_q_le_0.10_axis", "n_terms_q_le_0_10_axis", "n_terms", "n_supported_terms"))
best_p_col <- find_col(axes_summary, c("best_p_adjust_axis", "best_p.adjust_axis", "best_padj_axis", "best_q_axis", "p.adjust"))
best_term_col <- find_col(axes_summary, c("best_term_axis", "best_term", "Description"))
top_terms_col <- find_col(axes_summary, c("top_terms_q_le_0.10", "top_terms_q_le_0_10", "top_terms", "terms"))

if (is.na(target_set_col)) stop("Biological-axis summary is missing target-set/candidate column.")
if (is.na(axis_id_col) && is.na(axis_label_col)) stop("Biological-axis summary is missing axis identifiers.")
if (is.na(axis_label_col)) axis_label_col <- axis_id_col
if (is.na(axis_id_col)) axis_id_col <- axis_label_col

axes_summary$.__target_set <- clean_chr(axes_summary[[target_set_col]])
axes_summary$.__context <- if (!is.na(context_col)) clean_chr(axes_summary[[context_col]]) else axes_summary$.__target_set
axes_summary$.__miRNA <- target_set_to_mirna(paste(axes_summary$.__target_set, axes_summary$.__context))
axes_summary$.__axis_id <- clean_chr(axes_summary[[axis_id_col]])
axes_summary$.__axis_label <- clean_chr(axes_summary[[axis_label_col]])
axes_summary$.__n_terms <- if (!is.na(n_terms_col)) as_num(axes_summary[[n_terms_col]]) else 1
axes_summary$.__best_p <- if (!is.na(best_p_col)) as_num(axes_summary[[best_p_col]]) else NA_real_
axes_summary$.__best_term <- if (!is.na(best_term_col)) clean_chr(axes_summary[[best_term_col]]) else axes_summary$.__axis_label
axes_summary$.__top_terms <- if (!is.na(top_terms_col)) clean_chr(axes_summary[[top_terms_col]]) else axes_summary$.__best_term

candidate_axes <- axes_summary[
  axes_summary$.__miRNA %in% c("hsa-let-7e-5p", "hsa-miR-1271-5p"),
  ,
  drop = FALSE
]

if (nrow(candidate_axes) == 0) {
  stop("No candidate-specific biological-axis rows found for let-7e-5p or miR-1271-5p.")
}

axis_order_default <- c(
  "Inflammatory / innate immune signalling",
  "Insulin / glucose / metabolic signalling",
  "AMPK / energy stress / autophagy",
  "Beta-cell / endocrine / secretion stress",
  "Vascular / endothelial / renal-microvascular stress",
  "Small GTPase / cytoskeletal signalling",
  "Growth-factor / MAPK / stress-response signalling",
  "RNA / protein turnover / post-transcriptional control",
  "Adipogenesis / lipid metabolism",
  "Other contextual pathway"
)

present_axes <- unique(candidate_axes$.__axis_label)
axis_order <- axis_order_default[axis_order_default %in% present_axes]
axis_order <- c(axis_order, setdiff(present_axes, axis_order))

grid <- expand.grid(
  mirna_mature_id = c("hsa-miR-1271-5p", "hsa-let-7e-5p", "hsa-miR-146b-3p"),
  axis_label = axis_order,
  stringsAsFactors = FALSE
)

axis_key <- candidate_axes[, c(".__miRNA", ".__axis_label", ".__n_terms", ".__best_p", ".__best_term", ".__top_terms"), drop = FALSE]
colnames(axis_key) <- c("mirna_mature_id", "axis_label", "n_terms", "best_p_adjust", "best_term", "top_terms")

axis_key <- axis_key[order(axis_key$mirna_mature_id, axis_key$axis_label, axis_key$best_p_adjust), , drop = FALSE]
axis_key <- axis_key[!duplicated(axis_key[, c("mirna_mature_id", "axis_label")]), , drop = FALSE]

axis_matrix <- merge(grid, axis_key, by = c("mirna_mature_id", "axis_label"), all.x = TRUE)

axis_matrix$n_terms[is.na(axis_matrix$n_terms)] <- 0
axis_matrix$axis_score <- -log10(pmax(as_num(axis_matrix$best_p_adjust), 1e-300))
axis_matrix$axis_score[!is.finite(axis_matrix$axis_score)] <- 0
axis_matrix$axis_score_capped <- pmin(axis_matrix$axis_score, 20)

axis_matrix$support_class <- ifelse(
  axis_matrix$mirna_mature_id == "hsa-miR-146b-3p",
  "not assigned",
  ifelse(axis_matrix$n_terms > 0, "supported", "not detected")
)

mid_axis <- axis_order[ceiling(length(axis_order) / 2)]

axis_matrix$label <- ""
axis_matrix$label[axis_matrix$support_class == "supported"] <- as.character(axis_matrix$n_terms[axis_matrix$support_class == "supported"])
axis_matrix$label[
  axis_matrix$mirna_mature_id == "hsa-miR-146b-3p" &
    axis_matrix$axis_label == mid_axis
] <- "limited\ntarget\nbreadth"

axis_matrix$mirna_display <- factor(
  axis_matrix$mirna_mature_id,
  levels = c("hsa-miR-1271-5p", "hsa-let-7e-5p", "hsa-miR-146b-3p")
)

axis_matrix$axis_display <- factor(axis_matrix$axis_label, levels = rev(axis_order))

panel_A <- ggplot(axis_matrix, aes(x = mirna_display, y = axis_display)) +
  geom_tile(
    data = axis_matrix[axis_matrix$mirna_mature_id == "hsa-miR-146b-3p", , drop = FALSE],
    width = 0.72,
    height = 0.74,
    fill = "#F3F4F6",
    color = "white",
    linewidth = 0.55
  ) +
  geom_point(
    data = axis_matrix[axis_matrix$support_class == "not detected", , drop = FALSE],
    size = 3.0,
    shape = 21,
    fill = "#F8FAFC",
    color = "#D1D5DB",
    stroke = 0.38
  ) +
  geom_point(
    data = axis_matrix[axis_matrix$support_class == "supported", , drop = FALSE],
    aes(size = pmax(n_terms, 1), fill = axis_score_capped),
    shape = 21,
    color = "white",
    stroke = 0.45
  ) +
  geom_text(aes(label = label), size = 2.45, color = "#111827", lineheight = 0.85) +
  scale_size_continuous(range = c(3.0, 8.4), guide = "none") +
  scale_fill_gradientn(
    colors = c("#D7E8EA", "#77AEB5", "#2F6F73"),
    limits = c(0, 20),
    name = "Evidence\nstrength"
  ) +
  labs(
    title = "A  Candidate-level biological-axis profile",
    subtitle = "Primary candidate axes are shown separately; miR-146b-3p is retained without independent axis assignment"
  ) +
  theme_pub(base_size = 10) +
  theme(
    axis.text.x = element_text(face = "bold", angle = 25, hjust = 1),
    axis.text.y = element_text(size = 8.1),
    panel.grid.major = element_line(linewidth = 0.25, color = "#E5E7EB"),
    legend.position = "right"
  )

term_rows <- candidate_axes[
  candidate_axes$.__miRNA %in% c("hsa-miR-1271-5p", "hsa-let-7e-5p"),
  ,
  drop = FALSE
]

term_rows$pretty_term <- prettify_term(term_rows$.__best_term)
term_rows <- term_rows[
  !grepl("physiological factors", term_rows$pretty_term, ignore.case = TRUE),
  ,
  drop = FALSE
]

if (nrow(term_rows) == 0) {
  term_rows <- candidate_axes[
    candidate_axes$.__miRNA %in% c("hsa-miR-1271-5p", "hsa-let-7e-5p"),
    ,
    drop = FALSE
  ]
  term_rows$pretty_term <- prettify_term(term_rows$.__best_term)
}

term_rows$term_score <- -log10(pmax(as_num(term_rows$.__best_p), 1e-300))
term_rows$term_score[!is.finite(term_rows$term_score)] <- 0
term_rows$term_score_capped <- pmin(term_rows$term_score, 20)
term_rows$display_term <- wrap_label(term_rows$pretty_term, width = 36)

term_rows <- term_rows[order(term_rows$.__miRNA, -term_rows$term_score, term_rows$.__axis_label), , drop = FALSE]

term_rows_top <- do.call(rbind, lapply(split(term_rows, term_rows$.__miRNA), function(x) {
  head(x, 5)
}))

term_rows_top$display_term <- factor(term_rows_top$display_term, levels = rev(unique(term_rows_top$display_term)))
term_rows_top$mirna_display <- factor(
  term_rows_top$.__miRNA,
  levels = c("hsa-miR-1271-5p", "hsa-let-7e-5p")
)

candidate_palette <- c(
  "hsa-miR-1271-5p" = "#2F6F73",
  "hsa-let-7e-5p" = "#3B82A0",
  "hsa-miR-146b-3p" = "#C98A46"
)

panel_B <- ggplot(term_rows_top, aes(x = term_score_capped, y = display_term, fill = .__miRNA)) +
  geom_col(width = 0.62, color = "white", linewidth = 0.25) +
  facet_wrap(~ mirna_display, scales = "free_y", ncol = 1) +
  scale_fill_manual(values = candidate_palette, guide = "none") +
  scale_x_continuous(
    breaks = c(0, 5, 10, 15, 20),
    limits = c(0, max(20, max(term_rows_top$term_score_capped, na.rm = TRUE) + 1)),
    expand = expansion(mult = c(0, 0.04))
  ) +
  labs(
    title = "B  Representative enriched biological terms",
    subtitle = "Terms are displayed with manuscript-facing labels for the two primary candidates"
  ) +
  theme_pub(base_size = 10) +
  theme(
    axis.text.y = element_text(size = 7.8),
    strip.text = element_text(face = "bold", color = "#17212B"),
    panel.grid.major.y = element_blank()
  )

short_axis <- function(x) {
  z <- axis_short_map[x]
  z[is.na(z)] <- x[is.na(z)]
  clean_chr(z)
}

summarize_axes <- function(miR) {
  sub <- candidate_axes[candidate_axes$.__miRNA == miR, , drop = FALSE]
  sub <- sub[!grepl("Other contextual pathway", sub$.__axis_label, ignore.case = TRUE), , drop = FALSE]

  if (nrow(sub) == 0) return("limited target breadth; no independent axis assignment")

  top_axes <- sub[order(-sub$.__n_terms, sub$.__best_p), , drop = FALSE]
  axes <- short_axis(head(top_axes$.__axis_label, 4))
  paste(axes, collapse = "; ")
}

candidate_summary <- data.frame(
  mirna_mature_id = c("hsa-miR-1271-5p", "hsa-let-7e-5p", "hsa-miR-146b-3p"),
  role = c(
    "primary candidate",
    "primary candidate",
    "conditional candidate"
  ),
  biological_context = c(
    summarize_axes("hsa-miR-1271-5p"),
    summarize_axes("hsa-let-7e-5p"),
    "limited target breadth; no independent axis assignment"
  ),
  stringsAsFactors = FALSE
)

candidate_summary$context_wrapped <- wrap_label(candidate_summary$biological_context, width = 54)
candidate_summary$y <- rev(seq_len(nrow(candidate_summary)))

panel_C <- ggplot(candidate_summary, aes(y = y)) +
  geom_tile(
    aes(x = 0.5),
    width = 0.98,
    height = 0.82,
    fill = "#F8FAFC",
    color = "#E5E7EB",
    linewidth = 0.75
  ) +
  geom_tile(
    aes(x = 0.018, fill = mirna_mature_id),
    width = 0.028,
    height = 0.82,
    color = NA
  ) +
  geom_text(
    aes(x = 0.055, label = mirna_mature_id),
    hjust = 0,
    size = 3.25,
    fontface = "bold",
    color = "#111827"
  ) +
  geom_text(
    aes(x = 0.305, label = role),
    hjust = 0,
    size = 2.95,
    color = "#374151"
  ) +
  geom_text(
    aes(x = 0.98, label = context_wrapped),
    hjust = 1,
    size = 2.75,
    color = "#111827",
    lineheight = 0.92
  ) +
  scale_fill_manual(values = candidate_palette, guide = "none") +
  coord_cartesian(xlim = c(0, 1), ylim = c(0.35, 3.65), clip = "off") +
  labs(
    title = "C  Candidate-level biological interpretation",
    subtitle = "Biological axes are contextual evidence, not mechanistic proof"
  ) +
  theme_pub(base_size = 10) +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank()
  )

boundary_dat <- data.frame(
  item = c(
    "Biological-axis evidence",
    "Primary candidates",
    "miR-146b-3p",
    "Interpretation"
  ),
  status = c(
    "contextual transcriptomic support",
    "candidate-specific axis profiles",
    "limited target breadth",
    "not direct pathway regulation"
  ),
  class = c(
    "support",
    "support",
    "conditional",
    "boundary"
  ),
  y = rev(seq_len(4)),
  stringsAsFactors = FALSE
)

boundary_palette <- c(
  "support" = "#3B82A0",
  "conditional" = "#C98A46",
  "boundary" = "#B0B7C3"
)

panel_D <- ggplot(boundary_dat, aes(y = y)) +
  geom_tile(
    aes(x = 0.5, fill = class),
    width = 0.98,
    height = 0.78,
    color = "white",
    linewidth = 0.75
  ) +
  geom_text(
    aes(x = 0.045, label = item),
    hjust = 0,
    size = 3.25,
    fontface = "bold",
    color = "#111827"
  ) +
  geom_text(
    aes(x = 0.955, label = status),
    hjust = 1,
    size = 2.95,
    color = "#111827"
  ) +
  scale_fill_manual(values = boundary_palette, guide = "none") +
  coord_cartesian(xlim = c(0, 1), ylim = c(0.35, 4.65), clip = "off") +
  labs(
    title = "D  Interpretation boundaries",
    subtitle = "Axis context supports prioritization without direct-regulation claims"
  ) +
  theme_pub(base_size = 10) +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank()
  )

top_row <- panel_A + panel_B + plot_layout(widths = c(1.25, 1.18))
bottom_row <- panel_C + panel_D + plot_layout(widths = c(1.34, 1.02))

figure4 <- (top_row / bottom_row) +
  plot_layout(heights = c(1.36, 0.82)) +
  plot_annotation(
    title = "Figure 4. Biological-axis context of candidate miRNA target networks",
    subtitle = paste(
      "Candidate target networks converge on immune, metabolic, vascular, signalling, and stress-response axes,",
      "with miR-146b-3p retained as a limited conditional candidate."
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
output_records[["A"]] <- save_plot_pair(panel_A, "Figure4_panelA_candidate_axis_profile_v2", 7.2, 5.0)
output_records[["B"]] <- save_plot_pair(panel_B, "Figure4_panelB_representative_terms_v2", 6.4, 5.0)
output_records[["C"]] <- save_plot_pair(panel_C, "Figure4_panelC_candidate_axis_summary_v2", 7.5, 3.0)
output_records[["D"]] <- save_plot_pair(panel_D, "Figure4_panelD_interpretation_boundaries_v2", 5.7, 3.0)

panel_export_manifest <- do.call(rbind, output_records)

multipanel_pdf <- file.path(fig_main_dir, "Figure4_multipanel_v2.pdf")
multipanel_png <- file.path(fig_main_dir, "Figure4_multipanel_v2.png")

pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf

ggplot2::ggsave(
  filename = multipanel_pdf,
  plot = figure4,
  width = 13.8,
  height = 8.5,
  units = "in",
  device = pdf_device,
  bg = "white",
  limitsize = FALSE
)

ggplot2::ggsave(
  filename = multipanel_png,
  plot = figure4,
  width = 13.8,
  height = 8.5,
  units = "in",
  dpi = 600,
  bg = "white",
  limitsize = FALSE
)

figure_manifest <- rbind(
  data.frame(
    file_base = "Figure4_multipanel_v2",
    pdf_path = multipanel_pdf,
    png_path = multipanel_png,
    width_in = 13.8,
    height_in = 8.5,
    dpi = 600,
    stringsAsFactors = FALSE
  ),
  panel_export_manifest
)

source_data_out <- file.path(manuscript_dir, "Figure4_source_data_v2.csv")

source_data_flat <- rbind(
  data.frame(
    panel = "A",
    variable_1 = axis_matrix$mirna_mature_id,
    variable_2 = axis_matrix$axis_label,
    value = as.character(axis_matrix$n_terms),
    label = as.character(axis_matrix$label),
    stringsAsFactors = FALSE
  ),
  data.frame(
    panel = "B",
    variable_1 = term_rows_top$.__miRNA,
    variable_2 = term_rows_top$.__axis_label,
    value = as.character(term_rows_top$term_score),
    label = term_rows_top$pretty_term,
    stringsAsFactors = FALSE
  ),
  data.frame(
    panel = "C",
    variable_1 = candidate_summary$mirna_mature_id,
    variable_2 = candidate_summary$role,
    value = candidate_summary$biological_context,
    label = candidate_summary$biological_context,
    stringsAsFactors = FALSE
  ),
  data.frame(
    panel = "D",
    variable_1 = boundary_dat$item,
    variable_2 = boundary_dat$class,
    value = boundary_dat$status,
    label = boundary_dat$status,
    stringsAsFactors = FALSE
  )
)

utils::write.csv(source_data_flat, source_data_out, row.names = FALSE)

manifest_out <- file.path(manuscript_dir, "Figure4_export_manifest_v2.csv")
utils::write.csv(figure_manifest, manifest_out, row.names = FALSE)

build_report <- data.frame(
  figure_id = "Figure 4",
  figure_version = "v2",
  timestamp = as.character(Sys.time()),
  project_root = project_root,
  multipanel_pdf = multipanel_pdf,
  multipanel_png = multipanel_png,
  n_individual_panels_exported = nrow(panel_export_manifest),
  n_candidate_specific_axis_rows = nrow(candidate_axes),
  n_axes_displayed = length(axis_order),
  n_primary_candidates_with_axis_profiles = length(unique(candidate_axes$.__miRNA)),
  miR146b_independent_axis_claim = FALSE,
  manuscript_facing_language = TRUE,
  internal_process_terms_in_plot = FALSE,
  evidence_boundary = paste(
    "Figure presents biological-axis context for candidate prioritization.",
    "It does not claim direct pathway regulation, causal miRNA function, or validation."
  ),
  status = "ready_for_visual_review",
  stringsAsFactors = FALSE
)

build_report_out <- file.path(manuscript_dir, "Figure4_build_report_v2.csv")
utils::write.csv(build_report, build_report_out, row.names = FALSE)
