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

integration_dir <- file.path(project_root, "results", "tables", "integration")
manuscript_dir <- file.path(project_root, "results", "tables", "manuscript")
fig_main_dir <- file.path(project_root, "results", "figures", "main")
fig_panel_dir <- file.path(fig_main_dir, "Figure5_individual_panels")
log_dir <- file.path(project_root, "logs")

dir.create(fig_main_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_panel_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(manuscript_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(log_dir, "fig_human_evidence_prioritization_v3.txt")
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

clip01 <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x[is.na(x)] <- 0
  pmin(pmax(x, 0), 1)
}

required_cols_present <- function(dat, cols, label) {
  missing <- setdiff(cols, colnames(dat))
  if (length(missing) > 0) {
    stop(label, " missing required columns: ", paste(missing, collapse = "; "))
  }
  TRUE
}

theme_pub <- function(base_size = 10) {
  theme_minimal(base_size = base_size) +
    theme(
      text = element_text(family = "sans", color = "#17212B"),
      plot.title = element_text(
        face = "bold",
        size = base_size + 2,
        color = "#17212B",
        margin = margin(b = 5)
      ),
      plot.subtitle = element_text(
        size = base_size - 1,
        color = "#4B5563",
        margin = margin(b = 8)
      ),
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

priority_path <- file.path(integration_dir, "T2D_miRNA_priority_index_final_multilayer_v1.csv")
contrib_path <- file.path(integration_dir, "T2D_miRNA_priority_score_layer_contributions_long_v1.csv")
robustness_path <- file.path(integration_dir, "T2D_miRNA_priority_rank_robustness_summary_v1.csv")
tier_path <- file.path(integration_dir, "T2D_final_miRNA_tier_assignment_v1.csv")

priority <- read_csv_required(priority_path, "priority index")
contrib <- read_csv_required(contrib_path, "score layer contributions")
robustness <- read_csv_required(robustness_path, "rank stability summary")
tier_assignment <- read_csv_required(tier_path, "tier assignment")

required_cols_present(
  priority,
  c(
    "mirna_mature_id",
    "disease_meta_component",
    "target_network_component",
    "pathway_axis_component",
    "EV_component",
    "validation_component",
    "metformin_component",
    "primary_priority_score_100",
    "primary_priority_rank",
    "major_limitations_flag"
  ),
  "Priority index"
)

required_cols_present(
  contrib,
  c(
    "mirna_mature_id",
    "score_profile",
    "layer",
    "normalized_layer_score",
    "weight_points",
    "contribution_points"
  ),
  "Layer contribution table"
)

required_cols_present(
  robustness,
  c(
    "scenario_group",
    "mirna_mature_id",
    "top_rank_frequency",
    "rank_range",
    "score_range",
    "interpretation"
  ),
  "Rank stability table"
)

expected_panel <- c(
  "hsa-miR-1271-5p",
  "hsa-let-7e-5p",
  "hsa-miR-146b-3p"
)

priority$mirna_mature_id <- normalize_mirna(priority$mirna_mature_id)
contrib$mirna_mature_id <- normalize_mirna(contrib$mirna_mature_id)
robustness$mirna_mature_id <- normalize_mirna(robustness$mirna_mature_id)
tier_assignment$mirna_mature_id <- normalize_mirna(tier_assignment$mirna_mature_id)

missing_candidates <- setdiff(expected_panel, priority$mirna_mature_id)
if (length(missing_candidates) > 0) {
  stop("Missing candidates in priority index: ", paste(missing_candidates, collapse = "; "))
}

priority <- priority[match(expected_panel, priority$mirna_mature_id), , drop = FALSE]

if (any(priority$metformin_component > 0.2001, na.rm = TRUE)) {
  stop("Metformin component exceeds contextual-support boundary. Repair scoring before plotting.")
}

candidate_order_display <- c(
  "hsa-miR-146b-3p",
  "hsa-let-7e-5p",
  "hsa-miR-1271-5p"
)

candidate_palette <- c(
  "hsa-miR-1271-5p" = "#2F6F73",
  "hsa-let-7e-5p" = "#3B82A0",
  "hsa-miR-146b-3p" = "#C98A46"
)

layer_component_cols <- c(
  disease_meta_component = "T2D\nmiRNA\nevidence",
  target_network_component = "Target\nnetwork",
  pathway_axis_component = "Biological\naxes",
  EV_component = "EV\ncompatibility",
  validation_component = "Independent\nvalidation",
  metformin_component = "Metformin\ncontext"
)

layer_display <- c(
  disease_meta = "T2D miRNA evidence",
  target_network = "Target network",
  pathway_axis = "Biological axes",
  EV = "EV compatibility",
  validation = "Independent validation",
  metformin = "Metformin context"
)

component_palette <- c(
  "T2D miRNA evidence" = "#2F6F73",
  "Target network" = "#3B82A0",
  "Biological axes" = "#6C8EBF",
  "EV compatibility" = "#8F7AB8",
  "Independent validation" = "#B0B7C3",
  "Metformin context" = "#C98A46"
)

heat_palette <- c("#F4F6F8", "#D9EAEC", "#84B9BA", "#2F6F73")

heatmap_dat <- data.frame(
  mirna_mature_id = rep(priority$mirna_mature_id, each = length(layer_component_cols)),
  layer = rep(unname(layer_component_cols), times = nrow(priority)),
  component = c(t(as.matrix(priority[, names(layer_component_cols), drop = FALSE]))),
  stringsAsFactors = FALSE
)

heatmap_dat$component <- clip01(heatmap_dat$component)
heatmap_dat$mirna_display <- factor(heatmap_dat$mirna_mature_id, levels = candidate_order_display)
heatmap_dat$layer <- factor(heatmap_dat$layer, levels = unname(layer_component_cols))
heatmap_dat$cell_label <- sprintf("%.1f", heatmap_dat$component)

heatmap_dat$cell_label[
  heatmap_dat$layer == "Independent\nvalidation" &
    heatmap_dat$component == 0
] <- "not\navailable"

heatmap_dat$cell_label[
  heatmap_dat$layer == "Metformin\ncontext" &
    heatmap_dat$component <= 0.2
] <- "contextual"

panel_A <- ggplot(heatmap_dat, aes(x = layer, y = mirna_display, fill = component)) +
  geom_tile(color = "white", linewidth = 1.15, width = 0.96, height = 0.86) +
  geom_text(aes(label = cell_label), size = 2.95, color = "#111827", lineheight = 0.88) +
  scale_fill_gradientn(colors = heat_palette, limits = c(0, 1), guide = "none") +
  labs(
    title = "A  Human evidence-layer profile",
    subtitle = "Contextual and unavailable layers remain visible in the prioritization display"
  ) +
  theme_pub(base_size = 10) +
  theme(
    axis.text.x = element_text(size = 8.1, lineheight = 0.88),
    axis.text.y = element_text(face = "bold", size = 9.4),
    panel.grid = element_blank(),
    legend.position = "none"
  )

score_dat <- priority[, c(
  "mirna_mature_id",
  "primary_priority_score_100",
  "primary_priority_rank"
), drop = FALSE]

score_dat$mirna_display <- factor(score_dat$mirna_mature_id, levels = candidate_order_display)

panel_B <- ggplot(score_dat, aes(x = primary_priority_score_100, y = mirna_display, fill = mirna_mature_id)) +
  geom_col(width = 0.58, color = "white", linewidth = 0.4) +
  geom_text(
    aes(label = sprintf("%.1f", primary_priority_score_100)),
    hjust = -0.12,
    size = 3.35,
    fontface = "bold",
    color = "#111827"
  ) +
  scale_fill_manual(values = candidate_palette, guide = "none") +
  scale_x_continuous(
    limits = c(0, 100),
    breaks = c(0, 25, 50, 75, 100),
    expand = expansion(mult = c(0, 0.08))
  ) +
  labs(
    title = "B  Human evidence score",
    subtitle = "miR-1271-5p and let-7e-5p are co-priority candidates"
  ) +
  theme_pub(base_size = 10) +
  theme(
    axis.text.y = element_text(face = "bold"),
    panel.grid.major.y = element_blank()
  )

candidate_roles <- data.frame(
  mirna_mature_id = expected_panel,
  role = c(
    "co-priority",
    "co-priority",
    "conditional"
  ),
  evidence_summary = c(
    "broad target and axis support",
    "broad target and axis support",
    "narrower target support"
  ),
  boundary = c(
    "needs independent validation",
    "assay specificity needed",
    "not a primary pathway driver"
  ),
  stringsAsFactors = FALSE
)

candidate_roles$y <- rev(seq_len(nrow(candidate_roles)))

panel_C <- ggplot(candidate_roles, aes(y = y)) +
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
    size = 3.15,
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
    aes(x = 0.61, label = evidence_summary),
    hjust = 0.5,
    size = 2.85,
    color = "#111827"
  ) +
  geom_text(
    aes(x = 0.97, label = boundary),
    hjust = 1,
    size = 2.75,
    color = "#111827"
  ) +
  annotate(
    "text",
    x = c(0.055, 0.305, 0.61, 0.97),
    y = 3.64,
    label = c("Candidate", "Role", "Evidence summary", "Boundary"),
    hjust = c(0, 0, 0.5, 1),
    size = 2.75,
    fontface = "bold",
    color = "#4B5563"
  ) +
  scale_fill_manual(values = candidate_palette, guide = "none") +
  coord_cartesian(xlim = c(0, 1), ylim = c(0.35, 3.86), clip = "off") +
  labs(
    title = "C  Candidate-level interpretation",
    subtitle = "Candidate roles are evidence summaries, not biomarker-validation claims"
  ) +
  theme_pub(base_size = 10) +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank()
  )

contrib_dat <- contrib[
  contrib$score_profile == "manuscript_evidence" &
    contrib$weight_points > 0,
  ,
  drop = FALSE
]

contrib_dat <- contrib_dat[
  !grepl("comparative|rat|translation", contrib_dat$layer, ignore.case = TRUE),
  ,
  drop = FALSE
]

contrib_dat$layer_display <- layer_display[contrib_dat$layer]
contrib_dat <- contrib_dat[!is.na(contrib_dat$layer_display), , drop = FALSE]

contrib_dat$layer_display <- factor(
  contrib_dat$layer_display,
  levels = c(
    "Metformin context",
    "Independent validation",
    "EV compatibility",
    "Biological axes",
    "Target network",
    "T2D miRNA evidence"
  )
)

contrib_dat$mirna_display <- factor(contrib_dat$mirna_mature_id, levels = candidate_order_display)

panel_D <- ggplot(contrib_dat, aes(x = contribution_points, y = mirna_display, fill = layer_display)) +
  geom_col(width = 0.62, color = "white", linewidth = 0.2) +
  scale_fill_manual(values = component_palette, drop = FALSE, name = "Evidence layer") +
  scale_x_continuous(
    limits = c(0, 100),
    breaks = c(0, 25, 50, 75, 100),
    expand = expansion(mult = c(0, 0.03))
  ) +
  labs(
    title = "D  Human score composition",
    subtitle = "Low or zero contributions retain current evidence limitations"
  ) +
  theme_pub(base_size = 10) +
  theme(
    axis.text.y = element_text(face = "bold"),
    legend.position = "bottom",
    legend.key.height = unit(0.28, "cm"),
    legend.key.width = unit(0.55, "cm"),
    panel.grid.major.y = element_blank()
  ) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))

robust_dat <- robustness[
  robustness$scenario_group %in% c("random_manuscript", "human_evidence", "manuscript_evidence"),
  ,
  drop = FALSE
]

if (nrow(robust_dat) == 0) {
  robust_dat <- robustness[
    robustness$scenario_group == "random_manuscript" |
      grepl("manuscript", robustness$scenario_group, ignore.case = TRUE),
    ,
    drop = FALSE
  ]
}

if (nrow(robust_dat) == 0) {
  stop("No human/manuscript rank stability rows found in rank robustness summary.")
}

robust_dat <- robust_dat[robust_dat$mirna_mature_id %in% expected_panel, , drop = FALSE]
robust_dat$top_rank_percent <- suppressWarnings(as.numeric(robust_dat$top_rank_frequency)) * 100
robust_dat$mirna_display <- factor(robust_dat$mirna_mature_id, levels = expected_panel)

panel_E <- ggplot(robust_dat, aes(x = mirna_display, y = top_rank_percent, fill = mirna_mature_id)) +
  geom_col(width = 0.58, color = "white", linewidth = 0.25) +
  geom_text(
    aes(label = paste0(round(top_rank_percent), "%")),
    vjust = -0.35,
    size = 3.05,
    fontface = "bold",
    color = "#111827"
  ) +
  scale_fill_manual(values = candidate_palette, guide = "none") +
  scale_y_continuous(
    limits = c(0, 110),
    breaks = c(0, 50, 100),
    labels = c("0", "50", "100")
  ) +
  labs(
    title = "E  Rank stability under human-evidence weighting",
    subtitle = "Top-rank frequency across resampled evidence-layer weights"
  ) +
  theme_pub(base_size = 10) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1, size = 8.2),
    axis.text.y = element_text(size = 8),
    panel.grid.major.x = element_blank()
  )

boundary_dat <- data.frame(
  item = c(
    "Independent validation",
    "Metformin evidence",
    "EV evidence",
    "miR-146b-3p pathway support",
    "Interpretation"
  ),
  status = c(
    "not available",
    "contextual support only",
    "EV-compatible, not direct cargo validation",
    "conditional, not a primary driver",
    "candidate prioritization only"
  ),
  class = c(
    "limited",
    "contextual",
    "support",
    "conditional",
    "limited"
  ),
  y = rev(seq_len(5)),
  stringsAsFactors = FALSE
)

boundary_palette <- c(
  "limited" = "#B0B7C3",
  "contextual" = "#C98A46",
  "support" = "#3B82A0",
  "conditional" = "#8F7AB8"
)

panel_F <- ggplot(boundary_dat, aes(y = y)) +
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
  coord_cartesian(xlim = c(0, 1), ylim = c(0.35, 5.65), clip = "off") +
  labs(
    title = "F  Interpretation boundaries",
    subtitle = "Limitations are retained in the final evidence display"
  ) +
  theme_pub(base_size = 10) +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank()
  )

top_row <- panel_A + panel_B + plot_layout(widths = c(1.42, 1))
middle_row <- panel_D + panel_C + plot_layout(widths = c(1.05, 1.38))
bottom_row <- panel_E + panel_F + plot_layout(widths = c(1.05, 1.18))

figure5 <- (top_row / middle_row / bottom_row) +
  plot_layout(heights = c(1.12, 1.05, 0.98)) +
  plot_annotation(
    title = "Figure 5. Evidence-aware prioritization of human T2D candidate miRNAs",
    subtitle = paste(
      "Layered human evidence supports miR-1271-5p and let-7e-5p as co-priority candidates,",
      "while independent validation and direct metformin/EV-cargo evidence remain unavailable."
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
output_records[["A"]] <- save_plot_pair(panel_A, "Figure5_panelA_human_evidence_layer_profile_v3", 8.2, 3.15)
output_records[["B"]] <- save_plot_pair(panel_B, "Figure5_panelB_human_evidence_score_v3", 4.8, 3.15)
output_records[["C"]] <- save_plot_pair(panel_C, "Figure5_panelC_candidate_interpretation_v3", 7.2, 3.35)
output_records[["D"]] <- save_plot_pair(panel_D, "Figure5_panelD_human_score_composition_v3", 5.8, 3.35)
output_records[["E"]] <- save_plot_pair(panel_E, "Figure5_panelE_human_rank_stability_v3", 5.8, 3.25)
output_records[["F"]] <- save_plot_pair(panel_F, "Figure5_panelF_interpretation_boundaries_v3", 6.2, 3.25)

panel_export_manifest <- do.call(rbind, output_records)

multipanel_pdf <- file.path(fig_main_dir, "Figure5_human_evidence_prioritization_v3.pdf")
multipanel_png <- file.path(fig_main_dir, "Figure5_human_evidence_prioritization_v3.png")

pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf

ggplot2::ggsave(
  filename = multipanel_pdf,
  plot = figure5,
  width = 13.8,
  height = 10.8,
  units = "in",
  device = pdf_device,
  bg = "white",
  limitsize = FALSE
)

ggplot2::ggsave(
  filename = multipanel_png,
  plot = figure5,
  width = 13.8,
  height = 10.8,
  units = "in",
  dpi = 600,
  bg = "white",
  limitsize = FALSE
)

figure_manifest <- rbind(
  data.frame(
    file_base = "Figure5_human_evidence_prioritization_v3",
    pdf_path = multipanel_pdf,
    png_path = multipanel_png,
    width_in = 13.8,
    height_in = 10.8,
    dpi = 600,
    stringsAsFactors = FALSE
  ),
  panel_export_manifest
)

source_data_out <- file.path(manuscript_dir, "Figure5_human_evidence_source_data_v3.csv")

source_data_flat <- rbind(
  data.frame(
    panel = "A",
    variable_1 = heatmap_dat$mirna_mature_id,
    variable_2 = as.character(heatmap_dat$layer),
    value = as.character(heatmap_dat$component),
    label = as.character(heatmap_dat$cell_label),
    stringsAsFactors = FALSE
  ),
  data.frame(
    panel = "B",
    variable_1 = score_dat$mirna_mature_id,
    variable_2 = "human_evidence_score",
    value = as.character(score_dat$primary_priority_score_100),
    label = as.character(score_dat$primary_priority_rank),
    stringsAsFactors = FALSE
  ),
  data.frame(
    panel = "C",
    variable_1 = candidate_roles$mirna_mature_id,
    variable_2 = candidate_roles$role,
    value = candidate_roles$evidence_summary,
    label = candidate_roles$boundary,
    stringsAsFactors = FALSE
  ),
  data.frame(
    panel = "D",
    variable_1 = contrib_dat$mirna_mature_id,
    variable_2 = as.character(contrib_dat$layer_display),
    value = as.character(contrib_dat$contribution_points),
    label = as.character(contrib_dat$normalized_layer_score),
    stringsAsFactors = FALSE
  ),
  data.frame(
    panel = "E",
    variable_1 = robust_dat$mirna_mature_id,
    variable_2 = robust_dat$scenario_group,
    value = as.character(robust_dat$top_rank_percent),
    label = as.character(robust_dat$rank_range),
    stringsAsFactors = FALSE
  ),
  data.frame(
    panel = "F",
    variable_1 = boundary_dat$item,
    variable_2 = boundary_dat$class,
    value = boundary_dat$status,
    label = boundary_dat$status,
    stringsAsFactors = FALSE
  )
)

utils::write.csv(source_data_flat, source_data_out, row.names = FALSE)

manifest_out <- file.path(manuscript_dir, "Figure5_export_manifest_human_evidence_v3.csv")
utils::write.csv(figure_manifest, manifest_out, row.names = FALSE)

build_report <- data.frame(
  figure_id = "Figure 5",
  figure_version = "human_evidence_v3",
  timestamp = as.character(Sys.time()),
  project_root = project_root,
  multipanel_pdf = multipanel_pdf,
  multipanel_png = multipanel_png,
  n_individual_panels_exported = nrow(panel_export_manifest),
  n_candidates = length(expected_panel),
  human_score_min = min(priority$primary_priority_score_100, na.rm = TRUE),
  human_score_max = max(priority$primary_priority_score_100, na.rm = TRUE),
  independent_validation_status = "not_available",
  metformin_status = "contextual_only",
  EV_status = "EV_compatible_not_direct_cargo_validation",
  experimental_transfer_included = FALSE,
  downstream_experiment_framing_included = FALSE,
  manuscript_facing_language = TRUE,
  evidence_boundary = paste(
    "Figure presents human T2D evidence-layer prioritization.",
    "It does not claim diagnostic validation, direct metformin regulation, direct EV-cargo validation, or species transferability."
  ),
  status = "ready_for_visual_review",
  stringsAsFactors = FALSE
)

build_report_out <- file.path(manuscript_dir, "Figure5_build_report_human_evidence_v3.csv")
utils::write.csv(build_report, build_report_out, row.names = FALSE)
