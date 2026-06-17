suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tibble)
  library(readr)
  library(here)
  library(scales)
  library(grid)
})

project_root <- here::here()

fig_dir_main  <- file.path(project_root, "results", "figures", "main")
fig_dir_panel <- file.path(fig_dir_main, "Figure1_individual_panels")
tab_dir_ms    <- file.path(project_root, "results", "tables", "manuscript")
log_dir       <- file.path(project_root, "logs")

dir.create(fig_dir_main,  recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir_panel, recursive = TRUE, showWarnings = FALSE)
dir.create(tab_dir_ms,    recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir,       recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(log_dir, "fig_study_design_evidence_architecture_v3.txt")
sink(log_file, split = TRUE)
on.exit(sink(), add = TRUE)

n_miRNA_primary      <- 2
n_miRNA_sensitivity  <- 1
n_miRNA_excluded     <- 5

n_mRNA_primary       <- 2
n_mRNA_excluded      <- 2

n_strict_candidates  <- 3
n_gene_meta_total    <- 51171
n_gene_ge2cohorts    <- 18767
n_mRNA_strict        <- 528
n_mRNA_broad         <- 1778

n_target_pairs       <- 549
n_target_genes       <- 429

candidate_names <- c("hsa-miR-1271-5p", "hsa-let-7e-5p", "hsa-miR-146b-3p")

col_text      <- "#17212B"
col_subtext   <- "#4B5563"
col_grid      <- "#E5EAF0"
col_border    <- "#D4DCE5"
col_panel_bg  <- "#F8FAFC"

col_teal      <- "#2F6F73"
col_blue      <- "#3B82A0"
col_purple    <- "#8F7AB8"
col_orange    <- "#C98A46"
col_grey      <- "#B0B7C3"

col_teal_lt   <- "#DCEDEE"
col_blue_lt   <- "#DCEBF2"
col_purple_lt <- "#ECE5F4"
col_grey_lt   <- "#EEF2F5"

theme_canvas <- function(base_size = 10) {
  theme_void(base_size = base_size) +
    theme(
      plot.background = element_rect(fill = "white", colour = NA),
      panel.background = element_rect(fill = "white", colour = NA),
      plot.margin = margin(10, 10, 10, 10)
    )
}

add_panel_shell <- function(p, xmin, xmax, ymin, ymax, label, title, subtitle) {
  p +
    annotate(
      "rect",
      xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
      fill = "white", colour = col_grid, linewidth = 0.55
    ) +
    annotate(
      "text",
      x = xmin + 1.4, y = ymax - 2.0,
      label = label,
      hjust = 0,
      fontface = "bold",
      size = 5.0,
      colour = col_text
    ) +
    annotate(
      "text",
      x = xmin + 3.7, y = ymax - 2.0,
      label = title,
      hjust = 0,
      fontface = "bold",
      size = 4.35,
      colour = col_text
    ) +
    annotate(
      "text",
      x = xmin + 3.7, y = ymax - 4.0,
      label = subtitle,
      hjust = 0,
      size = 3.0,
      colour = col_subtext
    )
}

box <- function(p, xmin, xmax, ymin, ymax, fill, label, size = 3.1,
                colour = col_text, fontface = "bold", lineheight = 0.95,
                border = col_border) {
  p +
    annotate(
      "rect",
      xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
      fill = fill, colour = border, linewidth = 0.5
    ) +
    annotate(
      "text",
      x = (xmin + xmax) / 2,
      y = (ymin + ymax) / 2,
      label = label,
      size = size,
      colour = colour,
      fontface = fontface,
      lineheight = lineheight
    )
}

pill <- function(p, xmin, xmax, y, fill, label, size = 2.75,
                 colour = "white", fontface = "bold") {
  p +
    annotate(
      "rect",
      xmin = xmin, xmax = xmax, ymin = y - 0.75, ymax = y + 0.75,
      fill = fill, colour = NA
    ) +
    annotate(
      "text",
      x = (xmin + xmax) / 2,
      y = y,
      label = label,
      size = size,
      colour = colour,
      fontface = fontface
    )
}

arrow_seg <- function(p, x, xend, y, yend, colour = col_grey, linewidth = 0.7) {
  p +
    annotate(
      "segment",
      x = x, xend = xend, y = y, yend = yend,
      colour = colour,
      linewidth = linewidth,
      arrow = arrow(length = unit(0.10, "inches"), type = "closed")
    )
}

p <- ggplot() +
  coord_cartesian(xlim = c(0, 100), ylim = c(0, 76), clip = "off") +
  theme_canvas()

p <- p +
  annotate(
    "text",
    x = 3, y = 73.2,
    label = "Figure 1. Evidence architecture of the human T2D mature-miRNA and target-transcriptome integration study",
    hjust = 0,
    fontface = "bold",
    size = 5.15,
    colour = col_text
  ) +
  annotate(
    "text",
    x = 3, y = 70.8,
    label = "Curated human mature-miRNA and gene-level transcriptome evidence was integrated to prioritize candidate miRNAs without validation or species-transferability claims.",
    hjust = 0,
    size = 3.35,
    colour = col_subtext
  )

p <- add_panel_shell(
  p, 3, 48.5, 40.0, 67.5,
  "A", "Human T2D data architecture",
  "Public datasets were separated into usable, sensitivity, and excluded evidence layers"
)

p <- add_panel_shell(
  p, 51.5, 97, 40.0, 67.5,
  "B", "Clean analytical backbone",
  "Mature-miRNA and gene-level evidence were refined before integration"
)

p <- add_panel_shell(
  p, 3, 48.5, 6.5, 37.2,
  "C", "Target-transcriptome integration",
  "Candidate evidence was connected to target context, biological axes, and contextual support"
)

p <- add_panel_shell(
  p, 51.5, 97, 6.5, 37.2,
  "D", "Candidate prioritization",
  "Final roles are evidence summaries, not validation or mechanistic claims"
)

p <- box(
  p, 6, 24, 56.0, 62.0,
  col_teal_lt,
  "Mature-miRNA\nhuman T2D data",
  size = 3.25
)
p <- pill(p, 7.8, 22.2, 54.0, col_teal, paste0("Primary: ", n_miRNA_primary, " cohorts"))
p <- pill(p, 7.8, 22.2, 51.7, col_blue, paste0("Sensitivity: ", n_miRNA_sensitivity, " cohort"))
p <- pill(p, 7.8, 22.2, 49.4, col_grey, paste0("Excluded: ", n_miRNA_excluded), colour = col_text)

p <- box(
  p, 28, 46, 56.0, 62.0,
  col_blue_lt,
  "Gene-level mRNA\nhuman T2D data",
  size = 3.25
)
p <- pill(p, 29.8, 44.2, 53.0, col_teal, paste0("Primary: ", n_mRNA_primary, " cohorts"))
p <- pill(p, 29.8, 44.2, 50.2, col_grey, paste0("Excluded: ", n_mRNA_excluded), colour = col_text)

p <- arrow_seg(p, 15, 15, 48.5, 45.7)
p <- arrow_seg(p, 37, 37, 49.3, 45.7)

p <- box(
  p, 9.2, 42.8, 43.0, 45.6,
  col_panel_bg,
  "Annotation refinement defines the clean analytical backbone",
  size = 2.9
)

p <- box(
  p, 55, 70.5, 56.4, 62.1,
  col_teal_lt,
  "Clean mature-miRNA\nmeta-analysis",
  size = 2.95
)

p <- box(
  p, 78, 94, 56.4, 62.1,
  col_blue_lt,
  paste0("Clean gene-level\nmRNA meta-analysis\n", comma(n_gene_meta_total), " genes"),
  size = 2.85
)

p <- arrow_seg(p, 62.75, 62.75, 56.2, 52.8)
p <- arrow_seg(p, 86, 81.0, 56.2, 52.0)

p <- box(
  p, 55, 70.5, 48.7, 52.4,
  col_teal,
  paste0("Strict mature-miRNA\ncandidate set\nn = ", n_strict_candidates),
  size = 2.7,
  colour = "white"
)

p <- box(
  p, 76.8, 95, 48.7, 52.4,
  col_blue,
  paste0("mRNA evidence sets\nstrict: ", comma(n_mRNA_strict),
         " | broader: ", comma(n_mRNA_broad)),
  size = 2.55,
  colour = "white"
)

p <- arrow_seg(p, 62.75, 72.5, 48.7, 45.9)
p <- arrow_seg(p, 85.8, 76.5, 48.7, 45.9)

p <- box(
  p, 66, 83, 43.0, 45.6,
  col_panel_bg,
  "miRNA–mRNA target-transcriptome integration",
  size = 2.75
)

p <- box(
  p, 6, 17, 27.8, 32.6,
  col_teal_lt,
  "Candidate\nmiRNAs\n3",
  size = 2.85
)

p <- box(
  p, 21, 33, 27.8, 32.6,
  col_blue_lt,
  paste0("Anti-correlated\ntarget context\n", comma(n_target_pairs), " pairs"),
  size = 2.65
)

p <- box(
  p, 37, 46, 27.8, 32.6,
  col_purple_lt,
  "Biological-axis\ncontext",
  size = 2.65
)

p <- arrow_seg(p, 17, 21, 30.2, 30.2)
p <- arrow_seg(p, 33, 37, 30.2, 30.2)

p <- arrow_seg(p, 27, 27, 27.5, 24.8)
p <- arrow_seg(p, 41.5, 41.5, 27.5, 24.8)

p <- box(
  p, 8, 44, 21.5, 24.5,
  col_panel_bg,
  "Contextual evidence: EV compatibility and metformin-related support",
  size = 2.45
)

p <- arrow_seg(p, 26, 26, 21.5, 18.5)
p <- arrow_seg(p, 41.5, 32, 21.5, 18.5)

p <- box(
  p, 12.2, 39.8, 15.5, 18.4,
  col_teal,
  "Integrated human evidence for candidate prioritization",
  size = 2.55,
  colour = "white"
)

candidate_cards <- tibble(
  y_mid = c(30.0, 25.0, 20.0),
  miRNA = c("hsa-miR-1271-5p", "hsa-let-7e-5p", "hsa-miR-146b-3p"),
  role = c("co-priority", "co-priority", "conditional"),
  note = c("broad target/axis support",
           "broad target/axis support",
           "narrower target support"),
  colour = c(col_teal, col_blue, col_orange)
)

for (i in seq_len(nrow(candidate_cards))) {
  yy <- candidate_cards$y_mid[i]

  p <- p +
    annotate("rect", xmin = 55, xmax = 94, ymin = yy - 1.65, ymax = yy + 1.65,
             fill = col_panel_bg, colour = col_border, linewidth = 0.55) +
    annotate("rect", xmin = 55, xmax = 56.4, ymin = yy - 1.65, ymax = yy + 1.65,
             fill = candidate_cards$colour[i], colour = NA) +
    annotate("text", x = 58.0, y = yy,
             label = candidate_cards$miRNA[i], hjust = 0,
             size = 3.05, fontface = "bold", colour = col_text) +
    annotate("text", x = 72.5, y = yy,
             label = candidate_cards$role[i], hjust = 0,
             size = 2.75, fontface = "bold", colour = col_subtext) +
    annotate("text", x = 93.2, y = yy,
             label = candidate_cards$note[i], hjust = 1,
             size = 2.65, colour = col_text)
}

p <- p +
  annotate("text", x = 55, y = 15.9,
           label = "Interpretation boundaries",
           hjust = 0, fontface = "bold", size = 3.5, colour = col_text)

boundary_cards <- tibble(
  y_mid = c(13.3, 10.9, 8.5),
  item = c("Independent validation", "Metformin context", "EV evidence"),
  status = c("not available", "contextual support only", "not direct cargo validation"),
  colour = c(col_grey, col_orange, col_blue),
  txt = c(col_text, "black", col_text)
)

for (i in seq_len(nrow(boundary_cards))) {
  yy <- boundary_cards$y_mid[i]

  p <- p +
    annotate("rect", xmin = 55, xmax = 94, ymin = yy - 0.82, ymax = yy + 0.82,
             fill = boundary_cards$colour[i], colour = NA, alpha = 0.95) +
    annotate("text", x = 56.2, y = yy,
             label = boundary_cards$item[i], hjust = 0,
             size = 2.8, fontface = "bold", colour = boundary_cards$txt[i]) +
    annotate("text", x = 93.1, y = yy,
             label = boundary_cards$status[i], hjust = 1,
             size = 2.65, colour = boundary_cards$txt[i])
}

multipanel_pdf <- file.path(fig_dir_main, "Figure1_multipanel_v3.pdf")
multipanel_png <- file.path(fig_dir_main, "Figure1_multipanel_v3.png")

ggsave(
  filename = multipanel_pdf,
  plot = p,
  width = 14.2,
  height = 10.0,
  units = "in",
  device = cairo_pdf,
  bg = "white",
  limitsize = FALSE
)

ggsave(
  filename = multipanel_png,
  plot = p,
  width = 14.2,
  height = 10.0,
  units = "in",
  dpi = 600,
  bg = "white",
  limitsize = FALSE
)

make_crop <- function(xmin, xmax, ymin, ymax) {
  p +
    coord_cartesian(xlim = c(xmin, xmax), ylim = c(ymin, ymax), clip = "off") +
    theme(plot.margin = margin(8, 8, 8, 8))
}

panel_A <- make_crop(2.5, 49, 39.5, 68.0)
panel_B <- make_crop(51, 97.5, 39.5, 68.0)
panel_C <- make_crop(2.5, 49, 6.0, 37.8)
panel_D <- make_crop(51, 97.5, 6.0, 37.8)

panel_manifest <- tribble(
  ~file_base, ~plot_name, ~pdf_path, ~png_path, ~width_in, ~height_in, ~dpi,
  "Figure1_panelA_data_architecture_v3", "panel_A",
  file.path(fig_dir_panel, "Figure1_panelA_data_architecture_v3.pdf"),
  file.path(fig_dir_panel, "Figure1_panelA_data_architecture_v3.png"),
  6.7, 4.3, 600,

  "Figure1_panelB_clean_backbone_v3", "panel_B",
  file.path(fig_dir_panel, "Figure1_panelB_clean_backbone_v3.pdf"),
  file.path(fig_dir_panel, "Figure1_panelB_clean_backbone_v3.png"),
  6.7, 4.3, 600,

  "Figure1_panelC_evidence_integration_v3", "panel_C",
  file.path(fig_dir_panel, "Figure1_panelC_evidence_integration_v3.pdf"),
  file.path(fig_dir_panel, "Figure1_panelC_evidence_integration_v3.png"),
  6.7, 4.6, 600,

  "Figure1_panelD_prioritization_summary_v3", "panel_D",
  file.path(fig_dir_panel, "Figure1_panelD_prioritization_summary_v3.pdf"),
  file.path(fig_dir_panel, "Figure1_panelD_prioritization_summary_v3.png"),
  6.7, 4.6, 600
)

panel_lookup <- list(
  panel_A = panel_A,
  panel_B = panel_B,
  panel_C = panel_C,
  panel_D = panel_D
)

for (i in seq_len(nrow(panel_manifest))) {
  ggsave(
    filename = panel_manifest$pdf_path[i],
    plot = panel_lookup[[panel_manifest$plot_name[i]]],
    width = panel_manifest$width_in[i],
    height = panel_manifest$height_in[i],
    units = "in",
    device = cairo_pdf,
    bg = "white",
    limitsize = FALSE
  )

  ggsave(
    filename = panel_manifest$png_path[i],
    plot = panel_lookup[[panel_manifest$plot_name[i]]],
    width = panel_manifest$width_in[i],
    height = panel_manifest$height_in[i],
    units = "in",
    dpi = panel_manifest$dpi[i],
    bg = "white",
    limitsize = FALSE
  )
}

export_manifest <- bind_rows(
  tibble(
    file_base = "Figure1_multipanel_v3",
    pdf_path = multipanel_pdf,
    png_path = multipanel_png,
    width_in = 14.2,
    height_in = 10.0,
    dpi = 600
  ),
  panel_manifest %>% select(file_base, pdf_path, png_path, width_in, height_in, dpi)
)

build_report <- tibble(
  figure_id = "Figure 1",
  figure_version = "v3",
  timestamp = as.character(Sys.time()),
  project_root = project_root,
  multipanel_pdf = multipanel_pdf,
  multipanel_png = multipanel_png,
  n_individual_panels_exported = 4L,
  n_miRNA_primary = n_miRNA_primary,
  n_miRNA_sensitivity = n_miRNA_sensitivity,
  n_miRNA_excluded = n_miRNA_excluded,
  n_mRNA_primary = n_mRNA_primary,
  n_mRNA_excluded = n_mRNA_excluded,
  n_strict_miRNA_candidates = n_strict_candidates,
  n_gene_level_meta_rows = n_gene_meta_total,
  n_genes_in_ge2_cohorts = n_gene_ge2cohorts,
  n_mRNA_strict = n_mRNA_strict,
  n_mRNA_broad = n_mRNA_broad,
  n_target_pairs = n_target_pairs,
  n_target_genes = n_target_genes,
  manuscript_facing_language = TRUE,
  mentions_downstream_project = FALSE,
  mentions_experimental_transfer = FALSE,
  independent_md_framing = TRUE,
  evidence_boundary = paste(
    "Figure presents the evidence architecture of the independent human T2D mature-miRNA and target-transcriptome integration study.",
    "It does not claim diagnostic validation, direct metformin regulation, direct EV cargo validation, or species transferability."
  ),
  status = "ready_for_visual_review"
)

build_report_path   <- file.path(tab_dir_ms, "Figure1_build_report_v3.csv")
export_manifest_out <- file.path(tab_dir_ms, "Figure1_export_manifest_v3.csv")

write_csv(build_report, build_report_path)
write_csv(export_manifest, export_manifest_out)
