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
fig_panel_dir <- file.path(fig_main_dir, "Figure3_individual_panels")
log_dir <- file.path(project_root, "logs")

dir.create(fig_main_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_panel_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(manuscript_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(log_dir, "fig_target_network_v2.txt")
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

collapse_unique <- function(x, max_n = 20) {
  x <- unique(clean_chr(x))
  x <- x[!is.na(x)]

  if (length(x) == 0) return(NA_character_)
  if (length(x) > max_n) return(paste0(paste(head(x, max_n), collapse = "; "), "; ..."))

  paste(x, collapse = "; ")
}

wrap_label <- function(x, width = 55) {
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

summary_path <- file.path(integration_dir, "clean_T2D_miRNA_target_integration_summary_by_miRNA.csv")
top_genes_path <- file.path(integration_dir, "clean_T2D_miRNA_target_top_genes_by_miRNA.csv")
pairs_path <- file.path(integration_dir, "clean_T2D_miRNA_mRNA_anticorrelated_target_pairs_current_meta.csv")

target_summary <- read_csv_required(summary_path, "target summary")
top_genes <- read_csv_required(top_genes_path, "top target genes")
target_pairs <- read_csv_required(pairs_path, "anti-correlated target pairs")

expected_panel <- c("hsa-miR-1271-5p", "hsa-let-7e-5p", "hsa-miR-146b-3p")

mirna_col_pairs <- find_col(target_pairs, c("mirna_mature_id", "miRNA", "mirna", "mature_miRNA_id"))
gene_col_pairs <- find_col(target_pairs, c("gene_symbol_clean", "gene_symbol", "target_gene", "gene", "symbol"))

if (is.na(mirna_col_pairs)) stop("Target-pair table is missing a miRNA column.")
if (is.na(gene_col_pairs)) stop("Target-pair table is missing a gene-symbol column.")

target_pairs$.__miRNA <- normalize_mirna(target_pairs[[mirna_col_pairs]])
target_pairs$.__gene <- clean_chr(target_pairs[[gene_col_pairs]])

target_pairs <- target_pairs[
  target_pairs$.__miRNA %in% expected_panel &
    !is.na(target_pairs$.__gene),
  ,
  drop = FALSE
]

if (nrow(target_pairs) == 0) stop("No expected candidate target pairs found.")

summary_mirna_col <- find_col(target_summary, c("mirna_mature_id", "miRNA", "mirna", "mature_miRNA_id"))
if (!is.na(summary_mirna_col)) {
  target_summary$.__miRNA <- normalize_mirna(target_summary[[summary_mirna_col]])
} else {
  target_summary$.__miRNA <- NA_character_
}

extract_count <- function(dat, miR, candidates, fallback = NA_integer_) {
  row <- dat[dat$.__miRNA == miR, , drop = FALSE]
  if (nrow(row) == 0) return(fallback)

  col <- find_col(row, candidates)
  if (is.na(col)) return(fallback)

  val <- suppressWarnings(as.integer(row[[col]][1]))
  ifelse(is.na(val), fallback, val)
}

support_rows <- lapply(expected_panel, function(miR) {
  pair_sub <- target_pairs[target_pairs$.__miRNA == miR, , drop = FALSE]

  strict_col <- find_col(pair_sub, c("gene_priority_set", "priority_set", "mRNA_priority_set"))

  strict_count_from_pairs <- if (!is.na(strict_col)) {
    sum(grepl("strict", clean_chr(pair_sub[[strict_col]]), ignore.case = TRUE), na.rm = TRUE)
  } else {
    NA_integer_
  }

  all_anticorr <- length(unique(pair_sub$.__gene))

  strict_anticorr <- extract_count(
    target_summary,
    miR,
    c(
      "n_anti_correlated_strict_mRNA_targets",
      "n_anticorrelated_strict_mRNA_targets",
      "n_strict_mRNA_targets",
      "n_strict_targets"
    ),
    fallback = strict_count_from_pairs
  )

  validated_total <- extract_count(
    target_summary,
    miR,
    c(
      "n_validated_targets_in_clean_mRNA_meta",
      "n_validated_targets_current_meta",
      "n_targets_current_meta",
      "n_integrated_pairs",
      "n_target_pairs"
    ),
    fallback = all_anticorr
  )

  anti_total <- extract_count(
    target_summary,
    miR,
    c(
      "n_anti_correlated_targets",
      "n_anticorrelated_targets",
      "n_anti_correlated_orgHs_pairs",
      "n_anticorrelated_orgHs_pairs"
    ),
    fallback = all_anticorr
  )

  data.frame(
    mirna_mature_id = miR,
    integrated_targets = validated_total,
    anti_correlated_targets = anti_total,
    strict_mRNA_targets = strict_anticorr,
    stringsAsFactors = FALSE
  )
})

support_dat <- do.call(rbind, support_rows)

support_long <- rbind(
  data.frame(
    mirna_mature_id = support_dat$mirna_mature_id,
    support_type = "Integrated targets",
    count = support_dat$integrated_targets,
    stringsAsFactors = FALSE
  ),
  data.frame(
    mirna_mature_id = support_dat$mirna_mature_id,
    support_type = "Anti-correlated targets",
    count = support_dat$anti_correlated_targets,
    stringsAsFactors = FALSE
  ),
  data.frame(
    mirna_mature_id = support_dat$mirna_mature_id,
    support_type = "Strict mRNA targets",
    count = support_dat$strict_mRNA_targets,
    stringsAsFactors = FALSE
  )
)

candidate_order <- c("hsa-miR-146b-3p", "hsa-miR-1271-5p", "hsa-let-7e-5p")

support_long$mirna_display <- factor(support_long$mirna_mature_id, levels = candidate_order)
support_long$support_type <- factor(
  support_long$support_type,
  levels = c("Integrated targets", "Anti-correlated targets", "Strict mRNA targets")
)

support_palette <- c(
  "Integrated targets" = "#D7E8EA",
  "Anti-correlated targets" = "#3B82A0",
  "Strict mRNA targets" = "#2F6F73"
)

panel_A <- ggplot(support_long, aes(x = count, y = mirna_display, fill = support_type)) +
  geom_col(position = position_dodge(width = 0.68), width = 0.58, color = "white", linewidth = 0.25) +
  geom_text(
    aes(label = scales::comma(count)),
    position = position_dodge(width = 0.68),
    hjust = -0.12,
    size = 2.85,
    color = "#111827"
  ) +
  scale_fill_manual(values = support_palette, name = "Target evidence") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.16))) +
  labs(
    title = "A  Target-support gradient across candidates",
    subtitle = "Target support is broad for the two co-priority candidates and limited for miR-146b-3p"
  ) +
  theme_pub(base_size = 10) +
  theme(
    axis.text.y = element_text(face = "bold"),
    panel.grid.major.y = element_blank(),
    legend.position = "bottom",
    legend.key.height = unit(0.28, "cm"),
    legend.key.width = unit(0.58, "cm")
  ) +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE))

top_mirna_col <- find_col(top_genes, c("mirna_mature_id", "miRNA", "mirna", "mature_miRNA_id"))
top_gene_col <- find_col(top_genes, c("gene_symbol_clean", "gene_symbol", "target_gene", "gene", "symbol"))

if (!is.na(top_mirna_col) && !is.na(top_gene_col)) {
  top_genes$.__miRNA <- normalize_mirna(top_genes[[top_mirna_col]])
  top_genes$.__gene <- clean_chr(top_genes[[top_gene_col]])
  top_source <- top_genes
} else {
  top_source <- target_pairs
  top_source$.__miRNA <- target_pairs$.__miRNA
  top_source$.__gene <- target_pairs$.__gene
}

score_col <- find_col(top_source, c("pair_priority_score", "priority_score", "score", "target_priority_score"))
fdr_col <- find_col(top_source, c("gene_FDR_RE", "FDR_RE", "gene_FDR", "FDR", "adj.P.Val", "padj"))
strict_col <- find_col(top_source, c("gene_priority_set", "priority_set", "mRNA_priority_set"))

if (!is.na(score_col)) {
  top_source$.__score <- as_num(top_source[[score_col]])
} else if (!is.na(fdr_col)) {
  fdr_vals <- as_num(top_source[[fdr_col]])
  top_source$.__score <- -log10(pmax(fdr_vals, 1e-300))
} else {
  top_source$.__score <- 1
}

top_source$.__strict <- if (!is.na(strict_col)) {
  grepl("strict", clean_chr(top_source[[strict_col]]), ignore.case = TRUE)
} else {
  FALSE
}

top_source <- top_source[!is.na(top_source$.__miRNA) & !is.na(top_source$.__gene), , drop = FALSE]

select_top_for_mirna <- function(miR, n_keep) {
  sub <- top_source[top_source$.__miRNA == miR, , drop = FALSE]

  if (nrow(sub) == 0) return(data.frame())

  sub <- sub[order(-sub$.__strict, -sub$.__score, sub$.__gene), , drop = FALSE]
  sub <- sub[!duplicated(sub$.__gene), , drop = FALSE]
  head(sub, n_keep)
}

network_selected <- rbind(
  select_top_for_mirna("hsa-let-7e-5p", 6),
  select_top_for_mirna("hsa-miR-1271-5p", 6),
  select_top_for_mirna("hsa-miR-146b-3p", 4)
)

if (nrow(network_selected) == 0) stop("No genes selected for compact network.")

network_selected$.__miRNA <- factor(
  network_selected$.__miRNA,
  levels = c("hsa-let-7e-5p", "hsa-miR-1271-5p", "hsa-miR-146b-3p")
)

miRNA_y <- c(
  "hsa-let-7e-5p" = 3,
  "hsa-miR-1271-5p" = 2,
  "hsa-miR-146b-3p" = 1
)

network_rows <- list()

for (miR in names(miRNA_y)) {
  sub <- network_selected[as.character(network_selected$.__miRNA) == miR, , drop = FALSE]
  if (nrow(sub) == 0) next

  offsets <- if (nrow(sub) == 1) {
    0
  } else {
    seq(-0.34, 0.34, length.out = nrow(sub))
  }

  network_rows[[miR]] <- data.frame(
    mirna_mature_id = miR,
    gene_symbol = sub$.__gene,
    score = sub$.__score,
    strict_target = sub$.__strict,
    x_mirna = 0,
    y_mirna = miRNA_y[[miR]],
    x_gene = 1.05,
    y_gene = miRNA_y[[miR]] + offsets,
    stringsAsFactors = FALSE
  )
}

network_dat <- do.call(rbind, network_rows)

miRNA_nodes <- data.frame(
  mirna_mature_id = names(miRNA_y),
  x = 0,
  y = as.numeric(miRNA_y),
  stringsAsFactors = FALSE
)

candidate_palette <- c(
  "hsa-miR-1271-5p" = "#2F6F73",
  "hsa-let-7e-5p" = "#3B82A0",
  "hsa-miR-146b-3p" = "#C98A46"
)

panel_B <- ggplot() +
  geom_segment(
    data = network_dat,
    aes(x = x_mirna + 0.06, xend = x_gene - 0.04, y = y_mirna, yend = y_gene, color = mirna_mature_id),
    linewidth = 0.38,
    alpha = 0.64
  ) +
  geom_point(
    data = network_dat,
    aes(x = x_gene, y = y_gene, fill = mirna_mature_id, size = strict_target),
    shape = 21,
    color = "white",
    stroke = 0.35
  ) +
  geom_text(
    data = network_dat,
    aes(x = x_gene + 0.045, y = y_gene, label = gene_symbol),
    hjust = 0,
    size = 2.95,
    color = "#111827"
  ) +
  geom_point(
    data = miRNA_nodes,
    aes(x = x, y = y, fill = mirna_mature_id),
    shape = 21,
    size = 7.4,
    color = "white",
    stroke = 0.55
  ) +
  geom_text(
    data = miRNA_nodes,
    aes(x = x - 0.055, y = y, label = mirna_mature_id),
    hjust = 1,
    size = 3.3,
    fontface = "bold",
    color = "#111827"
  ) +
  scale_color_manual(values = candidate_palette, guide = "none") +
  scale_fill_manual(values = candidate_palette, guide = "none") +
  scale_size_manual(values = c("FALSE" = 2.7, "TRUE" = 3.5), guide = "none") +
  coord_cartesian(xlim = c(-0.52, 1.48), ylim = c(0.35, 3.65), clip = "off") +
  labs(
    title = "B  Compact anti-correlated target network",
    subtitle = "A readable subset of target-supported anti-correlated genes is shown"
  ) +
  theme_pub(base_size = 10) +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank()
  )

gene_strip <- lapply(c("hsa-miR-1271-5p", "hsa-let-7e-5p", "hsa-miR-146b-3p"), function(miR) {
  sub <- network_selected[as.character(network_selected$.__miRNA) == miR, , drop = FALSE]
  genes <- paste(sub$.__gene, collapse = ", ")

  role <- if (miR %in% c("hsa-miR-1271-5p", "hsa-let-7e-5p")) {
    "co-priority candidate"
  } else {
    "conditional candidate"
  }

  data.frame(
    mirna_mature_id = miR,
    role = role,
    displayed_genes = wrap_label(genes, width = 58),
    stringsAsFactors = FALSE
  )
})

gene_strip <- do.call(rbind, gene_strip)
gene_strip$y <- rev(seq_len(nrow(gene_strip)))

panel_C <- ggplot(gene_strip, aes(y = y)) +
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
    aes(x = 0.98, label = displayed_genes),
    hjust = 1,
    size = 2.85,
    color = "#111827",
    lineheight = 0.95
  ) +
  scale_fill_manual(values = candidate_palette, guide = "none") +
  coord_cartesian(xlim = c(0, 1), ylim = c(0.35, 3.65), clip = "off") +
  labs(
    title = "C  Displayed target genes",
    subtitle = "Selected genes summarize the readable network view"
  ) +
  theme_pub(base_size = 10) +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank()
  )

boundary_dat <- data.frame(
  item = c(
    "Target support",
    "Anti-correlation",
    "miR-146b-3p",
    "Interpretation"
  ),
  status = c(
    "evidence layer, not causal proof",
    "directionally compatible target context",
    "limited target breadth",
    "candidate prioritization only"
  ),
  class = c(
    "boundary",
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
    size = 3.3,
    fontface = "bold",
    color = "#111827"
  ) +
  geom_text(
    aes(x = 0.955, label = status),
    hjust = 1,
    size = 3.0,
    color = "#111827"
  ) +
  scale_fill_manual(values = boundary_palette, guide = "none") +
  coord_cartesian(xlim = c(0, 1), ylim = c(0.35, 4.65), clip = "off") +
  labs(
    title = "D  Interpretation boundaries",
    subtitle = "Network evidence supports prioritization but does not establish direct regulation"
  ) +
  theme_pub(base_size = 10) +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank()
  )

top_row <- panel_A + panel_B + plot_layout(widths = c(1.05, 1.45))
bottom_row <- panel_C + panel_D + plot_layout(widths = c(1.35, 1))

figure3 <- (top_row / bottom_row) +
  plot_layout(heights = c(1.32, 0.82)) +
  plot_annotation(
    title = "Figure 3. Target-supported anti-correlated miRNA–mRNA candidate network",
    subtitle = paste(
      "Target evidence distinguishes two broad-support co-priority candidates from a narrower conditional candidate",
      "while avoiding causal or validation claims."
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
output_records[["A"]] <- save_plot_pair(panel_A, "Figure3_panelA_target_support_gradient_v2", 5.7, 4.5)
output_records[["B"]] <- save_plot_pair(panel_B, "Figure3_panelB_compact_target_network_v2", 7.7, 4.5)
output_records[["C"]] <- save_plot_pair(panel_C, "Figure3_panelC_displayed_target_genes_v2", 7.5, 3.0)
output_records[["D"]] <- save_plot_pair(panel_D, "Figure3_panelD_interpretation_boundaries_v2", 5.6, 3.0)

panel_export_manifest <- do.call(rbind, output_records)

multipanel_pdf <- file.path(fig_main_dir, "Figure3_multipanel_v2.pdf")
multipanel_png <- file.path(fig_main_dir, "Figure3_multipanel_v2.png")

pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf

ggplot2::ggsave(
  filename = multipanel_pdf,
  plot = figure3,
  width = 13.4,
  height = 8.0,
  units = "in",
  device = pdf_device,
  bg = "white",
  limitsize = FALSE
)

ggplot2::ggsave(
  filename = multipanel_png,
  plot = figure3,
  width = 13.4,
  height = 8.0,
  units = "in",
  dpi = 600,
  bg = "white",
  limitsize = FALSE
)

figure_manifest <- rbind(
  data.frame(
    file_base = "Figure3_multipanel_v2",
    pdf_path = multipanel_pdf,
    png_path = multipanel_png,
    width_in = 13.4,
    height_in = 8.0,
    dpi = 600,
    stringsAsFactors = FALSE
  ),
  panel_export_manifest
)

source_data_out <- file.path(manuscript_dir, "Figure3_source_data_v2.csv")

source_data_flat <- rbind(
  data.frame(
    panel = "A",
    variable_1 = support_long$mirna_mature_id,
    variable_2 = as.character(support_long$support_type),
    value = as.character(support_long$count),
    label = as.character(support_long$count),
    stringsAsFactors = FALSE
  ),
  data.frame(
    panel = "B",
    variable_1 = network_dat$mirna_mature_id,
    variable_2 = network_dat$gene_symbol,
    value = as.character(network_dat$score),
    label = as.character(network_dat$strict_target),
    stringsAsFactors = FALSE
  ),
  data.frame(
    panel = "C",
    variable_1 = gene_strip$mirna_mature_id,
    variable_2 = gene_strip$role,
    value = gene_strip$displayed_genes,
    label = gene_strip$displayed_genes,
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

manifest_out <- file.path(manuscript_dir, "Figure3_export_manifest_v2.csv")
utils::write.csv(figure_manifest, manifest_out, row.names = FALSE)

build_report <- data.frame(
  figure_id = "Figure 3",
  figure_version = "v2",
  timestamp = as.character(Sys.time()),
  project_root = project_root,
  multipanel_pdf = multipanel_pdf,
  multipanel_png = multipanel_png,
  n_individual_panels_exported = nrow(panel_export_manifest),
  n_candidate_miRNAs = length(expected_panel),
  n_target_pairs_available = nrow(target_pairs),
  n_genes_displayed_in_network = length(unique(network_dat$gene_symbol)),
  n_genes_displayed_for_let7e = sum(network_dat$mirna_mature_id == "hsa-let-7e-5p"),
  n_genes_displayed_for_miR1271 = sum(network_dat$mirna_mature_id == "hsa-miR-1271-5p"),
  n_genes_displayed_for_miR146b = sum(network_dat$mirna_mature_id == "hsa-miR-146b-3p"),
  manuscript_facing_language = TRUE,
  internal_process_terms_in_plot = FALSE,
  evidence_boundary = paste(
    "Figure presents target-supported anti-correlated context.",
    "It does not claim causal regulation, direct repression, diagnostic validation, or therapeutic mechanism."
  ),
  status = "ready_for_visual_review",
  stringsAsFactors = FALSE
)

build_report_out <- file.path(manuscript_dir, "Figure3_build_report_v2.csv")
utils::write.csv(build_report, build_report_out, row.names = FALSE)
