options(stringsAsFactors = FALSE)

required_pkgs <- c(
  "here",
  "AnnotationDbi",
  "org.Hs.eg.db"
)

missing_required <- required_pkgs[
  !vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_required) > 0) {
  stop(
    "Missing required package(s): ",
    paste(missing_required, collapse = ", "),
    "\nInstall them before running this script."
  )
}

optional_pkgs <- c(
  "clusterProfiler",
  "ReactomePA",
  "msigdbr"
)

optional_available <- vapply(
  optional_pkgs,
  requireNamespace,
  logical(1),
  quietly = TRUE
)

project_root <- here::here()

pathway_dir <- file.path(project_root, "results", "tables", "pathway")
log_dir     <- file.path(project_root, "logs")

dir.create(pathway_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

log_file <- file.path(log_dir, "run_clean_target_enrichment_v1.txt")

sink(log_file, split = TRUE)
on.exit({
  sink()
}, add = TRUE)

MIN_TARGET_GENES_FOR_ORA <- 10
MIN_GS_SIZE <- 10
MAX_GS_SIZE <- 500
PVALUE_CUTOFF <- 1
QVALUE_CUTOFF <- 1

expected_panel <- c(
  "hsa-miR-1271-5p",
  "hsa-let-7e-5p",
  "hsa-miR-146b-3p"
)

primary_candidates <- c(
  "hsa-miR-1271-5p",
  "hsa-let-7e-5p"
)

low_input_candidate <- "hsa-miR-146b-3p"

relevance_regex <- paste(
  c(
    "insulin",
    "glucose",
    "glycol",
    "gluconeogenesis",
    "metabolic",
    "metabolism",
    "lipid",
    "fatty acid",
    "adip",
    "PPAR",
    "AMPK",
    "mTOR",
    "PI3K",
    "AKT",
    "TNF",
    "interleukin",
    "IL-",
    "cytokine",
    "chemokine",
    "NF-kappa",
    "NF-kB",
    "Toll",
    "TLR",
    "inflamm",
    "immune",
    "macrophage",
    "monocyte",
    "endothelial",
    "vascular",
    "angiogen",
    "hypoxia",
    "oxidative",
    "ER stress",
    "unfolded protein",
    "apoptosis",
    "stress",
    "pancreatic",
    "beta cell",
    "secretion",
    "growth factor",
    "MAPK",
    "JAK",
    "STAT",
    "TGF",
    "small GTPase",
    "Rho",
    "Ras",
    "RNA",
    "protein turnover",
    "ubiquitin",
    "autophagy"
  ),
  collapse = "|"
)

safe_read_csv <- function(rel_path) {
  abs_path <- file.path(project_root, rel_path)

  if (!file.exists(abs_path)) {
    stop("Required input file is missing: ", rel_path)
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
    stop("Could not read input file: ", rel_path, "\nError: ", conditionMessage(dat))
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

find_first_col <- function(dat, candidates) {
  hit <- candidates[candidates %in% colnames(dat)]
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

collapse_values <- function(x, max_n = 30) {
  x <- unique(clean_chr(x))
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA_character_)
  if (length(x) > max_n) {
    return(paste0(paste(head(x, max_n), collapse = "; "), "; ..."))
  }
  paste(x, collapse = "; ")
}

safe_num <- function(x) {
  suppressWarnings(as.numeric(x))
}

map_symbols_to_entrez <- function(symbols) {
  symbols <- unique(clean_gene_symbol(symbols))
  symbols <- symbols[!is.na(symbols)]

  if (length(symbols) == 0) {
    return(data.frame(
      SYMBOL = character(0),
      ENTREZID = character(0),
      stringsAsFactors = FALSE
    ))
  }

  mapped <- tryCatch(
    AnnotationDbi::select(
      org.Hs.eg.db::org.Hs.eg.db,
      keys = symbols,
      keytype = "SYMBOL",
      columns = c("SYMBOL", "ENTREZID")
    ),
    error = function(e) e
  )

  if (inherits(mapped, "error")) {
    stop("SYMBOL-to-ENTREZ mapping failed: ", conditionMessage(mapped))
  }

  mapped <- mapped[!is.na(mapped$SYMBOL) & !is.na(mapped$ENTREZID), , drop = FALSE]
  mapped$SYMBOL <- clean_gene_symbol(mapped$SYMBOL)
  mapped$ENTREZID <- clean_chr(mapped$ENTREZID)
  mapped <- unique(mapped[, c("SYMBOL", "ENTREZID"), drop = FALSE])

  mapped
}

map_entrez_to_symbol <- function(entrez_ids) {
  entrez_ids <- unique(clean_chr(entrez_ids))
  entrez_ids <- entrez_ids[!is.na(entrez_ids)]

  if (length(entrez_ids) == 0) {
    return(data.frame(
      ENTREZID = character(0),
      SYMBOL = character(0),
      stringsAsFactors = FALSE
    ))
  }

  mapped <- tryCatch(
    AnnotationDbi::select(
      org.Hs.eg.db::org.Hs.eg.db,
      keys = entrez_ids,
      keytype = "ENTREZID",
      columns = c("ENTREZID", "SYMBOL")
    ),
    error = function(e) e
  )

  if (inherits(mapped, "error")) {
    return(data.frame(
      ENTREZID = character(0),
      SYMBOL = character(0),
      stringsAsFactors = FALSE
    ))
  }

  mapped <- mapped[!is.na(mapped$ENTREZID) & !is.na(mapped$SYMBOL), , drop = FALSE]
  mapped$ENTREZID <- clean_chr(mapped$ENTREZID)
  mapped$SYMBOL <- clean_gene_symbol(mapped$SYMBOL)
  mapped <- unique(mapped[, c("ENTREZID", "SYMBOL"), drop = FALSE])

  mapped
}

first_symbol_by_entrez <- function(map_df) {
  if (nrow(map_df) == 0) return(setNames(character(0), character(0)))

  split_symbols <- split(map_df$SYMBOL, map_df$ENTREZID)
  first_symbols <- vapply(split_symbols, function(z) unique(z)[1], character(1))

  first_symbols
}

parse_gene_id_to_symbols <- function(gene_id_string, entrez_to_symbol_vec, id_type = "ENTREZID") {
  if (is.na(gene_id_string) || !nzchar(gene_id_string)) return(NA_character_)

  ids <- unlist(strsplit(as.character(gene_id_string), "/", fixed = TRUE))
  ids <- clean_chr(ids)
  ids <- ids[!is.na(ids)]

  if (length(ids) == 0) return(NA_character_)

  if (id_type == "SYMBOL") {
    return(paste(unique(ids), collapse = "/"))
  }

  syms <- unname(entrez_to_symbol_vec[ids])
  syms <- syms[!is.na(syms)]
  if (length(syms) == 0) return(NA_character_)

  paste(unique(syms), collapse = "/")
}

empty_enrichment_table <- function(database_name) {
  data.frame(
    database = character(0),
    target_set = character(0),
    target_set_label = character(0),
    candidate_context = character(0),
    input_gene_id_type = character(0),
    n_input_symbols = integer(0),
    n_input_mappable_ids = integer(0),
    skipped = logical(0),
    skip_reason = character(0),
    ID = character(0),
    Description = character(0),
    GeneRatio = character(0),
    BgRatio = character(0),
    pvalue = numeric(0),
    p.adjust = numeric(0),
    qvalue = numeric(0),
    geneID = character(0),
    Count = integer(0),
    gene_symbols_in_term = character(0),
    relevance_keyword_flag = logical(0),
    source_error = character(0),
    stringsAsFactors = FALSE
  )
}

standardize_enrichment_df <- function(
    enr_obj,
    database_name,
    target_set,
    target_set_label,
    candidate_context,
    input_gene_id_type,
    n_input_symbols,
    n_input_mappable_ids,
    entrez_to_symbol_vec,
    source_error = NA_character_
) {
  if (inherits(enr_obj, "error")) {
    out <- empty_enrichment_table(database_name)
    out <- rbind(
      out,
      data.frame(
        database = database_name,
        target_set = target_set,
        target_set_label = target_set_label,
        candidate_context = candidate_context,
        input_gene_id_type = input_gene_id_type,
        n_input_symbols = n_input_symbols,
        n_input_mappable_ids = n_input_mappable_ids,
        skipped = TRUE,
        skip_reason = "enrichment_function_error",
        ID = NA_character_,
        Description = NA_character_,
        GeneRatio = NA_character_,
        BgRatio = NA_character_,
        pvalue = NA_real_,
        p.adjust = NA_real_,
        qvalue = NA_real_,
        geneID = NA_character_,
        Count = NA_integer_,
        gene_symbols_in_term = NA_character_,
        relevance_keyword_flag = FALSE,
        source_error = conditionMessage(enr_obj),
        stringsAsFactors = FALSE
      )
    )
    return(out)
  }

  dat <- tryCatch(
    as.data.frame(enr_obj),
    error = function(e) e
  )

  if (inherits(dat, "error") || nrow(dat) == 0) {
    out <- empty_enrichment_table(database_name)
    out <- rbind(
      out,
      data.frame(
        database = database_name,
        target_set = target_set,
        target_set_label = target_set_label,
        candidate_context = candidate_context,
        input_gene_id_type = input_gene_id_type,
        n_input_symbols = n_input_symbols,
        n_input_mappable_ids = n_input_mappable_ids,
        skipped = FALSE,
        skip_reason = NA_character_,
        ID = NA_character_,
        Description = NA_character_,
        GeneRatio = NA_character_,
        BgRatio = NA_character_,
        pvalue = NA_real_,
        p.adjust = NA_real_,
        qvalue = NA_real_,
        geneID = NA_character_,
        Count = 0L,
        gene_symbols_in_term = NA_character_,
        relevance_keyword_flag = FALSE,
        source_error = source_error,
        stringsAsFactors = FALSE
      )
    )
    return(out)
  }

  required_cols <- c("ID", "Description", "GeneRatio", "BgRatio", "pvalue", "p.adjust", "qvalue", "geneID", "Count")
  for (cc in required_cols) {
    if (!cc %in% colnames(dat)) {
      dat[[cc]] <- NA
    }
  }

  dat$database <- database_name
  dat$target_set <- target_set
  dat$target_set_label <- target_set_label
  dat$candidate_context <- candidate_context
  dat$input_gene_id_type <- input_gene_id_type
  dat$n_input_symbols <- n_input_symbols
  dat$n_input_mappable_ids <- n_input_mappable_ids
  dat$skipped <- FALSE
  dat$skip_reason <- NA_character_
  dat$source_error <- source_error

  dat$gene_symbols_in_term <- vapply(
    dat$geneID,
    parse_gene_id_to_symbols,
    character(1),
    entrez_to_symbol_vec = entrez_to_symbol_vec,
    id_type = input_gene_id_type
  )

  dat$relevance_keyword_flag <- grepl(
    relevance_regex,
    dat$Description,
    ignore.case = TRUE
  )

  dat <- dat[, c(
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
  ), drop = FALSE]

  dat
}

make_skipped_row <- function(
    database_name,
    target_set,
    target_set_label,
    candidate_context,
    input_gene_id_type,
    n_input_symbols,
    n_input_mappable_ids,
    skip_reason
) {
  data.frame(
    database = database_name,
    target_set = target_set,
    target_set_label = target_set_label,
    candidate_context = candidate_context,
    input_gene_id_type = input_gene_id_type,
    n_input_symbols = n_input_symbols,
    n_input_mappable_ids = n_input_mappable_ids,
    skipped = TRUE,
    skip_reason = skip_reason,
    ID = NA_character_,
    Description = NA_character_,
    GeneRatio = NA_character_,
    BgRatio = NA_character_,
    pvalue = NA_real_,
    p.adjust = NA_real_,
    qvalue = NA_real_,
    geneID = NA_character_,
    Count = NA_integer_,
    gene_symbols_in_term = NA_character_,
    relevance_keyword_flag = FALSE,
    source_error = NA_character_,
    stringsAsFactors = FALSE
  )
}

safe_msigdb_hallmark <- function() {
  if (!requireNamespace("msigdbr", quietly = TRUE)) {
    return(NULL)
  }

  msig <- tryCatch(
    msigdbr::msigdbr(
      species = "Homo sapiens",
      collection = "H"
    ),
    error = function(e1) {
      tryCatch(
        msigdbr::msigdbr(
          species = "Homo sapiens",
          category = "H"
        ),
        error = function(e2) e2
      )
    }
  )

  if (inherits(msig, "error")) {
    return(msig)
  }

  msig
}

get_msig_symbol_col <- function(msig) {
  candidates <- c("gene_symbol", "gs_gene_symbol", "human_gene_symbol")
  hit <- candidates[candidates %in% colnames(msig)]
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

get_msig_set_col <- function(msig) {
  candidates <- c("gs_name", "geneset", "term", "pathway")
  hit <- candidates[candidates %in% colnames(msig)]
  if (length(hit) == 0) return(NA_character_)
  hit[1]
}

target_pairs_rel <- "results/tables/integration/clean_T2D_miRNA_mRNA_anticorrelated_target_pairs_current_meta.csv"
mRNA_core_rel    <- "results/tables/meta/clean_T2D_mRNA_meta_by_gene_CORE.csv"

target_pairs <- safe_read_csv(target_pairs_rel)
mRNA_core <- safe_read_csv(mRNA_core_rel)

target_mir_col <- find_first_col(
  target_pairs,
  c("mirna_mature_id", "miRNA", "miRNA_ID", "mirna", "mature_miRNA", "mature_id")
)

target_gene_col <- find_first_col(
  target_pairs,
  c("gene_symbol_clean", "gene_symbol", "gene", "symbol", "HGNC_symbol")
)

mRNA_gene_col <- find_first_col(
  mRNA_core,
  c("gene_symbol_clean", "gene_symbol", "gene", "symbol", "HGNC_symbol")
)

if (is.na(target_mir_col)) {
  stop("Could not detect miRNA column in target-pair table.")
}

if (is.na(target_gene_col)) {
  stop("Could not detect gene-symbol column in target-pair table.")
}

if (is.na(mRNA_gene_col)) {
  stop("Could not detect gene-symbol column in mRNA core meta table.")
}

target_pairs[[target_mir_col]] <- clean_chr(target_pairs[[target_mir_col]])
target_pairs[[target_gene_col]] <- clean_gene_symbol(target_pairs[[target_gene_col]])
mRNA_core[[mRNA_gene_col]] <- clean_gene_symbol(mRNA_core[[mRNA_gene_col]])

target_pairs <- target_pairs[
  !is.na(target_pairs[[target_mir_col]]) &
    !is.na(target_pairs[[target_gene_col]]),
  ,
  drop = FALSE
]

mRNA_core <- mRNA_core[
  !is.na(mRNA_core[[mRNA_gene_col]]),
  ,
  drop = FALSE
]

universe_symbols <- unique(mRNA_core[[mRNA_gene_col]])
target_symbols_all <- unique(target_pairs[[target_gene_col]])

universe_map <- map_symbols_to_entrez(universe_symbols)
target_map <- map_symbols_to_entrez(target_symbols_all)

universe_entrez <- unique(universe_map$ENTREZID)
target_entrez_all <- unique(target_map$ENTREZID)

entrez_symbol_map <- map_entrez_to_symbol(unique(c(universe_entrez, target_entrez_all)))
entrez_to_symbol_vec <- first_symbol_by_entrez(entrez_symbol_map)

if (length(universe_entrez) < 1000) {
  stop("Mapped universe is too small for defensible ORA: ", length(universe_entrez))
}

if (length(target_entrez_all) < 50) {
  stop("Mapped target gene set is too small for global enrichment: ", length(target_entrez_all))
}

target_pairs_mapped <- merge(
  target_pairs,
  target_map,
  by.x = target_gene_col,
  by.y = "SYMBOL",
  all.x = FALSE,
  all.y = FALSE
)

colnames(target_pairs_mapped)[colnames(target_pairs_mapped) == target_gene_col] <- "gene_symbol_clean"
colnames(target_pairs_mapped)[colnames(target_pairs_mapped) == target_mir_col] <- "mirna_mature_id"

make_target_set <- function(set_id, set_label, candidate_context, mirnas) {
  sub <- target_pairs_mapped[
    target_pairs_mapped$mirna_mature_id %in% mirnas,
    ,
    drop = FALSE
  ]

  symbols <- unique(sub$gene_symbol_clean)
  entrez <- unique(sub$ENTREZID)

  data.frame(
    target_set = set_id,
    target_set_label = set_label,
    candidate_context = candidate_context,
    mirnas_included = paste(mirnas, collapse = "; "),
    n_input_symbols = length(symbols),
    n_input_entrez = length(entrez),
    input_symbols = paste(symbols, collapse = "; "),
    input_entrez = paste(entrez, collapse = "; "),
    stringsAsFactors = FALSE
  )
}

target_sets <- rbind(
  make_target_set(
    set_id = "all_panel_combined",
    set_label = "All three provisional panel miRNAs combined",
    candidate_context = "combined_panel",
    mirnas = expected_panel
  ),
  make_target_set(
    set_id = "primary_core_combined",
    set_label = "Primary core candidates combined: miR-1271-5p + let-7e-5p",
    candidate_context = "primary_core_without_low_input_miR146b",
    mirnas = primary_candidates
  ),
  make_target_set(
    set_id = "hsa_miR_1271_5p",
    set_label = "hsa-miR-1271-5p anti-correlated targets",
    candidate_context = "single_candidate_primary_anchor",
    mirnas = "hsa-miR-1271-5p"
  ),
  make_target_set(
    set_id = "hsa_let_7e_5p",
    set_label = "hsa-let-7e-5p anti-correlated targets",
    candidate_context = "single_candidate_high_support_with_specificity_caution",
    mirnas = "hsa-let-7e-5p"
  ),
  make_target_set(
    set_id = "hsa_miR_146b_3p",
    set_label = "hsa-miR-146b-3p anti-correlated targets",
    candidate_context = "single_candidate_low_input_conditional",
    mirnas = "hsa-miR-146b-3p"
  )
)

hallmark_term2gene <- NULL
hallmark_error <- NA_character_

if (isTRUE(optional_available["msigdbr"])) {
  msig <- safe_msigdb_hallmark()

  if (inherits(msig, "error")) {
    hallmark_error <- conditionMessage(msig)
  } else if (!is.null(msig)) {
    set_col <- get_msig_set_col(msig)
    symbol_col <- get_msig_symbol_col(msig)

    if (is.na(set_col) || is.na(symbol_col)) {
      hallmark_error <- paste0(
        "Could not detect Hallmark set/symbol columns in msigdbr output. Columns: ",
        paste(colnames(msig), collapse = "; ")
      )
    } else {
      hallmark_term2gene <- unique(data.frame(
        term = as.character(msig[[set_col]]),
        gene = clean_gene_symbol(msig[[symbol_col]]),
        stringsAsFactors = FALSE
      ))

      hallmark_term2gene <- hallmark_term2gene[
        !is.na(hallmark_term2gene$term) &
          !is.na(hallmark_term2gene$gene),
        ,
        drop = FALSE
      ]
    }
  }
} else {
  hallmark_error <- "msigdbr_not_available"
}

run_go_bp <- function(entrez_ids, target_set_row) {
  if (!isTRUE(optional_available["clusterProfiler"])) {
    return(make_skipped_row(
      "GO_BP",
      target_set_row$target_set,
      target_set_row$target_set_label,
      target_set_row$candidate_context,
      "ENTREZID",
      target_set_row$n_input_symbols,
      length(entrez_ids),
      "clusterProfiler_not_available"
    ))
  }

  if (length(entrez_ids) < MIN_TARGET_GENES_FOR_ORA) {
    return(make_skipped_row(
      "GO_BP",
      target_set_row$target_set,
      target_set_row$target_set_label,
      target_set_row$candidate_context,
      "ENTREZID",
      target_set_row$n_input_symbols,
      length(entrez_ids),
      paste0("input_entrez_below_minimum_", MIN_TARGET_GENES_FOR_ORA)
    ))
  }

  enr <- tryCatch(
    clusterProfiler::enrichGO(
      gene = entrez_ids,
      universe = universe_entrez,
      OrgDb = org.Hs.eg.db::org.Hs.eg.db,
      keyType = "ENTREZID",
      ont = "BP",
      pAdjustMethod = "BH",
      pvalueCutoff = PVALUE_CUTOFF,
      qvalueCutoff = QVALUE_CUTOFF,
      minGSSize = MIN_GS_SIZE,
      maxGSSize = MAX_GS_SIZE,
      readable = FALSE
    ),
    error = function(e) e
  )

  standardize_enrichment_df(
    enr,
    "GO_BP",
    target_set_row$target_set,
    target_set_row$target_set_label,
    target_set_row$candidate_context,
    "ENTREZID",
    target_set_row$n_input_symbols,
    length(entrez_ids),
    entrez_to_symbol_vec
  )
}

run_kegg <- function(entrez_ids, target_set_row) {
  if (!isTRUE(optional_available["clusterProfiler"])) {
    return(make_skipped_row(
      "KEGG",
      target_set_row$target_set,
      target_set_row$target_set_label,
      target_set_row$candidate_context,
      "ENTREZID",
      target_set_row$n_input_symbols,
      length(entrez_ids),
      "clusterProfiler_not_available"
    ))
  }

  if (length(entrez_ids) < MIN_TARGET_GENES_FOR_ORA) {
    return(make_skipped_row(
      "KEGG",
      target_set_row$target_set,
      target_set_row$target_set_label,
      target_set_row$candidate_context,
      "ENTREZID",
      target_set_row$n_input_symbols,
      length(entrez_ids),
      paste0("input_entrez_below_minimum_", MIN_TARGET_GENES_FOR_ORA)
    ))
  }

  enr <- tryCatch(
    clusterProfiler::enrichKEGG(
      gene = entrez_ids,
      universe = universe_entrez,
      organism = "hsa",
      keyType = "kegg",
      pAdjustMethod = "BH",
      pvalueCutoff = PVALUE_CUTOFF,
      qvalueCutoff = QVALUE_CUTOFF,
      minGSSize = MIN_GS_SIZE,
      maxGSSize = MAX_GS_SIZE
    ),
    error = function(e) e
  )

  standardize_enrichment_df(
    enr,
    "KEGG",
    target_set_row$target_set,
    target_set_row$target_set_label,
    target_set_row$candidate_context,
    "ENTREZID",
    target_set_row$n_input_symbols,
    length(entrez_ids),
    entrez_to_symbol_vec
  )
}

run_reactome <- function(entrez_ids, target_set_row) {
  if (!isTRUE(optional_available["ReactomePA"])) {
    return(make_skipped_row(
      "Reactome",
      target_set_row$target_set,
      target_set_row$target_set_label,
      target_set_row$candidate_context,
      "ENTREZID",
      target_set_row$n_input_symbols,
      length(entrez_ids),
      "ReactomePA_not_available"
    ))
  }

  if (length(entrez_ids) < MIN_TARGET_GENES_FOR_ORA) {
    return(make_skipped_row(
      "Reactome",
      target_set_row$target_set,
      target_set_row$target_set_label,
      target_set_row$candidate_context,
      "ENTREZID",
      target_set_row$n_input_symbols,
      length(entrez_ids),
      paste0("input_entrez_below_minimum_", MIN_TARGET_GENES_FOR_ORA)
    ))
  }

  enr <- tryCatch(
    ReactomePA::enrichPathway(
      gene = entrez_ids,
      universe = universe_entrez,
      organism = "human",
      pAdjustMethod = "BH",
      pvalueCutoff = PVALUE_CUTOFF,
      qvalueCutoff = QVALUE_CUTOFF,
      minGSSize = MIN_GS_SIZE,
      maxGSSize = MAX_GS_SIZE,
      readable = FALSE
    ),
    error = function(e) e
  )

  standardize_enrichment_df(
    enr,
    "Reactome",
    target_set_row$target_set,
    target_set_row$target_set_label,
    target_set_row$candidate_context,
    "ENTREZID",
    target_set_row$n_input_symbols,
    length(entrez_ids),
    entrez_to_symbol_vec
  )
}

run_hallmark <- function(symbols, target_set_row) {
  if (!isTRUE(optional_available["msigdbr"])) {
    return(make_skipped_row(
      "Hallmark",
      target_set_row$target_set,
      target_set_row$target_set_label,
      target_set_row$candidate_context,
      "SYMBOL",
      target_set_row$n_input_symbols,
      length(symbols),
      "msigdbr_not_available"
    ))
  }

  if (is.null(hallmark_term2gene) || nrow(hallmark_term2gene) == 0) {
    return(make_skipped_row(
      "Hallmark",
      target_set_row$target_set,
      target_set_row$target_set_label,
      target_set_row$candidate_context,
      "SYMBOL",
      target_set_row$n_input_symbols,
      length(symbols),
      paste0("hallmark_TERM2GENE_unavailable: ", hallmark_error)
    ))
  }

  if (length(symbols) < MIN_TARGET_GENES_FOR_ORA) {
    return(make_skipped_row(
      "Hallmark",
      target_set_row$target_set,
      target_set_row$target_set_label,
      target_set_row$candidate_context,
      "SYMBOL",
      target_set_row$n_input_symbols,
      length(symbols),
      paste0("input_symbols_below_minimum_", MIN_TARGET_GENES_FOR_ORA)
    ))
  }

  universe_symbols_mappable <- unique(universe_map$SYMBOL)

  enr <- tryCatch(
    clusterProfiler::enricher(
      gene = symbols,
      universe = universe_symbols_mappable,
      TERM2GENE = hallmark_term2gene,
      pAdjustMethod = "BH",
      pvalueCutoff = PVALUE_CUTOFF,
      qvalueCutoff = QVALUE_CUTOFF,
      minGSSize = MIN_GS_SIZE,
      maxGSSize = MAX_GS_SIZE
    ),
    error = function(e) e
  )

  standardize_enrichment_df(
    enr,
    "Hallmark",
    target_set_row$target_set,
    target_set_row$target_set_label,
    target_set_row$candidate_context,
    "SYMBOL",
    target_set_row$n_input_symbols,
    length(symbols),
    entrez_to_symbol_vec = setNames(character(0), character(0))
  )
}

go_list <- list()
kegg_list <- list()
reactome_list <- list()
hallmark_list <- list()

for (i in seq_len(nrow(target_sets))) {
  row <- target_sets[i, , drop = FALSE]

  symbols <- unlist(strsplit(row$input_symbols, "; ", fixed = TRUE))
  symbols <- clean_gene_symbol(symbols)
  symbols <- symbols[!is.na(symbols)]

  entrez <- unlist(strsplit(row$input_entrez, "; ", fixed = TRUE))
  entrez <- clean_chr(entrez)
  entrez <- entrez[!is.na(entrez)]

  go_list[[row$target_set]] <- run_go_bp(entrez, row)
  kegg_list[[row$target_set]] <- run_kegg(entrez, row)
  reactome_list[[row$target_set]] <- run_reactome(entrez, row)
  hallmark_list[[row$target_set]] <- run_hallmark(symbols, row)
}

go_df <- do.call(rbind, go_list)
kegg_df <- do.call(rbind, kegg_list)
reactome_df <- do.call(rbind, reactome_list)
hallmark_df <- do.call(rbind, hallmark_list)

summarise_enrichment <- function(dat, database_name) {
  if (is.null(dat) || nrow(dat) == 0) {
    return(data.frame(
      database = database_name,
      target_set = NA_character_,
      candidate_context = NA_character_,
      n_input_symbols = NA_integer_,
      n_input_mappable_ids = NA_integer_,
      n_rows = 0L,
      n_tested_terms = 0L,
      n_skipped_rows = 0L,
      n_terms_padj_le_0_25 = 0L,
      n_terms_padj_le_0_10 = 0L,
      n_terms_padj_le_0_05 = 0L,
      n_relevance_terms_padj_le_0_25 = 0L,
      n_relevance_terms_padj_le_0_10 = 0L,
      top_term = NA_character_,
      top_p_adjust = NA_real_,
      status = "no_rows",
      stringsAsFactors = FALSE
    ))
  }

  target_sets_unique <- unique(dat$target_set)

  out <- lapply(target_sets_unique, function(ts) {
    sub <- dat[dat$target_set == ts, , drop = FALSE]

    tested <- sub[
      sub$skipped == FALSE &
        !is.na(sub$ID) &
        !is.na(sub$p.adjust),
      ,
      drop = FALSE
    ]

    tested <- tested[order(tested$p.adjust, tested$pvalue), , drop = FALSE]

    n_p25 <- sum(tested$p.adjust <= 0.25, na.rm = TRUE)
    n_p10 <- sum(tested$p.adjust <= 0.10, na.rm = TRUE)
    n_p05 <- sum(tested$p.adjust <= 0.05, na.rm = TRUE)

    n_rel25 <- sum(tested$p.adjust <= 0.25 & tested$relevance_keyword_flag, na.rm = TRUE)
    n_rel10 <- sum(tested$p.adjust <= 0.10 & tested$relevance_keyword_flag, na.rm = TRUE)

    status <- "no_significant_terms"

    if (any(sub$skipped, na.rm = TRUE) && nrow(tested) == 0) {
      status <- paste0("skipped: ", collapse_values(sub$skip_reason))
    } else if (n_p10 > 0 && n_rel10 > 0) {
      status <- "strong_relevant_signal_q_le_0.10"
    } else if (n_p25 > 0 && n_rel25 > 0) {
      status <- "moderate_relevant_signal_q_le_0.25"
    } else if (n_p10 > 0) {
      status <- "statistical_signal_q_le_0.10_but_relevance_needs_review"
    } else if (n_p25 > 0) {
      status <- "weak_signal_q_le_0.25_needs_review"
    }

    data.frame(
      database = database_name,
      target_set = ts,
      candidate_context = unique(sub$candidate_context)[1],
      n_input_symbols = unique(sub$n_input_symbols)[1],
      n_input_mappable_ids = unique(sub$n_input_mappable_ids)[1],
      n_rows = nrow(sub),
      n_tested_terms = nrow(tested),
      n_skipped_rows = sum(sub$skipped, na.rm = TRUE),
      n_terms_padj_le_0_25 = n_p25,
      n_terms_padj_le_0_10 = n_p10,
      n_terms_padj_le_0_05 = n_p05,
      n_relevance_terms_padj_le_0_25 = n_rel25,
      n_relevance_terms_padj_le_0_10 = n_rel10,
      top_term = ifelse(nrow(tested) > 0, tested$Description[1], NA_character_),
      top_p_adjust = ifelse(nrow(tested) > 0, tested$p.adjust[1], NA_real_),
      status = status,
      stringsAsFactors = FALSE
    )
  })

  do.call(rbind, out)
}

qc_by_db_set <- rbind(
  summarise_enrichment(go_df, "GO_BP"),
  summarise_enrichment(kegg_df, "KEGG"),
  summarise_enrichment(reactome_df, "Reactome"),
  summarise_enrichment(hallmark_df, "Hallmark")
)

primary_or_all <- qc_by_db_set[
  qc_by_db_set$target_set %in% c(
    "all_panel_combined",
    "primary_core_combined",
    "hsa_miR_1271_5p",
    "hsa_let_7e_5p"
  ),
  ,
  drop = FALSE
]

n_primary_relevant_q10 <- sum(primary_or_all$n_relevance_terms_padj_le_0_10, na.rm = TRUE)
n_primary_relevant_q25 <- sum(primary_or_all$n_relevance_terms_padj_le_0_25, na.rm = TRUE)
n_primary_any_q10 <- sum(primary_or_all$n_terms_padj_le_0_10, na.rm = TRUE)
n_primary_any_q25 <- sum(primary_or_all$n_terms_padj_le_0_25, na.rm = TRUE)

n_backend_errors_or_skips <- sum(
  grepl("^skipped:", qc_by_db_set$status),
  na.rm = TRUE
)

overall_reason <- character(0)

if (n_primary_relevant_q10 > 0) {
  overall_reason <- c(
    overall_reason,
    "primary_or_combined_target_sets_have_relevant_enrichment_terms_at_q_le_0.10"
  )
} else if (n_primary_relevant_q25 > 0) {
  overall_reason <- c(
    overall_reason,
    "primary_or_combined_target_sets_have_relevant_enrichment_terms_at_q_le_0.25_but_need_manual_review"
  )
} else if (n_primary_any_q10 > 0) {
  overall_reason <- c(
    overall_reason,
    "statistical_enrichment_exists_at_q_le_0.10_but_T2D_axis_relevance_needs_review"
  )
} else if (n_primary_any_q25 > 0) {
  overall_status <- "conditional_support_CURATED_AXIS_ANNOTATION_PREFERRED"
  overall_reason <- c(
    overall_reason,
    "weak_enrichment_exists_at_q_le_0.25_but_curated_axis_annotation_may_be_more_defensible"
  )
} else {
  overall_reason <- c(
    overall_reason,
    "no_defensible_ORA_signal_for_primary_or_combined_target_sets"
  )
}

overall_reason <- c(
  overall_reason,
  "hsa-miR-146b-3p_has_only_5_targets_and_should_not_be_interpreted_as_independent_enrichment_driver"
)

overall_qc <- data.frame(
  database = "OVERALL",
  target_set = "OVERALL",
  candidate_context = "OVERALL",
  n_input_symbols = NA_integer_,
  n_input_mappable_ids = NA_integer_,
  n_rows = nrow(qc_by_db_set),
  n_tested_terms = sum(qc_by_db_set$n_tested_terms, na.rm = TRUE),
  n_skipped_rows = sum(qc_by_db_set$n_skipped_rows, na.rm = TRUE),
  n_terms_padj_le_0_25 = sum(qc_by_db_set$n_terms_padj_le_0_25, na.rm = TRUE),
  n_terms_padj_le_0_10 = sum(qc_by_db_set$n_terms_padj_le_0_10, na.rm = TRUE),
  n_terms_padj_le_0_05 = sum(qc_by_db_set$n_terms_padj_le_0_05, na.rm = TRUE),
  n_relevance_terms_padj_le_0_25 = sum(qc_by_db_set$n_relevance_terms_padj_le_0_25, na.rm = TRUE),
  n_relevance_terms_padj_le_0_10 = sum(qc_by_db_set$n_relevance_terms_padj_le_0_10, na.rm = TRUE),
  top_term = NA_character_,
  top_p_adjust = NA_real_,
  status = overall_status,
  stringsAsFactors = FALSE
)

qc_out <- rbind(qc_by_db_set, overall_qc)
qc_out$overall_status <- overall_status
qc_out$overall_reason <- paste(unique(overall_reason), collapse = "; ")

all_enrich <- rbind(go_df, kegg_df, reactome_df, hallmark_df)

tested_all <- all_enrich[
  all_enrich$skipped == FALSE &
    !is.na(all_enrich$ID) &
    !is.na(all_enrich$p.adjust),
  ,
  drop = FALSE
]

if (nrow(tested_all) > 0) {
  tested_all <- tested_all[
    order(
      tested_all$database,
      tested_all$target_set,
      tested_all$p.adjust,
      tested_all$pvalue
    ),
    ,
    drop = FALSE
  ]

  top_terms_list <- list()
  key <- paste(tested_all$database, tested_all$target_set, sep = "___")
  for (kk in unique(key)) {
    sub <- tested_all[key == kk, , drop = FALSE]
    sub <- sub[order(sub$p.adjust, sub$pvalue), , drop = FALSE]
    top_terms_list[[kk]] <- head(sub, 15)
  }

  top_terms <- do.call(rbind, top_terms_list)
  rownames(top_terms) <- NULL
} else {
  top_terms <- empty_enrichment_table("combined")
}

go_out <- file.path(pathway_dir, "clean_T2D_target_GO_BP_enrichment_v1.csv")
kegg_out <- file.path(pathway_dir, "clean_T2D_target_KEGG_enrichment_v1.csv")
reactome_out <- file.path(pathway_dir, "clean_T2D_target_Reactome_enrichment_v1.csv")
hallmark_out <- file.path(pathway_dir, "clean_T2D_target_Hallmark_enrichment_v1.csv")
qc_file_out <- file.path(pathway_dir, "clean_T2D_target_enrichment_QC_v1.csv")
top_terms_out <- file.path(pathway_dir, "clean_T2D_target_enrichment_top_terms_for_review_v1.csv")
target_sets_out <- file.path(pathway_dir, "clean_T2D_target_enrichment_target_sets_v1.csv")

utils::write.csv(go_df, go_out, row.names = FALSE)
utils::write.csv(kegg_df, kegg_out, row.names = FALSE)
utils::write.csv(reactome_df, reactome_out, row.names = FALSE)
utils::write.csv(hallmark_df, hallmark_out, row.names = FALSE)
utils::write.csv(qc_out, qc_file_out, row.names = FALSE)
utils::write.csv(top_terms, top_terms_out, row.names = FALSE)
utils::write.csv(target_sets, target_sets_out, row.names = FALSE)

if (nrow(top_terms) > 0) {
  preview_cols <- c(
    "database",
    "target_set",
    "candidate_context",
    "Description",
    "p.adjust",
    "Count",
    "gene_symbols_in_term",
    "relevance_keyword_flag"
  )
  preview_cols <- preview_cols[preview_cols %in% colnames(top_terms)]
} else {
}
