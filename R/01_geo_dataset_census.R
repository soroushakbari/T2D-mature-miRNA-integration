library(tidyverse)
library(here)
library(rentrez)
library(readr)

root <- here::here()

search_terms <- tibble::tribble(
  ~category,                 ~data_layer, ~term,
  "human_T2D_miRNA_core",    "miRNA",
  '"Homo sapiens"[Organism] AND ("diabetes mellitus, type 2"[MeSH Terms] OR "type 2 diabetes"[All Fields] OR T2D[All Fields]) AND (microrna[All Fields] OR mirna[All Fields]) AND gse[ETYP]',

  "human_T2D_mRNA_core",     "mRNA",
  '"Homo sapiens"[Organism] AND ("diabetes mellitus, type 2"[MeSH Terms] OR "type 2 diabetes"[All Fields] OR T2D[All Fields]) AND ("expression profiling by array"[gdsType] OR "expression profiling by high throughput sequencing"[gdsType]) AND gse[ETYP]',

  "human_metformin_miRNA",   "miRNA",
  '"Homo sapiens"[Organism] AND metformin[All Fields] AND (microrna[All Fields] OR mirna[All Fields]) AND gse[ETYP]',

  "human_metformin_mRNA",    "mRNA",
  '"Homo sapiens"[Organism] AND metformin[All Fields] AND ("expression profiling by array"[gdsType] OR "expression profiling by high throughput sequencing"[gdsType]) AND gse[ETYP]',

  "MSC_EV_support",          "MSC/EV",
  '("mesenchymal stem cells"[All Fields] OR "mesenchymal stromal cells"[All Fields] OR MSC[All Fields]) AND (exosome[All Fields] OR "extracellular vesicle"[All Fields] OR EV[All Fields]) AND ("Homo sapiens"[Organism] OR "Mus musculus"[Organism] OR "Rattus norvegicus"[Organism]) AND gse[ETYP]'
)

safe_extract <- function(esums, field, n) {
  out <- tryCatch(
    rentrez::extract_from_esummary(esums, field),
    error = function(e) NULL
  )
  if (is.null(out)) {
    return(rep(NA_character_, n))
  }

  if (length(out) != n) {
    out2 <- rep(NA_character_, n)
    out2[seq_len(min(length(out), n))] <- as.character(out)
    return(out2)
  }
  as.character(out)
}

search_one_category <- function(category, data_layer, term, retmax = 200) {

  s <- rentrez::entrez_search(
    db     = "gds",
    term   = term,
    retmax = retmax
  )

  if (s$count == 0L || length(s$ids) == 0L) {
    return(tibble())
  }

  esums <- rentrez::entrez_summary(
    db = "gds",
    id = s$ids,
    always_return_list = TRUE
  )

  n_rec <- length(esums)

  titles     <- safe_extract(esums, "title",    n_rec)
  summaries  <- safe_extract(esums, "summary",  n_rec)
  gds_type   <- safe_extract(esums, "gdsType",  n_rec)
  n_samples  <- safe_extract(esums, "n_samples",n_rec)
  organism   <- safe_extract(esums, "taxon",    n_rec)
  accession  <- safe_extract(esums, "accession",n_rec)
  gse        <- safe_extract(esums, "gse",      n_rec)

  tibble(
    search_category = category,
    data_layer      = data_layer,
    gds_id          = s$ids,
    gse_id          = ifelse(gse == "" | is.na(gse), NA_character_, gse),
    accession       = accession,
    preferred_id    = dplyr::coalesce(gse_id, accession, as.character(gds_id)),
    title           = titles,
    summary         = summaries,
    gds_type        = gds_type,
    n_samples       = suppressWarnings(as.integer(n_samples)),
    organism        = organism,
    search_term     = term
  )
}

catalog_list <- purrr::pmap(
  .l = list(
    category   = search_terms$category,
    data_layer = search_terms$data_layer,
    term       = search_terms$term
  ),
  .f = search_one_category
)

catalog_raw <- dplyr::bind_rows(catalog_list)

if (nrow(catalog_raw) == 0) {
  stop("Not Found")
}

catalog_clean <- catalog_raw %>%
  arrange(data_layer, search_category, preferred_id) %>%
  group_by(preferred_id) %>%
  slice(1L) %>%
  ungroup() %>%
  mutate(
    include_core      = NA_character_,
    include_secondary = NA_character_
  )

out_path <- here::here("metadata", "GEO_dataset_catalog_candidates.csv")
readr::write_csv(catalog_clean, out_path)
