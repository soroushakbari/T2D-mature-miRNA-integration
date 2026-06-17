# Annotation-refined mature-miRNA and target-transcriptome integration in human type 2 diabetes

This repository contains the processed data tables, R scripts, result summaries and figure files supporting the manuscript:

`Annotation-refined mature-miRNA and target-transcriptome integration prioritizes candidate microRNAs in human type 2 diabetes`

## Repository contents

- `R/`: R scripts used for dataset curation, annotation refinement, differential-expression analysis, meta-analysis, target-transcriptome integration, pathway interpretation, contextual evidence annotation, candidate prioritization and figure generation.
- `data/processed/`: processed intermediate and analysis-ready tables used to generate the manuscript results.
- `results/tables/`: main and supplementary tables reported with the manuscript.
- `results/figures/`: manuscript figure files in PNG and PDF formats.
- `results/figure_source/`: figure build reports and source summaries.
- `docs/`: data-availability text and software/session information.

## Public datasets

All expression datasets analysed in this study are publicly available from the Gene Expression Omnibus. Dataset accession numbers, analytical roles, sample sources and inclusion decisions are reported in `results/tables/Supplementary_Table_S1_dataset_annotation_summary.xlsx`.

Primary mature-miRNA cohorts: GSE176025 and GSE185845.

Sensitivity mature-miRNA cohort: GSE86069.

Primary gene-level mRNA cohorts: GSE153315 and GSE156061.

Excluded datasets and reasons for exclusion are documented in Supplementary Table S1.

## Main analysis outputs

- Clean mature-miRNA and gene-level meta-analysis outputs: `results/tables/Supplementary_Table_S2_clean_meta_analysis_results.xlsx`.
- Target-transcriptome and biological-axis evidence: `results/tables/Supplementary_Table_S3_target_axis_evidence.xlsx`.
- Contextual evidence, validation availability and priority-score support: `results/tables/Supplementary_Table_S4_contextual_evidence_priority_support.xlsx`.
- Candidate evidence summary: `results/tables/Main_Table_1_candidate_evidence_summary.csv`.

## Reproducibility

The R scripts are numbered in the order in which the main analysis stages were performed. Some scripts require local copies of public GEO expression matrices or previously generated intermediate files. The processed tables included in this repository provide the analysis-ready outputs required to inspect and reproduce the manuscript-level summaries, tables and figures.

Recommended R version and package information should be reported from the analysis computer using `sessionInfo()` and copied into `docs/R_sessionInfo.txt` before public release.

## Interpretation boundary

The candidate miRNAs reported in this study should be interpreted as evidence-prioritized human type 2 diabetes candidates. The analysis does not establish diagnostic validation, direct causal regulation, direct metformin responsiveness or experimentally confirmed extracellular-vesicle cargo modulation.

## License

Code is released under the MIT License. Processed result tables are provided for reproducibility and should be cited with the associated manuscript and original public dataset records.
