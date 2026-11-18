# JTM pan-cancer atlas prepared inputs

Copy the JTM revision configuration outside the checkout, fill in the paths for the desired task, and use a separate output directory for each task.

```sh
Rscript run.R --task jtm_patient_mapping --config /path/to/jtm_revision.dcf --check-config
Rscript run.R --task jtm_patient_mapping --config /path/to/jtm_revision.dcf
```

The preflight reads filesystem metadata. Set numerical library thread limits before starting R. The revised GSEA tasks use the frozen seed and two fgsea process workers. Limit numerical threads to one per process. The seven unchanged primary gene tables and seven unchanged GSEA targets come from the original freeze.

## Atlas input preparation

The public single-cell source is the study-level atlas and its underlying cohorts described in the article's Data Availability statement. For the analysis here, obtain the matching author-prepared tables, sample keys and core-compartment counts. The 2026-10-27 revision reused the existing counts and state assignments. Sample/unit labels and count columns must come from the same freeze. The precise SoupX processing handoff for Bi and the version/processing handoff for Pozniak are unresolved. Public study downloads alone do not supply the matched pseudobulk freeze or reused complete result tables.

The paths below identify the corresponding assets by their names in the analysis archive. Supply local copies of the matching files using the configuration fields. Files with cohort or derived records are external inputs.

| Configuration field | Prepared asset and keys |
| --- | --- |
| `atlas_original_mapping` | Original `01_input_contract/cell_sample_patient_mapping.tsv`, 224 rows and 168 study-specific patient keys. One row per `sample_unit_key`; includes `patient_key` and `n_cells_total`. |
| `atlas_original_sample_sheet` | Original `02_pseudobulk/pseudobulk_sample_sheet.tsv.gz`, 724 units. `unit_id` identifies the count column. `sample_unit_key` joins the sample mapping. Keep `patient_key`, `study`, `cancer_type`, `pre_post`, `project_broad_compartment`, `n_cells`, and the original `sample_AG`, `sample_IG`, `sample_AGIG`, `sample_C_subtype`. |
| `atlas_revised_mapping` | `cell_sample_patient_mapping.tsv` from `jtm_patient_mapping`, or the corresponding prepared single-cell handoff mapping. Use the `patient_key` with 167 patients. |
| `atlas_model_contract`, `atlas_sample_sets_dir` | Frozen `02_pseudobulk/model_design_contract.tsv` and `02_pseudobulk/sample_sets/`. The 12 files named `<comparison>__<compartment>.tsv.gz` carry `unit_id`, `sample_unit_key`, `patient_key`, `study`, `analysis_group`, `cohort_block`, `pre_post`, `n_cells` and `library_size`. Use the three comparisons C1/C4, AG2_IG1/AG2_IG2 and AG2_IG2/AG3_IG2 in Malignant, Myeloid, Stromal/CAF and T/NK. Filenames use underscores for compartment slashes. |
| `atlas_malignant_counts`, `atlas_myeloid_counts`, `atlas_stromal_counts`, `atlas_tnk_counts` | `02_pseudobulk/counts/pseudobulk_{Malignant,Myeloid,Stromal_CAF,T_NK}.rds`. Each is a SummarizedExperiment with a `counts` assay (genes by `unit_id`). |
| `atlas_definition_exclusion` | `01_input_contract/definition_exclusion_genes.tsv`, using the 497 unique `gene` symbols with `exclude_from_independent_discovery == TRUE`. |
| `atlas_legacy_gene_dir` | `02_pseudobulk/formal_primary_v1/gene_results/`, seven unchanged `<comparison>__<compartment>__main.tsv.gz` files. Revised gene tables add the five refits to these seven files. |
| `atlas_revised_gene_dir` | `gene_results/` from `jtm_primary_models`, or the corresponding prepared single-cell handoff `primary/gene_results/`. The main files are keyed by `gene` and include moderated `t` and `definition_gene`. |
| `atlas_legacy_gsea` | `02_pseudobulk/formal_pathway_v1/gsea_all_results.tsv.gz`. Supplies both rankings for the seven unchanged targets. It can be reduced to those targets if all four collection families remain complete. |
| `atlas_fig6d_pathway_selection` | The accepted Fig. 6D `AC_C_formal60_plot_ready.tsv`, or its five key columns `comparison`, `compartment`, `collection`, `rank_scope`, `pathway`. Only the keys are used. |

Obtain the following Human Gene Symbol collections from the MSigDB download archive under its terms of use. Use the exact release files listed below. Candidate GSEA validates their checksums during execution.

| Configuration field | GMT file |
| --- | --- |
| `atlas_hallmark_gmt` | `h.all.v2025.1.Hs.symbols.gmt` |
| `atlas_reactome_gmt` | `c2.cp.reactome.v2025.1.Hs.symbols.gmt` |
| `atlas_gobp_gmt` | `c5.go.bp.v2024.1.Hs.symbols.gmt` |
| `atlas_c7_gmt` | `c7.all.v2025.1.Hs.symbols.gmt` |

## Analysis handoffs

- `jtm_patient_mapping` merges the two cross-study Mel75 patient keys into one biological patient. It retains both biopsy records, their original study and state, and records original sample identities Mel75 and Mel75.1. The output has 355,941 cells, 224 samples and 167 patients.
- `jtm_primary_models` refits the five revised patient-blocked models and the two affected independent-patient sensitivity models. It uses expression filtering, TMM, all-gene two-pass duplicate correlation and within-contrast BH. The `gene_results/` output includes the seven unchanged independent-patient main tables. `refit_model_summary.tsv` describes the seven refits. The complete 12-target Supplementary Table 6 model-summary section also uses the frozen unchanged rows in the prepared single-cell handoff `primary/main_model_summary.tsv`.
- `jtm_formal_gsea` regenerates the 40 revised full-collection tasks for the formal atlas and carries forward the 56 unchanged tasks. `Fig6D_display_statistics.tsv` selects 60 rows after the full-family BH calculation. This is the formal Fig. 6D and `Pan_programmes` input. Supplementary Table 6 workbook styling and other sections use their separate frozen sources.
- `jtm_shared_biopsy` computes Fig. 6H from the 77 paired samples and 54 patients in supported AG2 backgrounds. The two programmes share gene scaling across Malignant and T/NK; all checks reuse scores from the same main set. The primary response is T/NK minus Malignant with a patient random intercept when repeat biopsies are present, nested ML LRT, profile interval and BH across the two primary tests. The independent-patient branch uses OLS/HC3 with residual-df t intervals and preserves the fixed Pre-first sample rule. `primary_effects.tsv` and `adjusted_effects.tsv` carry the figure statistics.

The atlas sources for these implementations are the 2026-10-27 pan-cancer single-cell atlas primary and pathway revision and the 2026-11-02 same-sample compartment analysis. The formal stability tiers and historic cohort/LOSO grids are separate frozen evidence and are outside this selective runner. The outputs are statistical inputs to figure and workbook assembly.

The pan-cancer single-cell atlas environment records use R 4.5.1, limma 3.66.0, edgeR 4.8.2, fgsea 1.36.2 and data.table 1.18.0. Count-based stages also require SummarizedExperiment. The voom correlation models require statmod through limma. The same-sample inference uses lme4 and sandwich.
