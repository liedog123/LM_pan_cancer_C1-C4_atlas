# JTM revision analysis guide

The revision adds the custom steps used for Fig. 6D–H. Use R 4.5.1 and copy the configuration outside the checkout. Fill in the input paths for the selected task and choose a new external output directory.

    cp config/jtm_revision.dcf /path/outside/checkout/jtm_revision.dcf
    Rscript run.R --module jtm_revision --plan
    Rscript run.R --task jtm_patient_mapping --config /path/outside/checkout/jtm_revision.dcf --check-config
    Rscript run.R --task jtm_patient_mapping --config /path/outside/checkout/jtm_revision.dcf

| Result | Task | Input guide |
|---|---|---|
| Fig. 6D | jtm_patient_mapping, jtm_primary_models, jtm_formal_gsea | [Atlas inputs](jtm_atlas_inputs.md) |
| Fig. 6H | jtm_shared_biopsy | [Atlas inputs](jtm_atlas_inputs.md) |
| Fig. 6E | fig6_scmlnet, fig6_scmlnet_fine, fig6_network_targets | [Communication inputs](jtm_communication_inputs.md) |
| Fig. 6F | fig6_ko_scoring | [Communication inputs](jtm_communication_inputs.md) |
| Fig. 6G | fig6_patient_links | [Communication inputs](jtm_communication_inputs.md) |

The mapping stage writes the revised sample/patient keys. The primary models apply the same correction to the model sample sets. The formal GSEA combines revised results with the seven unchanged full-collection handoffs. The template connects the primary output to formal GSEA and the corrected mapping to the same-sample comparison. A task can also use a matching prepared output from an earlier run.

The existing melanoma and CD8 modules supply Fig. 7 patient-level enrichment, experimental QC/PCA, time-point differential expression, programme GSEA and the HCl control. For the donor responses in Fig. 7G, select the Hallmark Hypoxia and Glycolysis LA–NC and HCl–NC readouts from the donor deltas and means produced by cd8_response.s03. The manuscript Methods and submitted supplementary workbooks describe the supporting analyses and report their results.

The repository contains code, path templates and input documentation. Study objects, cohort-level handoffs, third-party reference files and supplementary workbooks follow the access routes in the manuscript and the linked input guides.
