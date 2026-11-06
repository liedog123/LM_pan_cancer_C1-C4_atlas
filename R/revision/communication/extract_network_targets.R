# Source: receiver_targets/extract_specified_axes.R and Fig. 6E current displayed targets.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
axes <- fread(text="module resolution sender receiver ligand receptor TF target
IFNG_to_Malignant broad T/NK Malignant IFNG IFNGR2 STAT1 IFIT3
IFNG_to_Malignant broad T/NK Malignant IFNG IFNGR2 STAT1 ICAM1
CXCL10_to_TNK broad Malignant T/NK CXCL10 CXCR3 STAT1 IRF1
CXCL10_to_TNK broad Malignant T/NK CXCL10 CXCR3 STAT1 TAP1
CSF1_to_Myeloid fine Fibroblast Myeloid_cell CSF1 CSF1R SPI1 CTSS
CSF1_to_Myeloid fine Fibroblast Myeloid_cell CSF1 CSF1R SPI1 CYBB
CSF1_to_Myeloid fine CAFs Macrophage CSF1 CSF1R SPI1 CTSS
CSF1_to_Myeloid fine CAFs Macrophage CSF1 CSF1R SPI1 CYBB
HBEGF_to_Malignant broad Myeloid Malignant HBEGF EGFR HIF1A CA9
HBEGF_to_Malignant broad Myeloid Malignant HBEGF EGFR HIF1A ENO1",sep=" ")
keys <- c("resolution","sender","receiver","ligand","receptor","TF")
shortlist <- fread(paths[["shortlist_targets"]])[dataset_id=="pan"]
tt <- axes[ligand %in% c("IFNG","CXCL10")]
shortlist <- merge(shortlist, tt, by=keys, allow.cartesian=TRUE)
a <- fread(paths[["lrt_triplets"]])[dataset_id=="pan" & ligand %in% c("CSF1","HBEGF")]
b <- fread(paths[["tf_target_sets"]])[dataset_id=="pan" & TF %in% c("SPI1","HIF1A")]
k <- c("dataset_id","study","resolution","sample_key","patient_key","C_state","pre_post","cancer_type","sender","receiver","TF")
stopifnot(!anyDuplicated(b,by=k))
# 同样本、同有向群对和同TF才可连接下游目标，禁止跨样本拼链。
z <- merge(merge(a, b, by=k), axes[ligand %in% c("CSF1","HBEGF")], by=keys, allow.cartesian=TRUE)
z <- rbindlist(list(shortlist,z),fill=TRUE)
z <- z[mapply(function(g, gs) g %in% strsplit(gs,";",fixed=TRUE)[[1L]], target, targets)]
keep <- c("module","target","study","resolution","sender","receiver","sample_key","patient_key","C_state","pre_post","dataset_id","TF","ligand","receptor","cancer_type")
fwrite(unique(z[,..keep]), file.path(paths[["output_dir"]],"fig6e_displayed_targets.tsv"),sep="\t")
de <- fread(paths[["formal_de"]])[target_gene %in% c("CA9","ENO1") & compartment=="Malignant" &
  comparison=="C1_vs_C4" & analysis=="main" & model_label=="independent_patient"]
fwrite(de[,setdiff(names(de),"formal_source"),with=FALSE], file.path(paths[["output_dir"]],"fig6e_displayed_target_de.tsv"),sep="\t")
