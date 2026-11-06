# Source: scripts/03_run_sample_network_v2.R
suppressPackageStartupMessages({library(Seurat); library(Matrix); library(data.table)})
setDTthreads(1L)
stopifnot(utils::packageVersion("scMLnet") == "0.1.0")
sys.source(file.path(context$root, "R/revision/communication/scmlnet_numeric_v2.R"), envir=environment())
out <- paths[["output_dir"]]
raw <- readRDS(paths[["sample_counts"]])
meta <- fread(paths[["cell_metadata"]])
group_col <- paste0(resolution, "_group")
stopifnot(group_col %in% names(meta), identical(colnames(raw), meta$cell_id),
  !anyNA(rownames(raw)), !anyDuplicated(rownames(raw)), !anyNA(colnames(raw)), !anyDuplicated(colnames(raw)))
meta[, Cluster := get(group_col)]
counts <- meta[, .(n_cells=.N), by=Cluster]
groups <- sort(counts[!is.na(Cluster) & nzchar(Cluster) & n_cells>=20L, Cluster])
anno <- file.path(out, "barcode_annotation.tsv")
fwrite(meta[, .(Barcode=cell_id, Cluster)], anno, sep="\t")
fwrite(counts, file.path(out, "group_cell_counts.tsv"), sep="\t")
# 单活检的非自身有向群对独立建网；资格不足、空网络和技术错误分开。
pairs <- CJ(sender=groups, receiver=groups)[sender != receiver]
if (!nrow(pairs)) {
  fwrite(data.table(status="NOT_EVALUABLE",reason="Fewer than two groups with at least 20 cells"),
    file.path(out, "pair_status.tsv"),sep="	")
} else {
prior <- paths[["prior_directory"]]
engine <- make_sample_engine(raw, prior)
statuses <- lapply(seq_len(nrow(pairs)), function(i) {
  pair <- pairs[i]
  result <- tryCatch(engine$run(raw, anno, RecClu=pair$receiver, LigClu=pair$sender, pval=.05, logfc=.15,
    LigRecLib=file.path(prior,"LigRec.txt"), TFTarLib=file.path(prior,"TFTargetGene.txt"),
    RecTFLib=file.path(prior,"RecTF.txt")), error=identity)
  failed <- inherits(result, "error")
  reason <- if (failed) conditionMessage(result) else ""
  index <- if (failed) list(LigRec=data.frame(), RecTF=data.frame(), TFTar=data.frame()) else engine$fullchain_index(result)
  status <- if (!failed) {
    if (nrow(index$RecTF)) "EVALUABLE" else "EMPTY_NETWORK"
  } else if (grepl("don't have the same|There was no significant correlation", reason)) "EMPTY_NETWORK" else "FAILED"
  dir <- file.path(out, sprintf("pair_%03d", i))
  dir.create(dir)
  for (layer in names(index)) if (ncol(index[[layer]])) fwrite(index[[layer]], file.path(dir, paste0(layer, ".tsv")), sep="\t")
  cbind(pair, data.table(pair_id=basename(dir), n_sender=counts[Cluster==pair$sender,n_cells],
    n_receiver=counts[Cluster==pair$receiver,n_cells], status, reason,
    n_LigRec=nrow(index$LigRec), n_RecTF=nrow(index$RecTF), n_TFTar=nrow(index$TFTar)))
})
status <- rbindlist(statuses)
fwrite(status, file.path(out, "pair_status.tsv"), sep="\t")
if (any(status$status=="FAILED")) stop("Technical pair failures; see pair_status.tsv")
}
