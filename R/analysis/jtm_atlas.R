# Prepared-input implementations for the JTM pan-cancer atlas revision.
atlas_compartments <- c("Malignant", "T/NK", "Myeloid", "Stromal/CAF")
atlas_comparisons <- c("C1_vs_C4", "AG2_IG1_vs_AG2_IG2", "AG2_IG2_vs_AG3_IG2")
atlas_count_fields <- setNames(
  c("atlas_malignant_counts", "atlas_tnk_counts", "atlas_myeloid_counts", "atlas_stromal_counts"),
  atlas_compartments
)
atlas_gmt_fields <- c(Hallmark = "atlas_hallmark_gmt", Reactome = "atlas_reactome_gmt",
                      GO_BP = "atlas_gobp_gmt", C7 = "atlas_c7_gmt")
atlas_key <- function(comparison, compartment) {
  paste(comparison, gsub("[^A-Za-z0-9]+", "_", compartment), sep = "__")
}
atlas_target_keys <- as.vector(outer(atlas_comparisons, atlas_compartments, atlas_key))
atlas_blocked_keys <- c(atlas_key(atlas_comparisons[2L], atlas_compartments),
                        atlas_key(atlas_comparisons[3L], "T/NK"))

atlas_files <- function(directory, keys, suffix) {
  paths <- setNames(file.path(directory, paste0(keys, suffix)), keys)
  for (path in paths) {
    if (!file_test("-f", path) || file.access(path, 4L) != 0L || !isTRUE(file.info(path)$size > 0))
      die("Expected nonempty atlas input: ", path)
  }
  paths
}
atlas_load <- function(context, packages = "data.table", helper = character()) {
  for (pkg in packages) suppressPackageStartupMessages(library(pkg, character.only = TRUE))
  data.table::setDTthreads(1L)
  options(mc.cores = 1L)
  for (name in c("model_helpers", helper))
    sys.source(file.path(context$root, "R", "revision", "atlas", paste0(name, ".R")),
               envir = parent.env(environment()))
}
atlas_write <- function(x, path) data.table::fwrite(x, path, sep = "\t", na = "NA")
atlas_new_output <- function(out) {
  if (dir.exists(out) && length(list.files(out, all.files = TRUE, no.. = TRUE)))
    die("Atlas output must be a new or empty directory: ", out)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  if (!dir.exists(out)) die("Cannot create atlas output: ", out)
}
atlas_exclusions <- function(path) {
  genes <- fread(path)[exclude_from_independent_discovery == TRUE, unique(gene)]
  stopifnot(length(genes) == 497L)
  genes
}
atlas_contract <- function(path) {
  targets <- fread(path)[role == "primary" & status == "PASS_TECHNICAL_DESIGN" &
                          comparison %in% atlas_comparisons & compartment %in% atlas_compartments]
  targets[, key := atlas_key(comparison, compartment)]
  stopifnot(nrow(targets) == 12L, setequal(targets$key, atlas_target_keys),
            setequal(targets[grepl("duplicateCorrelation", recommended_model), key], atlas_blocked_keys))
  targets
}

stage_jtm_patient_mapping <- function(cfg, context, check_only = FALSE) {
  paths <- prepared_stage_paths(cfg, context)
  if (check_only) return(invisible(TRUE))
  atlas_load(context)
  files <- c(samples = "cell_sample_patient_mapping.tsv", units = "pseudobulk_sample_sheet.tsv.gz")
  inputs <- c(samples = paths[["atlas_original_mapping"]], units = paths[["atlas_original_sample_sheet"]])
  out <- paths[["output_dir"]]
  rows <- lapply(names(inputs), function(scope) {
    old <- fread(inputs[[scope]])
    corrected <- correct_patient_metadata(old)
    stopifnot(identical(old$sample_unit_key, corrected$sample_unit_key),
              uniqueN(old$patient_key) == 168L, uniqueN(corrected$patient_key) == 167L,
              uniqueN(corrected$sample_unit_key) == 224L)
    cells <- sum(if (scope == "samples") corrected$n_cells_total else corrected$n_cells)
    stopifnot(cells == if (scope == "samples") 355941L else 338689L,
              nrow(corrected) == if (scope == "samples") 224L else 724L)
    list(table = corrected, summary = data.table(scope = scope, n_rows = nrow(corrected),
      old_patients = uniqueN(old$patient_key), new_patients = uniqueN(corrected$patient_key),
      n_samples = uniqueN(corrected$sample_unit_key), n_cells = cells))
  })
  atlas_new_output(out)
  for (i in seq_along(rows)) atlas_write(rows[[i]]$table, file.path(out, files[i]))
  atlas_write(rbindlist(lapply(rows, "[[", "summary")), file.path(out, "mapping_change_summary.tsv"))
}

stage_jtm_primary_models <- function(cfg, context, check_only = FALSE) {
  paths <- prepared_stage_paths(cfg, context, c("atlas_sample_sets_dir", "atlas_legacy_gene_dir"))
  sets <- atlas_files(paths[["atlas_sample_sets_dir"]], atlas_target_keys, ".tsv.gz")
  old <- atlas_files(paths[["atlas_legacy_gene_dir"]], setdiff(atlas_target_keys, atlas_blocked_keys), "__main.tsv.gz")
  if (check_only) return(invisible(TRUE))
  atlas_load(context, c("data.table", "edgeR", "limma", "SummarizedExperiment"))
  targets <- atlas_contract(paths[["atlas_model_contract"]])
  exclusion <- atlas_exclusions(paths[["atlas_definition_exclusion"]])
  out <- paths[["output_dir"]]
  atlas_new_output(out)
  genes <- file.path(out, "gene_results")
  selected <- file.path(out, "sample_sets")
  dir.create(genes)
  dir.create(selected)
  if (!all(file.copy(old, genes))) die("Cannot copy the seven frozen independent-patient main tables.")
  summary <- list()
  for (comp in atlas_compartments) {
    counts <- assay(readRDS(paths[[atlas_count_fields[[comp]]]]), "counts")
    tt <- targets[compartment == comp]
    for (i in seq_len(nrow(tt))) {
      target <- tt[i]
      key <- target$key
      dat <- correct_patient_metadata(fread(sets[[key]])[n_cells >= target$threshold])
      # 仅重拟合五个正式阻断模型和两项确实改变选样的独立患者模型。
      analyses <- c(if (key %in% atlas_blocked_keys) "main",
                    if (key == atlas_key(atlas_comparisons[2L], "T/NK"))
                      c("independent_patient", "independent_patient_ge30"))
      for (analysis in analyses) {
        blocked <- analysis == "main"
        input <- if (blocked) dat else select_one_per_patient(
          dat[n_cells >= if (analysis == "independent_patient") 20L else 30L])
        fit <- fit_voom_model(counts, input, target$group1, target$group2, block_patient = blocked)
        result <- fit$result
        result[, ':='(comparison = target$comparison, compartment = comp, analysis = analysis,
                      model_label = fit$summary$strategy, definition_gene = gene %in% exclusion)]
        suffix <- paste0(key, "__", analysis, ".tsv.gz")
        atlas_write(result, file.path(genes, suffix))
        atlas_write(fit$data, file.path(selected, suffix))
        summary[[length(summary) + 1L]] <- cbind(
          data.table(comparison = target$comparison, compartment = comp, analysis = analysis), fit$summary)
      }
    }
  }
  atlas_write(rbindlist(summary), file.path(out, "refit_model_summary.tsv"))
}

atlas_read_gmt <- function(path) {
  rows <- strsplit(readLines(path, warn = FALSE), "\t", fixed = TRUE)
  sets <- lapply(rows, function(row) unique(row[-c(1L, 2L)]))
  names(sets) <- vapply(rows, "[", "", 1L)
  sets[lengths(sets) > 0L]
}
atlas_collections <- function(paths) {
  gmt <- paths[atlas_gmt_fields]
  expected <- c("ccb79604c80d66bc5990b27f1c68d23d", "25813c4bed9d944b00c51b7532cf14f2",
                "fd535c44825f9be3ea7c5d31e3d45f1d", "427ef861d463b7adb68240c03e39a916")
  if (!identical(unname(tools::md5sum(gmt)), expected)) die("GMT checksums differ from the frozen atlas versions.")
  setNames(lapply(gmt, atlas_read_gmt), names(atlas_gmt_fields))
}
atlas_rank <- function(genes, scope) {
  if (scope == "nondefinition") genes <- genes[definition_gene == FALSE]
  rr <- genes[is.finite(t)][order(-abs(t), gene)][!duplicated(gene)]
  setNames(rr$t, rr$gene)
}
atlas_fgsea <- function(stats, pathways, permutations = 1000L) {
  # 每次独立计算完整collection，再保留其BH；禁止按图面子集重新校正。
  set.seed(20261027L)
  fg <- as.data.table(fgsea::fgseaMultilevel(
    pathways = pathways, stats = sort(stats, decreasing = TRUE), minSize = 10L,
    maxSize = 500L, eps = 0, sampleSize = 101L, nPermSimple = permutations,
    scoreType = "std", gseaParam = 1, nproc = 2L))
  fg[, ':='(padj = p.adjust(pval, method = "BH"),
             leadingEdge_genes = vapply(leadingEdge, paste, "", collapse = ","))]
  fg[, leadingEdge := NULL]
  fg
}

stage_jtm_formal_gsea <- function(cfg, context, check_only = FALSE) {
  paths <- prepared_stage_paths(cfg, context, "atlas_revised_gene_dir")
  files <- atlas_files(paths[["atlas_revised_gene_dir"]], atlas_blocked_keys, "__main.tsv.gz")
  if (check_only) return(invisible(TRUE))
  atlas_load(context)
  sets <- atlas_collections(paths)
  old <- fread(paths[["atlas_legacy_gsea"]])[!atlas_key(comparison, compartment) %in% atlas_blocked_keys]
  stopifnot(setequal(old[, unique(atlas_key(comparison, compartment))],
                     setdiff(atlas_target_keys, atlas_blocked_keys)))
  rows <- list(old)
  for (key in atlas_blocked_keys) {
    genes <- fread(files[[key]])
    labels <- unique(genes[, .(comparison, compartment)])
    stopifnot(nrow(labels) == 1L, atlas_key(labels$comparison, labels$compartment) == key)
    for (scope in c("all_tested", "nondefinition")) {
      stats <- atlas_rank(genes, scope)
      for (coll in names(sets)) {
        fg <- atlas_fgsea(stats, sets[[coll]])
        fg[, ':='(comparison = labels$comparison, compartment = labels$compartment,
                  collection = coll, rank_scope = scope, n_rank_genes = length(stats),
                  enriched_side = fifelse(NES > 0, sub("_vs_.*$", "", labels$comparison),
                                          sub("^.*_vs_", "", labels$comparison)))]
        rows[[length(rows) + 1L]] <- fg
      }
    }
  }
  formal <- rbindlist(rows, use.names = TRUE, fill = TRUE)
  keys <- c("comparison", "compartment", "collection", "rank_scope", "pathway")
  stopifnot(uniqueN(formal, by = keys[1:4]) == 96L, !anyDuplicated(formal, by = keys))
  display <- fread(paths[["atlas_fig6d_pathway_selection"]])[, ..keys]
  stopifnot(nrow(display) == 60L, !anyDuplicated(display), all(display$rank_scope == "nondefinition"))
  display <- formal[display, on = keys, .(comparison, compartment, collection, rank_scope, pathway, NES, padj, size)]
  stopifnot(nrow(display) == 60L, all(is.finite(display$NES)), all(is.finite(display$padj)))
  out <- paths[["output_dir"]]
  atlas_new_output(out)
  atlas_write(formal, file.path(out, "gsea_all_results.tsv.gz"))
  atlas_write(display, file.path(out, "Fig6D_display_statistics.tsv"))
}

stage_jtm_shared_biopsy <- function(cfg, context, check_only = FALSE) {
  paths <- prepared_stage_paths(cfg, context)
  if (check_only) return(invisible(TRUE))
  atlas_load(context, c("data.table", "SummarizedExperiment", "edgeR", "lme4", "sandwich"), "shared_biopsy")
  atlas_new_output(paths[["output_dir"]])
  run_shared_biopsy(paths)
}
