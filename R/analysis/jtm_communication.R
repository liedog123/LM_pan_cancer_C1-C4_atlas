# Purpose: JTM Fig. 6E–G analysis entry points.
# 配置检查只读取路径元数据，实际分析在独立阶段内执行。
run_jtm_communication <- function(cfg, context, check_only, script, directory_fields=character(), resolution=NULL) {
  paths <- prepared_stage_paths(cfg, context, directory_fields)
  if ("prior_directory" %in% directory_fields) {
    priors <- file.path(paths[["prior_directory"]], c("LigRec.txt","TFTargetGene.txt","RecTF.txt"))
    if (any(!file_test("-f",priors) | file.access(priors,4L)!=0L | is.na(file.info(priors)$size) | file.info(priors)$size<=0))
      stop("The pinned scMLnet prior directory must contain three readable nonempty prior tables.")
  }
  if (check_only) return(invisible(TRUE))
  if (!dir.exists(paths[["output_dir"]])) dir.create(paths[["output_dir"]], recursive=TRUE)
  sys.source(file.path(context$root,"R/revision/communication",paste0(script,".R")), envir=environment())
  invisible(TRUE)
}

stage_fig6_scmlnet <- function(cfg, context, check_only=FALSE) {
  run_jtm_communication(cfg, context, check_only, "run_scmlnet_sample", "prior_directory", resolution="broad")
}

stage_fig6_scmlnet_fine <- function(cfg, context, check_only=FALSE) {
  run_jtm_communication(cfg, context, check_only, "run_scmlnet_sample", "prior_directory", resolution="fine")
}

stage_fig6_network_targets <- function(cfg, context, check_only=FALSE) {
  run_jtm_communication(cfg, context, check_only, "extract_network_targets")
}

stage_fig6_ko_scoring <- function(cfg, context, check_only=FALSE) {
  run_jtm_communication(cfg, context, check_only, "score_parallel_ko", "ko_profiles_dir")
}

stage_fig6_patient_links <- function(cfg, context, check_only=FALSE) {
  run_jtm_communication(cfg, context, check_only, "fit_patient_links")
}
