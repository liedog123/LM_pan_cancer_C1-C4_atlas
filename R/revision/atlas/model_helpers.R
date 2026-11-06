# P0-03/P0-04 patient identity, sample selection and voom fitting.
safe_name <- function(x) gsub("[^A-Za-z0-9]+", "_", x)
log_event <- function(level, msg, ...) {
  extra <- list(...)
  cat(sprintf("[%s] %s script=%s msg=%s %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), level,
              "P0-03_P0-04", shQuote(msg), paste(names(extra), vapply(extra, function(x) shQuote(paste(x,collapse=",")), ""), sep="=",collapse=" ")))
  flush.console()
}
correct_patient_metadata <- function(dat) {
  dd <- copy(as.data.table(dat))
  if (!"patient_key_original" %in% names(dd)) dd[, patient_key_original := patient_key]
  if (!"source_sample_original" %in% names(dd)) dd[, source_sample_original := NA_character_]
  # 同一生物患者的两个真实样本保留原unit/sample键、研究和固定状态。
  dd[sample_unit_key == "Tirosh||Mel75_Post", `:=`(patient_key="Mel75_crossstudy", source_sample_original="Mel75")]
  dd[sample_unit_key == "Jerby_Arnon||Mel75_Post", `:=`(patient_key="Mel75_crossstudy", source_sample_original="Mel75.1")]
  dd
}
select_one_per_patient <- function(dat) {
  dd <- copy(as.data.table(dat))
  if (anyDuplicated(dd$unit_id)) stop("duplicate_unit_id")
  if (!"library_size" %in% names(dd)) stop("library_size_required_for_selection")
  dd[, pre_priority := fifelse(as.character(pre_post) == "Pre", 0L, 1L)]
  setorder(dd, patient_key, pre_priority, -n_cells, -library_size, sample_unit_key)
  dd[, .SD[1L], by=patient_key]
}
count_repeated_patients <- function(dat) {
  u <- unique(as.data.table(dat)[, .(patient_key, unit_id)])
  u[, .N, by=patient_key][N > 1L, .N]
}
make_design <- function(dat, group1, group2, include_pre_post=TRUE, include_cohort=TRUE) {
  dd <- copy(as.data.table(dat)); g1 <- as.character(group1)[1]; g2 <- as.character(group2)[1]
  if (anyDuplicated(dd$unit_id)) stop("duplicate_unit_id")
  if (anyNA(dd$patient_key) || anyNA(dd$cohort_block)) stop("missing_patient_or_cohort")
  if (!all(dd$analysis_group %in% c(g1,g2))) stop("unexpected_analysis_group")
  if (uniqueN(dd$analysis_group) != 2L) stop("comparison_group_missing")
  if (min(dd[,uniqueN(patient_key),by=analysis_group]$V1) < 2L) stop("fewer_than_2_patients_in_group")
  dd[, group := factor(analysis_group, levels=c(g2,g1))]
  dd[, cohort_block := droplevels(factor(cohort_block))]
  use_cohort <- include_cohort && uniqueN(dd$cohort_block)>1L
  use_pre_post <- include_pre_post && uniqueN(dd$pre_post,na.rm=TRUE)>1L
  if (use_pre_post && (anyNA(dd$pre_post) || !all(as.character(dd$pre_post) %in% c("Pre","Post")))) stop("invalid_pre_post")
  if (use_pre_post) dd[, pre_post:=factor(pre_post,levels=c("Pre","Post"))]
  build <- function(pre) {
    rhs <- c("0 + group",if(use_cohort) "cohort_block",if(pre) "pre_post")
    fo <- as.formula(paste("~",paste(rhs,collapse=" + ")))
    mm <- model.matrix(fo,data=dd); colnames(mm)<-make.names(colnames(mm))
    list(formula=fo,design=mm)
  }
  x <- build(use_pre_post)
  if(qr(x$design)$rank<ncol(x$design) && use_pre_post) {use_pre_post<-FALSE; x<-build(FALSE)}
  if(qr(x$design)$rank<ncol(x$design)) stop("rank_deficient_design")
  if(nrow(x$design)!=nrow(dd) || nrow(dd)<=ncol(x$design)) stop("insufficient_residual_degrees_of_freedom")
  list(data=dd,design=x$design,formula=paste(deparse(x$formula),collapse=""),uses_cohort=use_cohort,uses_pre_post=use_pre_post)
}
fit_voom_model <- function(counts, dat, group1, group2, block_patient=NULL, include_cohort=TRUE) {
  dat <- correct_patient_metadata(dat); n_repeated_input <- count_repeated_patients(dat)
  if (is.null(block_patient)) {
    block_patient <- n_repeated_input>=5L
    if(!block_patient) dat<-select_one_per_patient(dat)
  }
  if(block_patient && n_repeated_input<5L) stop("fewer_than_5_true_repeated_patients")
  payload<-make_design(dat,group1,group2,include_cohort=include_cohort)
  dat<-payload$data; design<-payload$design
  idx<-match(dat$unit_id,colnames(counts)); if(anyNA(idx)) stop("sample_id_mismatch")
  y<-DGEList(counts=counts[,idx,drop=FALSE])
  keep<-filterByExpr(y,design=design); if(sum(keep)<100L) stop("fewer_than_100_filtered_genes")
  y<-calcNormFactors(y[keep,,keep.lib.sizes=FALSE],method="TMM")
  log_event("CHECKPOINT","voom initial",n_genes=nrow(y),n_samples=ncol(y)); v<-voom(y,design,plot=FALSE); log_event("CHECKPOINT","voom initial done")
  c1<-c2<-NA_real_; correlation_genes<-0L; finite_initial<-finite_final<-NA_integer_
  if(block_patient) {
    # 全部过滤基因估计相关性；更新权重后再次估计，最终拟合使用第二次相关性。
    block<-factor(dat$patient_key)
    log_event("CHECKPOINT","duplicateCorrelation initial",n_genes=nrow(v)); cf1<-duplicateCorrelation(v,design,block=block); c1<-cf1$consensus.correlation; finite_initial<-sum(is.finite(cf1$atanh.correlations)); log_event("CHECKPOINT","duplicateCorrelation initial done",consensus=c1,n_finite=finite_initial)
    if(!is.finite(c1)) stop("nonfinite_initial_correlation")
    log_event("CHECKPOINT","voom correlated"); v<-voom(y,design,block=block,correlation=c1,plot=FALSE); log_event("CHECKPOINT","voom correlated done")
    log_event("CHECKPOINT","duplicateCorrelation final",n_genes=nrow(v)); cf2<-duplicateCorrelation(v,design,block=block); c2<-cf2$consensus.correlation; finite_final<-sum(is.finite(cf2$atanh.correlations)); log_event("CHECKPOINT","duplicateCorrelation final done",consensus=c2,n_finite=finite_final)
    if(!is.finite(c2)) stop("nonfinite_final_correlation")
    fit<-lmFit(v,design,block=block,correlation=c2); correlation_genes<-nrow(y)
  } else fit<-lmFit(v,design)
  contrast<-makeContrasts(contrasts=paste0("group",make.names(group1),"-group",make.names(group2)),levels=design)
  fit2<-eBayes(contrasts.fit(fit,contrast))
  tt<-as.data.table(topTable(fit2,number=Inf,sort.by="none",adjust.method="BH"),keep.rownames="gene")
  setnames(tt,c("P.Value","adj.P.Val"),c("p_value","fdr"))
  tt[,direction:=fifelse(logFC>0,paste0(group1,"_higher"),fifelse(logFC<0,paste0(group2,"_higher"),"zero"))]
  list(result=tt,data=dat,summary=data.table(
    n_samples=nrow(dat),n_patients=uniqueN(dat$patient_key),n_repeated_patients=count_repeated_patients(dat),
    n_repeated_patients_input=n_repeated_input,n_group1_samples=sum(dat$analysis_group==group1),
    n_group2_samples=sum(dat$analysis_group==group2),
    n_group1_patients=uniqueN(dat[analysis_group==group1,patient_key]),
    n_group2_patients=uniqueN(dat[analysis_group==group2,patient_key]),
    n_genes_tested=nrow(tt),design_columns=ncol(design),design_rank=qr(design)$rank,
    formula=payload$formula,uses_cohort=payload$uses_cohort,uses_pre_post=payload$uses_pre_post,
    patient_block_used=block_patient,consensus_correlation=c2,correlation_initial=c1,correlation_genes=correlation_genes,
    n_fdr_005=sum(tt$fdr<.05,na.rm=TRUE),n_fdr_010=sum(tt$fdr<.10,na.rm=TRUE),
    median_abs_logFC=median(abs(tt$logFC),na.rm=TRUE),residual_df=nrow(dat)-ncol(design),correlation_finite_initial=finite_initial,correlation_finite_final=finite_final,
    strategy=if(block_patient) "all_samples_patient_block" else "independent_patient"))
}
