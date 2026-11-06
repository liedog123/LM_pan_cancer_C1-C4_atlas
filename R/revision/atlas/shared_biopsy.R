# 2026-11-02 same-biopsy AG2 compartment difference.
# 同一活检两个区室使用共同基因尺度；所有检查直接复用主分析评分。
run_shared_biopsy <- function(paths) {
 out <- paths[["output_dir"]]
 wr <- function(x, name) atlas_write(x, file.path(out, name))
 logevent <- function(level, msg) log_event(level, msg)
 sheet <- fread(paths[["atlas_original_sample_sheet"]])
 mapping <- fread(paths[["atlas_revised_mapping"]])
 ex_path <- paths[["atlas_definition_exclusion"]]
 gmt_path <- paths[["atlas_hallmark_gmt"]]
 stopifnot(!anyDuplicated(mapping$sample_unit_key))
 ex <- fread(ex_path)[exclude_from_independent_discovery==TRUE,unique(gene)];stopifnot(length(ex)==497L)
 meta_cols <- c("sample_unit_key","patient_key","study","cancer_type","pre_post","sample_AG","sample_IG","sample_AGIG","sample_C_subtype")
 meta <- unique(sheet[,..meta_cols]);stopifnot(!anyDuplicated(meta$sample_unit_key))
 setnames(meta,"patient_key","patient_key_original_sheet")
 meta <- merge(meta,mapping[,.(sample_unit_key,patient_key)],by="sample_unit_key",all.x=TRUE)
 stopifnot(!anyNA(meta$patient_key))
 counts_n <- dcast(sheet[project_broad_compartment %in% c("Malignant","T/NK")],sample_unit_key~project_broad_compartment,value.var="n_cells",fill=0)
 meta <- merge(meta,counts_n,by="sample_unit_key",all.x=TRUE);meta[is.na(Malignant),Malignant:=0L];meta[is.na(`T/NK`),`T/NK`:=0L]
 meta[,state:=fifelse(sample_AG=="AG2" & sample_IG=="IG2","C2",fifelse(sample_AG=="AG2" & sample_IG=="IG1","C3",NA_character_))]
 stopifnot(meta[!is.na(state),all(state==sample_C_subtype)])
 meta[,background:=paste(study,cancer_type,sep="||")]
 meta[,paired_ge20:=Malignant>=20 & `T/NK`>=20]
 cov <- meta[!is.na(state)&paired_ge20,.(biopsies=.N,patients=uniqueN(patient_key)),by=.(background,study,cancer_type,state)]
 good <- cov[,.(supported=.N==2L && min(patients)>=3L),by=background][supported==TRUE,background]
 meta[,in_main:=!is.na(state)&paired_ge20&background %in% good]
 meta[,exclusion_reason:=fcase(is.na(state),"outside_AG2_IG1_IG2",!paired_ge20,"one_or_both_compartments_below_20",!background %in% good,"background_fewer_than_3_distinct_patients_per_state",default="included_main")]
 dat <- meta[in_main==TRUE];setorder(dat,sample_unit_key)
 stopifnot(nrow(dat)==77L,uniqueN(dat$patient_key)==54L,meta[!is.na(state)&paired_ge20,.N]==98L)
 dat[,state:=factor(state,levels=c("C2","C3"))];dat[,background:=factor(background)];dat[,pre_post:=factor(pre_post)]
 wr(meta,"sample_inclusion_exclusion.tsv");wr(cov,"background_coverage.tsv")
 # 独立患者检查：Pre优先，随后双区室最低细胞数较大者，最后sample key稳定排序。
 dat[,min_compartment_cells:=pmin(Malignant,`T/NK`)];dat[,phase_order:=fifelse(pre_post=="Pre",0L,1L)]
 chosen <- dat[order(patient_key,phase_order,-min_compartment_cells,sample_unit_key),.SD[1],by=patient_key]$sample_unit_key
 dat[,in_ge50:=Malignant>=50&`T/NK`>=50];dat[,in_one_per_patient:=sample_unit_key %in% chosen]
 stopifnot(dat[in_ge50==TRUE,.N]==70L,dat[in_one_per_patient==TRUE,.N]==54L)
 wr(dat,"analysis_biopsies.tsv")
 design <- model.matrix(~state+background+pre_post,dat);stopifnot(qr(design)$rank==ncol(design))
 ccs <- c("Malignant","T/NK"); lcs<-list(); kept<-list(); norms<-list()
 for(cc in ccs){
  path <- paths[[atlas_count_fields[[cc]]]]
  se <- readRDS(path);ss <- sheet[project_broad_compartment==cc]
  ids <- ss$unit_id[match(dat$sample_unit_key,ss$sample_unit_key)]
  ix <- match(ids,colnames(se));stopifnot(!anyNA(ix))
  y <- DGEList(assay(se,"counts")[,ix,drop=FALSE]); original_lib<-y$samples$lib.size
  keep <- filterByExpr(y,design=design);kept[[cc]]<-rownames(y)[keep]
  y <- y[keep,,keep.lib.sizes=FALSE];y<-calcNormFactors(y,method="TMM")
  lcs[[cc]]<-cpm(y,log=TRUE,prior.count=1)
  norms[[cc]]<-data.table(sample_unit_key=dat$sample_unit_key,unit_id=ids,compartment=cc,original_library_size=original_lib,filtered_library_size=y$samples$lib.size,TMM_factor=y$samples$norm.factors,effective_library_size=y$samples$lib.size*y$samples$norm.factors,n_genes_filtered=sum(keep),prior_count=1)
 }
 wr(rbindlist(norms),"normalization_libraries.tsv")
 genes_all <- unique(c(kept[[1]],kept[[2]]))
 wr(data.table(gene=genes_all,pass_Malignant=genes_all %in% kept[[1]],pass_TNK=genes_all %in% kept[[2]],definition_excluded=genes_all %in% ex),"expression_filter_membership.tsv")
 lines<-strsplit(readLines(gmt_path),"\t"); wanted<-c("HALLMARK_INTERFERON_GAMMA_RESPONSE","HALLMARK_OXIDATIVE_PHOSPHORYLATION")
 sets<-setNames(lapply(wanted,function(n) unique(lines[[which(vapply(lines,function(z)z[1]==n,logical(1)))]] [-c(1,2)])),wanted)
 members<-rbindlist(lapply(wanted,function(p){gg<-sets[[p]];data.table(program=p,gene=gg,definition_excluded=gg %in% ex,pass_Malignant=gg %in% kept[[1]],pass_TNK=gg %in% kept[[2]])}))
 members[,used:=!definition_excluded&pass_Malignant&pass_TNK];wr(members,"program_gene_membership.tsv")
 used <- unique(members[used==TRUE,gene]); counts_by_program<-vapply(wanted,function(p)sum(members$program==p & members$used),integer(1));stopifnot(length(counts_by_program)==2L,all(counts_by_program>=10L))
 wr(members[,.(original=.N,excluded_definition=sum(definition_excluded),used=sum(used)),by=program],"program_gene_counts.tsv")
 combined <- cbind(lcs[[1]][used,,drop=FALSE],lcs[[2]][used,,drop=FALSE])
 stopifnot(ncol(combined)==154L)
 mu<-rowMeans(combined);sdv<-apply(combined,1,sd);stopifnot(all(is.finite(sdv)&sdv>0))
 wr(data.table(gene=used,mean_logCPM=mu,sd_logCPM=sdv,n_main_observations=ncol(combined)),"fixed_gene_scaling.tsv")
 z<-sweep(sweep(combined,1,mu,"-"),1,sdv,"/")
 scores<-rbindlist(lapply(wanted,function(p){gs<-members[program==p&used==TRUE,gene];v<-colMeans(z[gs,,drop=FALSE]);q<-copy(dat);q[,program:=p];q[,score_Malignant:=v[seq_len(.N)]];q[,score_TNK:=v[nrow(dat)+seq_len(.N)]];q[,D:=score_TNK-score_Malignant];q}))
 wr(scores,"biopsy_program_scores.tsv")
 logevent("CHECKPOINT","membership normalization and shared scoring frozen")
 stopifnot(nrow(scores)==154L,all(is.finite(scores$score_Malignant)),all(is.finite(scores$score_TNK)),all(is.finite(scores$D)))
 counts_by_program<-vapply(wanted,function(p)sum(members$program==p & members$used),integer(1))
 stopifnot(length(counts_by_program)==2L,all(counts_by_program>=10L))
 for(p in wanted) logevent("CHECKPOINT",paste(p,"original",sum(members$program==p),"excluded_definition",sum(members$program==p & members$definition_excluded),"used",counts_by_program[[p]]))
 effects<-list();diags<-list()
 fit_one<-function(dd,response,program,analysis){
  dd<-droplevels(as.data.frame(dd));dd$y<-dd[[response]]
  terms<-c("state",if(nlevels(dd$background)>1)"background",if(nlevels(dd$pre_post)>1)"pre_post")
  f<-reformulate(terms,response="y"); X<-model.matrix(f,dd)
  base<-data.table(program=program,analysis=analysis,response=response,contrast="C3_minus_C2",n_biopsies=nrow(dd),n_patients=uniqueN(dd$patient_key),n_C2=sum(dd$state=="C2"),n_C3=sum(dd$state=="C3"),formula=paste(deparse(f),collapse=""),estimate=NA_real_,ci_low=NA_real_,ci_high=NA_real_,p_value=NA_real_,method=NA_character_,ci_method=NA_character_,status="not_fitted")
  warnings<-character();sing<-NA;pv<-NA_real_;rv<-NA_real_;conv<-""
  ans<-tryCatch(withCallingHandlers({
   if(qr(X)$rank<ncol(X))stop("fixed design rank deficient")
   if(anyDuplicated(dd$patient_key)){
    ff<-as.formula(paste(paste(deparse(f),collapse=""),"+ (1 | patient_key)"))
    fit<-lmer(ff,dd,REML=FALSE,control=lmerControl(optimizer="bobyqa",optCtrl=list(maxfun=100000)))
    conv<-paste(unlist(fit@optinfo$conv$lme4$messages),collapse=";")
    if(length(fit@optinfo$conv$opt)>0&&any(fit@optinfo$conv$opt!=0))stop("optimizer nonzero convergence code")
    if(nzchar(conv)&&!all(grepl("singular",unlist(fit@optinfo$conv$lme4$messages))))stop(paste("unstable optimization",conv))
    sing<-isSingular(fit);pv<-as.data.frame(VarCorr(fit))$vcov[1];rv<-sigma(fit)^2
    reduced<-update(fit,.~.-state);lrt<-anova(reduced,fit,refit=FALSE)
    base[,`:=`(estimate=unname(fixef(fit)["stateC3"]),p_value=lrt$`Pr(>Chisq)`[2],method="ML_random_intercept_nested_LRT",ci_method="profile_likelihood_95")]
    ci<-tryCatch(confint(fit,parm="stateC3",method="profile",level=.95,quiet=TRUE),error=function(e)e)
    if(inherits(ci,"error")||any(!is.finite(ci))){se<-sqrt(vcov(fit)["stateC3","stateC3"]);ci<-matrix(base$estimate+c(-1,1)*qnorm(.975)*se,nrow=1);base[,ci_method:="Wald_95_profile_failed"];warnings<-c(warnings,"profile_CI_failed")}
    base[,`:=`(ci_low=ci[1,1],ci_high=ci[1,2],status="fitted")]
   }else{
    fit<-lm(f,dd);se<-sqrt(vcovHC(fit,type="HC3")["stateC3","stateC3"]);df<-df.residual(fit);b<-coef(fit)["stateC3"]
    base[,`:=`(estimate=unname(b),ci_low=unname(b-qt(.975,df)*se),ci_high=unname(b+qt(.975,df)*se),p_value=2*pt(abs(b/se),df,lower.tail=FALSE),method="OLS_HC3_t_residual_df",ci_method="HC3_t_95",status="fitted")]
   };base
  },warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart("muffleWarning")}),error=function(e){base[,status:=paste("failed",conditionMessage(e),sep=": ")];base})
  effects[[length(effects)+1]]<<-ans
  diags[[length(diags)+1]]<<-data.table(program=program,analysis=analysis,response=response,design_rank=qr(X)$rank,design_columns=ncol(X),singular=sing,patient_intercept_variance=pv,residual_variance=rv,convergence_messages=conv,warnings=paste(unique(warnings),collapse=";"),status=ans$status)
 }
 for(p in wanted){
  all<-scores[program==p]
  subsets<-list(main=all,study_Bassez=all[study=="Bassez"],study_Alvarez_Breckenridge=all[study=="Alvarez_Breckenridge"],both_compartments_ge50=all[in_ge50==TRUE],one_biopsy_per_patient=all[in_one_per_patient==TRUE])
  for(a in names(subsets)){for(resp in c("D","score_Malignant","score_TNK"))fit_one(subsets[[a]],resp,p,a);logevent("CHECKPOINT",paste("models completed",p,a))}
 }
 eff<-rbindlist(effects);eff[,q_BH_two_primary:=NA_real_];eff[analysis=="main"&response=="D",q_BH_two_primary:=p.adjust(p_value,"BH",n=2)]
 wr(eff,"adjusted_effects.tsv");wr(rbindlist(diags),"model_diagnostics.tsv")
 wr(eff[analysis=="main"&response=="D"],"primary_effects.tsv")
 wr(scores[,.(biopsies=.N,patients=uniqueN(patient_key),mean_D=mean(D),sd_D=sd(D),mean_Malignant=mean(score_Malignant),mean_TNK=mean(score_TNK)),by=.(program,state)],"descriptive_scores.tsv")
 if(any(eff[analysis=="main"&response=="D",status]!="fitted"))stop("one or more primary models failed; inspect diagnostics")
}
