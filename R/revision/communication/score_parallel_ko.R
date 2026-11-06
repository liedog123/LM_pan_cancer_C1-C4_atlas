# Source: tumor_tcell_validation_20261031/parallel_virtual_ko_20261101/scripts/summarize_parallel_KO_v3.R
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
# 独立KO谱按无符号距离排序，在同seed配对后依次聚合至sample、患者phase和患者state。
tasks=fread(paths[["ko_tasks"]]);sets=fread(paths[["program_membership"]]);exc=fread(paths[["definition_exclusions"]])$gene; candidates=fread(paths[["fixed_candidates"]]); chain=unique(unlist(candidates[,.(ligand,receptor,TF,sender_aux,receiver_aux,direct_receiver_gene)]));exc=unique(c(exc,chain[nzchar(chain)]))
out <- paths[["output_dir"]]
st=list();mods=list();dirs=list();ctls=list();complex=list();completed=list()
for(i in seq_len(nrow(tasks))){
s=tasks[i];d=file.path(paths[["ko_profiles_dir"]],paste0(gsub("[|]","_",s$sample_key),"_",gsub("[/]","_",s$broad_group)))
completed[[i]]=data.table(run_id=s$run_id,sample_key=s$sample_key,receiver=s$broad_group,done=file.exists(file.path(d,"final_status.txt")))
for(seed in 20261031:20261033){
sd=file.path(d,paste0("seed_",seed));wf=file.path(sd,"WT.rds")
tg=if(s$broad_group=="Malignant")c("IFNGR2","STAT1")else c("CXCR3","STAT1")
wt=if(file.exists(wf))readRDS(wf)else NULL
cf=file.path(sd,"matched_controls_outgoing.tsv");ctl=if(file.exists(cf))fread(cf)else data.table()
if(nrow(ctl))ctls[[length(ctls)+1]]=cbind(data.table(sample_key=s$sample_key,patient_key=s$patient_key,C_state=s$C_state,receiver=s$broad_group,seed=seed),ctl)
cc=file.path(sd,"IFNGR_complex_coverage.tsv");if(file.exists(cc))complex[[length(complex)+1]]=cbind(data.table(sample_key=s$sample_key,patient_key=s$patient_key,C_state=s$C_state,seed=seed),fread(cc))
for(g in tg){
inet=!is.null(wt)&&g%in%rownames(wt);deg=if(inet)sum(abs(wt[g,]))else NA_real_
control=if(nrow(ctl)&&g%in%ctl$target)ctl[target==g,control][1]else NA_character_
okfiles=!is.na(control)&&file.exists(file.path(sd,paste0(g,"_diff.tsv.gz")))&&file.exists(file.path(sd,paste0(control,"_diff.tsv.gz")))
status=if(is.null(wt))"TECHNICAL_FAILURE_MISSING_WT"else if(!inet)"NE_NOT_IN_NETWORK"else if(deg==0)"NE_ZERO_WT_OUTGOING"else if(!okfiles)"TECHNICAL_FAILURE_MISSING_KO"else "EVALUABLE"
id=data.table(run_id=s$run_id,sample_key=s$sample_key,patient_key=s$patient_key,C_state=s$C_state,pre_post=s$pre_post,receiver=s$broad_group,N=s$N,seed=seed,reference_target=g)
st[[length(st)+1]]=cbind(id,data.table(status=status,in_network=inet,outgoing_strength=deg,matched_control=control))
if(status!="EVALUABLE")next
bgexc=unique(c(exc,g,control))
for(isctl in c(FALSE,TRUE)){
kg=if(isctl)control else g;z=fread(file.path(sd,paste0(kg,"_diff.tsv.gz")))
z=z[!gene%in%bgexc&is.finite(distance)];z[,impact_percentile:=(frank(distance,ties.method="average")-.5)/.N]
pr=sets[receiver==s$broad_group]
zz=rbindlist(lapply(unique(pr$program),function(p){gs=setdiff(unique(pr[program==p,gene]),bgexc);v=z[gene%in%gs];nn=nrow(v);data.table(program=p,n_program_after_exclusions=length(gs),n_measurable=nn,n_background=nrow(z),coverage=nn/length(gs),readout_status=if(nn>=10)"EVALUABLE"else"NE_PROGRAM_LT10",mean_impact_percentile=if(nn>=10)mean(v$impact_percentile)else NA_real_)}))
mods[[length(mods)+1]]=cbind(id[rep(1,nrow(zz))],data.table(gKO=kg,is_control=isctl),zz)
if(s$broad_group=="Malignant"){
raw=fread(file.path(sd,paste0(kg,"_diff.tsv.gz")));v=raw[gene=="CXCL10"&is.finite(distance)];if(nrow(v))v[,impact_percentile:=(sum(z$distance<distance[1])+.5*sum(z$distance==distance[1]))/nrow(z)];dirs[[length(dirs)+1]]=cbind(id,data.table(gKO=kg,is_control=isctl,gene="CXCL10",readout_status=if(nrow(v))"EVALUABLE"else"NE_DIRECT_ABSENT_OR_NONFINITE",impact_percentile=if(nrow(v))v$impact_percentile[1]else NA_real_))
}
}
}
}}
status=rbindlist(st);fwrite(data.table(gene=exc),file.path(out,"background_exclusions.tsv"),sep="\t");fwrite(status,file.path(out,"target_seed_evaluability.tsv"),sep="\t");fwrite(rbindlist(completed),file.path(out,"completion_manifest.tsv"),sep="\t")
fwrite(rbindlist(ctls),file.path(out,"matched_controls.tsv"),sep="\t")
if(length(complex))fwrite(rbindlist(complex),file.path(out,"IFNGR_complex_coverage.tsv"),sep="\t")
if(any(grepl("^TECHNICAL",status$status))||!all(rbindlist(completed)$done))stop("strict completeness failure; inspect target_seed_evaluability.tsv")
z=rbindlist(mods);fwrite(z,file.path(out,"seed_module_impact.tsv"),sep="\t")
d=rbindlist(dirs);fwrite(d,file.path(out,"seed_direct_readouts.tsv"),sep="\t")
aggregate_delta=function(z,value_col,prefix){
v=copy(z);v[,value:=get(value_col)]
dd=dcast(v,sample_key+patient_key+C_state+pre_post+receiver+N+seed+reference_target+program~is_control,value.var="value")
dd[,target_minus_control:=get("FALSE")-get("TRUE")]
fwrite(dd,file.path(out,paste0("seed_",prefix,"_matched_delta.tsv")),sep="\t")
ds=dd[is.finite(target_minus_control),.(target_minus_control=mean(target_minus_control),n_seeds=.N),by=.(sample_key,patient_key,C_state,pre_post,receiver,N,reference_target,program)]
fwrite(ds,file.path(out,paste0("sample_",prefix,"_matched_delta.tsv")),sep="\t")
pp=ds[,.(target_minus_control=mean(target_minus_control),n_samples=.N),by=.(patient_key,C_state,pre_post,receiver,reference_target,program)]
fwrite(pp,file.path(out,paste0("patient_phase_",prefix,"_matched_delta.tsv")),sep="\t")
agg=function(ds){pp=ds[,.(target_minus_control=mean(target_minus_control)),by=.(patient_key,C_state,pre_post,receiver,reference_target,program)];pp[,.(target_minus_control=mean(target_minus_control),n_phases=.N),by=.(patient_key,C_state,receiver,reference_target,program)]}
pat=agg(ds);p200=agg(ds[N>=200])
fwrite(pat,file.path(out,paste0("patient_",prefix,"_matched_delta.tsv")),sep="\t");fwrite(p200,file.path(out,paste0("patient_",prefix,"_matched_delta_ge200.tsv")),sep="\t")
su=rbindlist(lapply(c(FALSE,TRUE),function(sens){a=if(sens)p200 else pat;a[,.(n_patients=.N,median_delta=median(target_minus_control),q25=quantile(target_minus_control,.25),q75=quantile(target_minus_control,.75),mean_delta=mean(target_minus_control),n_positive=sum(target_minus_control>0),min_delta=min(target_minus_control),max_delta=max(target_minus_control)),by=.(C_state,receiver,reference_target,program)][,ge200:=sens]}))
fwrite(su,file.path(out,paste0("state_",prefix,"_delta_summary.tsv")),sep="\t")
}
aggregate_delta(z,"mean_impact_percentile","module")
d[,program:="DIRECT_CXCL10"];aggregate_delta(d,"impact_percentile","direct")
fwrite(status[,.(n_seed_units=.N,n_patients=uniqueN(patient_key),n_samples=uniqueN(sample_key)),by=.(C_state,receiver,reference_target,status)],file.path(out,"target_coverage_summary.tsv"),sep="\t")
fwrite(z[,.(n_units=.N,n_patients=uniqueN(patient_key)),by=.(C_state,receiver,reference_target,program,is_control,readout_status)],file.path(out,"program_coverage_summary.tsv"),sep="\t")
fwrite(tasks[,.(n_samples=.N),by=.(patient_key,C_state,pre_post,broad_group)][n_samples>1],file.path(out,"within_phase_multiple_samples.tsv"),sep="\t")
