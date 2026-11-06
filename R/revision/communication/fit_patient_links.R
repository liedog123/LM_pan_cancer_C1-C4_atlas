# Source: tumor_tcell_validation_20261031/receiver_validation/04_matched_links_v3.R
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
resdir <- paths[["output_dir"]]
wr=function(d,n)fwrite(d,file.path(resdir,n),sep="\t",na="NA")
adj=function(p){o=rep(NA_real_,length(p));i=is.finite(p);if(any(i))o[i]=p.adjust(p[i],"BH");o}
# 沿用冻结患者病例对象，完整保留互为镜像的变量关系和不同scope的独立假设。
ds <- readRDS(paths[['matched_case_objects']])
calc=function(d,x,y,comp=FALSE){
dd=d[is.finite(get(x))&is.finite(get(y))];if(comp)dd=dd[is.finite(composition)]
n=nrow(dd);status="OK";r=p=NA_real_;df=NA_integer_
if(n<6||length(unique(dd$C_state))<2||min(table(dd$C_state))<3)status="NE_matched_group_n"
if(status=="OK"){
dd[,g:=droplevels(factor(C_state))];cv=character()
if(uniqueN(dd$cancer_type)>1){dd[,ct:=droplevels(factor(cancer_type))];cv=c(cv,"ct")}
tr=as.character(dd$treatment_class_broad);tr[is.na(tr)|tr==""]="Unknown"
if(all(dd$phase=="Post")&&uniqueN(tr[tr!="Unknown"])>1){dd[,tr:=factor(tr)];cv=c(cv,"tr")}
if(comp){dd[,composition_rank:=rank(composition)];cv=c(cv,"composition_rank")}
de=model.matrix(as.formula(paste("~0+g",paste(cv,collapse="+"),sep=if(length(cv))"+"else"")),dd);df=n-qr(de)$rank-1L
if(qr(de)$rank<ncol(de)||df<3)status="NE_design_or_df"
else {rx=qr.resid(qr(de),rank(dd[[x]]));ry=qr.resid(qr(de),rank(dd[[y]]));if(uniqueN(dd[[x]])<2||uniqueN(dd[[y]])<2||sd(rx)<1e-8||sd(ry)<1e-8)status="NE_zero_variance"else{r=cor(rx,ry);p=2*pt(-abs(r*sqrt(df/(1-r^2))),df)}}
}
data.table(n=as.integer(n),df=as.integer(df),rho=as.numeric(r),P.Value=as.numeric(p),status=status)}
ans=list();obs=list()
for(case in names(ds)){z=ds[[case]];d=z$observations
for(t in z$tests){
r=calc(d,t$x,t$y);r2=if(!is.null(t$yd))calc(d,t$x,t$yd)else data.table(n=NA_integer_,df=NA_integer_,rho=NA_real_,P.Value=NA_real_,status="NOT_APPLICABLE")
rc=calc(d,t$x,t$y,TRUE);rdc=if(!is.null(t$yd))calc(d,t$x,t$yd,TRUE)else copy(r2)
setnames(r2,names(r2),paste0(names(r2),"_disjoint"));setnames(rc,names(rc),paste0(names(rc),"_composition"));setnames(rdc,names(rdc),paste0(names(rdc),"_disjoint_composition"))
relationship=paste(sort(c(t$v1,t$v2)),collapse="__");key=paste(z$spec$study,z$spec$phase,z$spec$contrast,z$spec$scope,relationship,sep="||")
ans[[paste(case,t$name)]]=cbind(z$spec[,.(case_id,candidate,study,phase,contrast,sender,receiver,scope)],data.table(endpoint=t$name,relationship,unique_key=key,composition_covariate=z$composition_name),r,r2,rc,rdc)
o=d[,.(sample_key,patient_key,C_state,cancer_type)];o[,`:=`(case_id=case,endpoint=t$name,x=d[[t$x]],y=d[[t$y]],y_disjoint=if(!is.null(t$yd))d[[t$yd]]else NA_real_,composition=d$composition)];obs[[paste(case,t$name)]]=o
}
}
a=rbindlist(ans,fill=TRUE)
a[,old_key:=paste(study,phase,contrast,relationship,sep="||")];a[,diagnostic_n_labels:=.N,by=old_key];wr(a[diagnostic_n_labels>1],"mirror_check_diagnostics.tsv")
for(k in unique(a$unique_key)){s=a[unique_key==k];if(nrow(s)>1&&sum(is.finite(s$rho))>1)stopifnot(diff(range(s$rho,na.rm=TRUE))<1e-9)}
u=a[!duplicated(unique_key)];u[,FDR_complete_link_family:=adj(P.Value)];u[,FDR_disjoint_family:=adj(P.Value_disjoint)];u[,FDR_composition_family:=adj(P.Value_composition)];u[,FDR_disjoint_composition_family:=adj(P.Value_disjoint_composition)]
a=merge(a,u[,.(unique_key,FDR_complete_link_family,FDR_disjoint_family,FDR_composition_family,FDR_disjoint_composition_family)],by="unique_key",sort=FALSE)
wr(u,"matched_patient_links_unique_family.tsv");wr(a,"matched_patient_links_all_labels.tsv");wr(rbindlist(obs),"matched_patient_observations.tsv")
