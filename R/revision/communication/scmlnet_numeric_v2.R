# 有效engine v2：富集P先转numeric，避免科学计数法被字符比较漏选；其余既定算法与阈值保持。

# scMLnet局部归一化顺序与矩阵结构修复；原安装包和下载源码保持。
make_sample_engine <- function(raw, database_dir) {
 stopifnot(inherits(raw,"dgCMatrix"),all(is.finite(raw@x)),all(raw@x>=0))
 ns<-asNamespace("scMLnet")
 e<-new.env(parent=ns)
 # 完整样本按细胞CP10K归一化一次；保留全部基因作富集背景。
 e$.sample_norm<-.Call("_Seurat_LogNorm",PACKAGE="Seurat",raw,1e4,FALSE)
 dimnames(e$.sample_norm)<-dimnames(raw)
 e$detectCores<-function(...) 1L
 funs<-c("RunMLnet","getHighExpGene","getLigRec","TFTargetFisher","RecTFFisher","getCorR","getBarList","getPairGeneList","SearchInPair","PairToTable")
 for(n in funs){f<-get(n,ns);environment(f)<-e;assign(n,f,e)}
 # 只提前原LogNorm；ChooseGene与t.test同用这一矩阵，原natural-log阈值不改。
 f<-e$getHighExpGene
 txt<-paste(deparse(f,width.cutoff=500L),collapse="\n")
 replace_once<-function(txt,from,to){stopifnot(length(gregexpr(from,txt,fixed=TRUE)[[1]])==1L,grepl(from,txt,fixed=TRUE));sub(from,to,txt,fixed=TRUE)}
 txt<-replace_once(txt,"data.use <- GCMat","data.use <- .sample_norm")
 txt<-replace_once(txt,"data.test <- getNormData(GCMat)","data.test <- .sample_norm")
 txt<-replace_once(txt,"data.test <- data.test[genes.use, c(cells.1, cells.2)]","data.test <- data.test[genes.use, c(cells.1, cells.2), drop = FALSE]")
 txt<-replace_once(txt,"genes.use <- rownames(ChoGeneTable)","genes.use <- rownames(ChoGeneTable); if(length(genes.use)==0L) return(character())")
 e$.heg_impl<-eval(parse(text=txt),envir=e)
 e$.heg_cache<-new.env(parent=emptyenv())
 e$getHighExpGene<-function(GCMat,barCluTable,CluNum.1,CluNum.2,pval,logfc,cores) {
  key<-paste(CluNum.1,CluNum.2,pval,logfc,sep="|")
  if(exists(key,.heg_cache,inherits=FALSE)) return(get(key,.heg_cache))
  z<-.heg_impl(GCMat,barCluTable,CluNum.1,CluNum.2,pval,logfc,cores)
  assign(key,z,.heg_cache);z
 };environment(e$getHighExpGene)<-e
 # 先验表只读一次；路径与内容不变。
 e$.prior<-list()
 for(n in c("LigRec.txt","TFTargetGene.txt","RecTF.txt"))e$.prior[[n]]<-read.table(file.path(database_dir,n),header=TRUE,sep="\t")
 e$read.table<-function(file,...) {k<-basename(file);if(k%in%names(.prior)) return(.prior[[k]]);utils::read.table(file,...)}
 environment(e$read.table)<-e
 # 组合点概率用log-choose计算，保留官方的点概率，未改为尾P。
 patch_mass<-function(f,universe){
  n<-0L
  walk<-function(x){
   if(!is.call(x)) return(x)
   if(identical(x[[1]],as.name("<-"))&&identical(x[[2]],as.name("FinalTable"))) return(as.call(list(as.name("{"),quote(tempTable$pval<-as.numeric(tempTable$pval)),x)))
   if(identical(x[[1]],as.name("<-"))&&identical(x[[2]],as.name("p"))){
    n<<-n+1L
    return(substitute(p<-exp(lchoose(length(ab),length(a))+lchoose(length(cd),length(c))-lchoose(length(U),length(ac))),list(U=as.name(universe))))
   }
   for(i in seq_along(x)[-1L]) x[i]<-list(walk(x[[i]]))
   x
  }
  body(f)<-walk(body(f));stopifnot(n==1L);environment(f)<-e;f
 }
 e$TFTargetFisher<-patch_mass(e$TFTargetFisher,"TotalGene")
 e$RecTFFisher<-patch_mass(e$RecTFFisher,"TFAll")
 # 仅空集合/单行结构保护；不增加HEG数量或生物学资格阈值。
 original_tf<-e$TFTargetFisher;original_rec<-e$RecTFFisher
 e$TFTargetFisher<-function(TFTableFile,Tup,TotalGene){
  if(!length(Tup)) return(list(data.frame(TF=character(),TargetGene=character(),key=character()),data.frame(TF=character(),pval=numeric())))
  original_tf(TFTableFile,Tup,TotalGene)
 }
 environment(e$TFTargetFisher)<-environment()
 e$RecTFFisher<-function(RecTFTableFile,TFP){
  if(!length(TFP))return(list(data.frame(Receptor=character(),pval=numeric()),character()))
  original_rec(RecTFTableFile,TFP)
 }
 environment(e$RecTFFisher)<-environment()
 for(n in c("getPairGeneList","SearchInPair")) {
  f<-get(n,e);body(f)<-as.call(c(as.name("{"),quote(if(length(PairList)==0L) return(character())),as.list(body(f))[-1L]));environment(f)<-e;assign(n,f,e)
 }
 e$.cor_cache<-new.env(parent=emptyenv())
 e$.receiver_sets<-list()
 e$.cor_stats<-c(requested=0L,computed=0L,undefined=0L)
 # 原始计数Kendall、原round精度与P阈值保留；按receiver细胞集合缓存。
 e$getCorR<-function(GCMat,keys,cells){
  keys<-unique(keys);if(!length(keys))return(character())
  key_df<-data.frame(key=keys,gene.1=vapply(strsplit(keys,"_",fixed=TRUE),`[`,"",1L),gene.2=vapply(strsplit(keys,"_",fixed=TRUE),`[`,"",2L))
  key_df<-key_df[key_df$gene.1%in%rownames(GCMat)&key_df$gene.2%in%rownames(GCMat),,drop=FALSE]
  if(!nrow(key_df))return(character())
  gm<-GCMat[,cells,drop=FALSE]
  key_df<-key_df[Matrix::rowMeans(gm[key_df$gene.1,,drop=FALSE])>0&Matrix::rowMeans(gm[key_df$gene.2,,drop=FALSE])>0,,drop=FALSE]
  if(!nrow(key_df))return(character())
  ri<-which(vapply(.receiver_sets,identical,logical(1),sort(cells)));if(!length(ri)){.receiver_sets[[length(.receiver_sets)+1L]]<<-sort(cells);ri<-length(.receiver_sets)};receiver_key<-as.character(ri[1])
  pass<-logical(nrow(key_df))
  for(i in seq_len(nrow(key_df))){
   k<-paste(receiver_key,key_df$key[i],sep="|")
   .cor_stats["requested"]<<-.cor_stats["requested"]+1L
   if(exists(k,.cor_cache,inherits=FALSE))z<-get(k,.cor_cache) else {
    a<-as.numeric(gm[key_df$gene.1[i],]);b<-as.numeric(gm[key_df$gene.2[i],])
    cc<-suppressWarnings(cor.test(a,b,method="kendall"))
    z<-c(R=signif(unname(cc$estimate),2),pval=signif(cc$p.value,3))
    assign(k,z,.cor_cache);.cor_stats["computed"]<<-.cor_stats["computed"]+1L
    if(any(!is.finite(z))).cor_stats["undefined"]<<-.cor_stats["undefined"]+1L
   }
   pass[i]<-all(is.finite(z))&&z[1]>0&&z[2]<.05
  }
  key_df$key[pass]
 };environment(e$getCorR)<-e
 # 包输出有时留悬空边；只从三层inner join保留确实连通的边，不展开全部四元组。
 fullchain_index<-function(z){
  parse_edge<-function(v,a,b){if(!length(v)){d<-data.frame(character(),character());names(d)<-c(a,b);return(d)}
   sp<-strsplit(v,"_",fixed=TRUE);d<-data.frame(vapply(sp,`[`,"",1L),vapply(sp,`[`,"",2L));names(d)<-c(a,b);unique(d)}
  lr<-parse_edge(z$LigRec,"ligand","receptor");rt<-parse_edge(z$RecTF,"receptor","TF");tg<-parse_edge(z$TFTar,"TF","target")
  rt<-rt[rt$receptor%in%lr$receptor&rt$TF%in%tg$TF,,drop=FALSE]
  lr<-lr[lr$receptor%in%rt$receptor,,drop=FALSE];tg<-tg[tg$TF%in%rt$TF,,drop=FALSE]
  list(LigRec=lr,RecTF=rt,TFTar=tg)
 }
 list(env=e,run=e$RunMLnet,fullchain_index=fullchain_index)
}

