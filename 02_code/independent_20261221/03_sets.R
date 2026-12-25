sys.source(file.path(code,"sets.R"),envir=.GlobalEnv)
gs <- get_sets(gmt,repdata$gene)
stopifnot(all(cfg$focus %in% names(gs)))
gsea <- enrich(repdata,gs)
put(gsea,"gsea_all.tsv")
put(gsea[pathway %chin% cfg$focus],"gsea_focus.tsv")
cat("GO sets (pooled BH)\n");print(gsea[,.(tested=.N,significant=sum(bh<cfg$fdr,na.rm=TRUE),missing=sum(is.na(bh))),by=domain])
# 用集合内所有成员出表，贡献者与差异入围者分列，便于追溯集合重叠。
focus_members <- rbindlist(lapply(cfg$focus,function(n){
 rr <- gsea[pathway==n]
 a <- repdata[gene %chin% gs[[n]],.(gene,accession,ratio,signed_t,threshold_bh,rank_p)]
 a[,':='(pathway=n,leading=gene %chin% strsplit(rr$lead,";",fixed=TRUE)[[1]],
  set_bh=rr$bh,NES=rr$NES)]
 a
}))
put(focus_members,"focus_members.tsv")
# ORA 用每个库中有有效 GO 注释的基因作为联合背景，升高、降低分别对比其余；所有集合×两侧一起校正。
allann <- unique(unlist(lapply(gmt,function(file){
  z <- strsplit(readLines(file,warn=FALSE,encoding="UTF-8"),"\t",fixed=TRUE)
  intersect(unique(unlist(lapply(z,function(x)x[-c(1,2)]),use.names=FALSE)),repdata$gene)
}),use.names=FALSE))
ora <- rbindlist(lapply(c(1,-1),function(dirn){
 pos <- repdata[primary & sign(effect)==dirn & gene %chin% allann,gene]
 n <- lengths(gs)
 k <- vapply(gs,function(x)sum(x %chin% pos),0L)
 data.table(pathway=names(gs),side=if(dirn==1)"higher" else "lower",background=length(allann),selected=length(pos),
     members=n,success=k,p=phyper(k-1,n,length(allann)-n,length(pos),lower.tail=FALSE))
}))
ora[,bh:=p.adjust(p,"BH")];setorder(ora,bh,p,pathway)
put(ora,"ora_all.tsv")
# CAMERA 重新用六列齐全的代表拟合，保留预设集合内相关性 0.01，结果与 GSEA 并列。
complete_reps <- repdata[complete==TRUE]
cy <- yv[match(complete_reps$accession,rownames(yv)),,drop=FALSE]
rownames(cy) <- complete_reps$gene
stopifnot(!anyNA(cy))
cg <- get_sets(gmt,rownames(cy))
setidx <- lapply(cg,match,table=rownames(cy))
cam <- limma::camera(cy,index=setidx,design=design,contrast=2,inter.gene.cor=0.01,trend.var=TRUE,sort=FALSE)
cam <- as.data.table(cam,keep.rownames="pathway")
cam[,bh:=p.adjust(PValue,"BH")]
stopifnot(nrow(cam)==length(cg),setequal(cam$pathway,names(cg)))
put(cam,"camera_all.tsv")
cat("CAMERA",nrow(cy),nrow(cam)," ORA",length(allann),nrow(ora),"\n")
