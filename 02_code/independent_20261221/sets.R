# 每个域载入原始 GMT 全集，按与实际受检基因的交集大小过滤。三域的 P 值一起校正。
get_sets <- function(files,genes){
 items <- lapply(files,function(p){
  a <- strsplit(readLines(p,warn=FALSE,encoding="UTF-8"),"\t",fixed=TRUE)
  stopifnot(all(lengths(a)>=3))
  names(a) <- vapply(a,"[","",1L)
  lapply(a,function(z)intersect(z[-c(1,2)],genes))
 })
 allsets <- do.call(c,unname(items))
 stopifnot(!anyDuplicated(names(allsets)))
 allsets[lengths(allsets)>=cfg$min_size & lengths(allsets)<=cfg$max_size]
}
enrich <- function(ranked,sets){
 score <- setNames(ranked$signed_t,ranked$gene)
 stopifnot(all(diff(score)<=0),!anyDuplicated(names(score)))
 set.seed(cfg$seeds)
 ans <- fgseaMultilevel(pathways=sets,stats=score,minSize=cfg$min_size,maxSize=cfg$max_size,
     sampleSize=101,nPermSimple=10000,scoreType="std",gseaParam=1,eps=1e-20,
     BPPARAM=SerialParam(progressbar=FALSE,RNGseed=cfg$seeds))
 stopifnot(nrow(ans)==length(sets),setequal(names(sets),ans$pathway))
 # 如有算法未估计的集合，按全体受检集合数校正，不把未估计者视为有证据。
 ans[,bh:=p.adjust(pval,method="BH",n=length(sets))]
 ans[,':='(domain=sub("_.*","",pathway),lead_n=lengths(leadingEdge),
            lead=vapply(leadingEdge,paste,"",collapse=";"))]
 ans[,c("leadingEdge","padj"):=NULL]
 setorder(ans,bh,pval,pathway,na.last=TRUE)
 ans
}
