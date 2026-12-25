# 原始行保留所有去向。0/NA 不属于定量值，不进行伪值填补。
resistant <- sampleinfo$group=="A2780_DDP"
parent <- !resistant
stopifnot(sum(parent)==3L,sum(resistant)==3L)
lx <- log2(pgmat)
y <- log2(normmat)
xref[,':='(n_parent=rowSums(!is.na(y[,parent])),n_ddp=rowSums(!is.na(y[,resistant])))]
xref[,reason:=fcase(exclude,"flagged",pmin(n_parent,n_ddp)>=cfg$minimum,"tested",
 pmin(n_parent,n_ddp)==0L & pmax(n_parent,n_ddp)>0L,"one_side",default="sparse")]
stopifnot(!anyDuplicated(xref$source_row), !anyDuplicated(xref$accession),identical(rownames(y),xref$accession))
xref[,pattern:=paste(n_parent,n_ddp,sep="/")]
put(as.data.table(table(parent=xref$n_parent,ddp=xref$n_ddp)),"detection.tsv")
use <- which(xref$reason=="tested")
stopifnot(!anyDuplicated(rownames(y)),length(use)>0)
d <- copy(xref[use]);d[,complete:=n_parent+n_ddp==6]
cc <- which(d$complete)
yv <- y[use,,drop=FALSE];xu <- lx[use,,drop=FALSE]
medians <- apply(lx,2,median,na.rm=TRUE)
ym <- sweep(xu,2,medians-median(medians))
grp <- as.numeric(resistant)
minute <- sampleinfo$minute
design <- cbind(intercept=1,ddp=grp)
timed <- cbind(intercept=1,minutes=minute-mean(minute),ddp=grp)
stopifnot(qr(timed)$rank==3L,qr(design)$rank==2L)
# 不以有无差异选样本。PCA/样本相关均使用同一批完整行。
if(length(cc)>=3L && any(apply(yv[cc,,drop=FALSE],1,sd)>0)){
pca <- prcomp(t(yv[cc,]),center=TRUE,scale.=FALSE)
pv <- pca$sdev^2/sum(pca$sdev^2)
put(cbind(sampleinfo[,.(sample,group)],as.data.table(pca$x[,1:3])),"pca.tsv")
put(data.table(PC=seq_along(pv),share=pv),"pca_variance.tsv")
put(cbind(sampleinfo[,.(sample)],as.data.table(cor(yv[cc,]))),"correlation.tsv")
} else cat("PCA omitted: insufficient complete variation\n")
# 统计量、区间、零效应 p 与阈值 p 按完全相同的行序输出。两种 BH 各自以受检全表为母体。
estimate <- function(v,X){
 col <- match("ddp",colnames(X))
 f <- lmFit(v,design=X)
 zz <- eBayes(f,trend=TRUE,robust=TRUE)
 tt <- treat(f,lfc=log2(cfg$fold),trend=TRUE,robust=TRUE)
 delta <- zz$coefficients[,col]
 err <- zz$stdev.unscaled[,col]*sqrt(zz$s2.post)
 width <- qt(0.975,df=zz$df.total)*err
 prob <- tt$p.value[,col]
 p0 <- zz$p.value[,col]
 stopifnot(all(is.finite(prob)),all(is.finite(delta)),all(is.finite(err)),identical(names(delta),rownames(v)))
 data.table(accession=rownames(v),effect=unname(delta),ratio=2^delta,avg=rowMeans(v,na.rm=TRUE),
  resid_df=f$df.residual,moderated_df=zz$df.total,se=err,low=2^(delta-width),high=2^(delta+width),
  signed_t=zz$t[,col],zero_p=p0,zero_bh=p.adjust(p0,"BH"),threshold_p=prob,threshold_bh=p.adjust(prob,"BH"),
  rank_p=rank(prob,ties.method="min"),rank_abs_effect=rank(-abs(delta),ties.method="min"))
}
mods <- list(total=estimate(yv,design),median=estimate(ym,design),unscaled=estimate(xu,design),time=estimate(yv,timed))
stopifnot(all(vapply(mods,function(m)identical(m$accession,d$accession),TRUE)))
stopifnot(max(abs(mods$total$effect-(rowMeans(yv[,resistant],na.rm=TRUE)-rowMeans(yv[,parent],na.rm=TRUE))))<1e-10)
long <- rbindlist(mods,idcol="normalization")
put(long,"all_models.tsv.gz")
stats <- long[,.(tested=.N,zero=sum(zero_bh<cfg$fdr),zero_with_size=sum(zero_bh<cfg$fdr & abs(effect)>=log2(cfg$fold)),
 threshold=sum(threshold_bh<cfg$fdr),higher=sum(threshold_bh<cfg$fdr & effect>0),lower=sum(threshold_bh<cfg$fdr & effect<0)),by=normalization]
put(stats,"model_counts.tsv");print(stats)
d <- cbind(d,mods$total[,!"accession"])
d[,primary:=threshold_bh<cfg$fdr]
for (k in names(mods)[-1]){
 d[,(paste0(k,c("_ratio","_bh"))):=list(mods[[k]]$ratio,mods[[k]]$threshold_bh)]
}
d[,alt_ok:=Reduce("&",lapply(mods,function(m) m$threshold_bh<cfg$fdr & sign(m$effect)==sign(d$effect)))]
# 对完整行逐次留掉一份。在每列全表缩放既定时，仅算组间效应，留一范围不作置信区间。
d[,`:=`(omit_min_ratio=NA_real_,omit_max_ratio=NA_real_,omit_min_aligned=NA_real_)]
if(length(cc)){
loo <- vapply(seq_len(ncol(yv)),function(i){
 rowMeans(yv[cc,setdiff(which(resistant),i),drop=FALSE])-rowMeans(yv[cc,setdiff(which(parent),i),drop=FALSE])
},numeric(length(cc)))
dim(loo) <- c(length(cc), ncol(yv))
colnames(loo) <- paste0("omit_",human)
put(cbind(d[cc,.(accession,gene)],as.data.table(loo)),"omission_log2.tsv")
d[cc,':='(omit_min_ratio=2^apply(loo,1,min),omit_max_ratio=2^apply(loo,1,max),
 omit_min_aligned=2^apply(loo*sign(d$effect[cc]),1,min))]
}
d[,leave_ok:=complete & is.finite(omit_min_aligned) & omit_min_aligned>cfg$fold]
# 一基因一行。只依据身份、覆盖及平均强度选择代表，在看统计量前即可执行的规则。
represent <- d[single & !is.na(gene) & nzchar(gene),.(accession,gene,n=n_parent+n_ddp,avg)]
setorderv(represent,c("gene","n","avg","accession"),c(1,-1,-1,1))
chosen <- represent[!duplicated(gene),accession]
d[,representative:=accession %chin% chosen]
repdata <- d[representative==TRUE]
setorder(repdata,-signed_t,gene)
stopifnot(!anyDuplicated(repdata$gene),nrow(repdata)>0L,all(is.finite(repdata$signed_t)))
put(d,"model_main.tsv")
put(repdata[,.(gene,accession,signed_t,ratio,rank_p,zero_bh,threshold_bh,complete)],"ranking.tsv")
cat("Ranking includes ",nrow(repdata)," genes, ties ",sum(duplicated(repdata$signed_t)),"\n")
